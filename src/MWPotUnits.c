// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

#include "config.h"
#include "Integrators.h"
#include "MilkyWayPotential.h"
#include "BarPotential.h"
#include "SpiralPotential.h"
#include "MWPotUnits.h"

MWPotUnits MWPotUnitsGalactic(void){
    return (MWPotUnits){1.,1.,1.,1.};
}

MWPotUnits MWPotUnitsNative(void){
    return (MWPotUnits){1.,1.,MWPOT_TIME_UNIT_MYR,1.};
}

static bool PositiveFinite(double value){
    return isfinite(value) && value>0.;
}

int MWPotUnitsAreValid(const MWPotUnits *units){
    return units && PositiveFinite(units->length_kpc) && PositiveFinite(units->velocity_kms)
                 && PositiveFinite(units->time_myr) && PositiveFinite(units->mass_msun);
}

static bool ValidModel(int model){
    return model>=0 && model<=MWModelIrrgang2013ModelII && model!=NumberOfMWModel;
}

typedef struct {
    int model;
    int *spirals, *bars;
} ModelField;

static ModelField SelectField(int model, int *spirals, int *bars, int no_spirals[], int no_bars[]){
    if(!spirals && bars){
        int count = GetNumberOfSpirals();
        for(int i=0; i<count; i++)
            no_spirals[i] = NoSpiralModel;
        spirals = no_spirals;
    }
    if(spirals && !bars){
        int count = GetNumberOfBars();
        for(int i=0; i<count; i++)
            no_bars[i] = NoBarModel;
        bars = no_bars;
    }
    return (ModelField){model,spirals,bars};
}

static bool FiniteVector(const double values[3]){
    return isfinite(values[0]) && isfinite(values[1]) && isfinite(values[2]);
}

static void EvaluateNativeField(double t, double *position, double *acceleration, double *potential, void *context){
    ModelField *field = context;
    if(!isfinite(t) || !FiniteVector(position)){
        acceleration[0] = acceleration[1] = acceleration[2] = *potential = NAN;
        return;
    }
    if(field->spirals)
        GravitationalForcePotentialTotalBarSpiral(t,position,acceleration,potential,field->model,field->spirals,field->bars);
    else
        GravitationalForcePotentialTotal(t,position,acceleration,potential,field->model);
}

static bool VectorToNative(const double input[3], double scale, double output[3]){
    if(!input)
        return false;
    for(int dim=0; dim<3; dim++){
        output[dim] = input[dim]*scale;
        if(!isfinite(output[dim]))
            return false;
    }
    return true;
}

static bool FieldFromNative(double acceleration_unit, double potential_unit, double acceleration[3], double *potential){
    *potential /= potential_unit;
    for(int dim=0; dim<3; dim++)
        acceleration[dim] /= acceleration_unit;
    return isfinite(*potential) && FiniteVector(acceleration);
}

int MWPotEvaluateCartesianInUnits(const MWPotUnits *units, int model, int *spiral_ids, int *bar_ids,
                                 double t, const double position[3], double acceleration[3], double *potential){
    if(!MWPotUnitsAreValid(units) || !ValidModel(model) || !acceleration || !potential)
        return EXIT_FAILURE;
    double length_unit = units->length_kpc;
    double velocity_unit = units->velocity_kms;
    double time_unit = units->time_myr*MWPOT_MYR;
    double acceleration_unit = velocity_unit/time_unit;
    double potential_unit = SQ(velocity_unit), time = t*time_unit;
    double native_position[3], result_acceleration[3], result_potential;
    if(!PositiveFinite(acceleration_unit) || !PositiveFinite(potential_unit) || !isfinite(time) ||
       !VectorToNative(position,length_unit,native_position))
        return EXIT_FAILURE;

    int no_spirals[GetNumberOfSpirals()], no_bars[GetNumberOfBars()];
    ModelField field = SelectField(model,spiral_ids,bar_ids,no_spirals,no_bars);
    EvaluateNativeField(time,native_position,result_acceleration,&result_potential,&field);
    if(!FieldFromNative(acceleration_unit,potential_unit,result_acceleration,&result_potential))
        return EXIT_FAILURE;
    memcpy(acceleration,result_acceleration,sizeof result_acceleration);
    *potential = result_potential;
    return EXIT_SUCCESS;
}

double MWPotDensityCartesianInUnits(const MWPotUnits *units, int model, int *spiral_ids, int *bar_ids,
                                   double t, const double position[3]){
    if(!MWPotUnitsAreValid(units) || !ValidModel(model))
        return NAN;
    double length_unit = units->length_kpc;
    double time_unit = units->time_myr*MWPOT_MYR;
    double mass_unit = units->mass_msun;
    double density_unit = ((mass_unit/length_unit)/length_unit)/length_unit;
    double time = t*time_unit, native_position[3];
    if(!PositiveFinite(density_unit) || !isfinite(time) || !VectorToNative(position,length_unit,native_position))
        return NAN;
    double R = hypot(native_position[0],native_position[1]), z = native_position[2];
    if(!isfinite(R))
        return NAN;
    if(!spiral_ids && !bar_ids && model!=MWModelWang2012)
        return DensityTotal(R,z,model)/density_unit;

    double phi = R==0. ? 0. : atan2(native_position[1],native_position[0]);
    if(phi<0.)
        phi += 2.*PI;
    if(!spiral_ids && !bar_ids)
        return Density2DWang2012(time,R,phi,z)/density_unit;
    int no_spirals[GetNumberOfSpirals()], no_bars[GetNumberOfBars()];
    ModelField field = SelectField(model,spiral_ids,bar_ids,no_spirals,no_bars);
    return Density2DTotal(time,R,phi,z,model,field.spirals,field.bars)/density_unit;
}

double MWPotCircularVelocityInUnits(const MWPotUnits *units, int model, double radius){
    if(!MWPotUnitsAreValid(units) || !ValidModel(model))
        return NAN;
    double native_radius = radius*units->length_kpc;
    if(radius<0. || !isfinite(native_radius))
        return NAN;
    return CircularVelocity(native_radius,model)/units->velocity_kms;
}

int MWPotIntegrateOrbitInUnits(const MWPotUnits *units, int model, int *spiral_ids, int *bar_ids,
                              double dt, size_t steps, MWPotOrbitState *state){
    if(!MWPotUnitsAreValid(units) || !ValidModel(model) || !state)
        return EXIT_FAILURE;
    double length_unit = units->length_kpc;
    double velocity_unit = units->velocity_kms;
    double time_unit = units->time_myr*MWPOT_MYR;
    double acceleration_unit = velocity_unit/time_unit;
    double potential_unit = SQ(velocity_unit), native_dt = dt*time_unit;
    MWPotOrbitState result;
    result.t = state->t*time_unit;
    if(!PositiveFinite(acceleration_unit) || !PositiveFinite(potential_unit) || !isfinite(result.t) ||
       !isfinite(native_dt) || (steps>0 && (result.t+native_dt==result.t || !isfinite(result.t+(double)steps*native_dt))) ||
       !VectorToNative(state->position,length_unit,result.position) ||
       !VectorToNative(state->velocity,velocity_unit,result.velocity))
        return EXIT_FAILURE;

    int no_spirals[GetNumberOfSpirals()], no_bars[GetNumberOfBars()];
    ModelField field = SelectField(model,spiral_ids,bar_ids,no_spirals,no_bars);
    EvaluateNativeField(result.t,result.position,result.acceleration,&result.potential,&field);
    for(size_t step=0; step<steps; step++){
        if(!isfinite(result.potential) || !FiniteVector(result.acceleration))
            return EXIT_FAILURE;
        result.t = MWPotIntegratorSymplectic4thWithContext(result.t,native_dt,result.position,result.velocity,
                                                          result.acceleration,&result.potential,EvaluateNativeField,&field);
    }

    result.t /= time_unit;
    if(!isfinite(result.t) || !FieldFromNative(acceleration_unit,potential_unit,result.acceleration,&result.potential))
        return EXIT_FAILURE;
    for(int dim=0; dim<3; dim++){
        result.position[dim] /= length_unit;
        result.velocity[dim] /= velocity_unit;
        if(!isfinite(result.position[dim]) || !isfinite(result.velocity[dim]))
            return EXIT_FAILURE;
    }
    *state = result;
    return EXIT_SUCCESS;
}
