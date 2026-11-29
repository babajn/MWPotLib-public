// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef MWPOT_UNITS_H_INCLUDED
#define MWPOT_UNITS_H_INCLUDED

#include <stddef.h>

// Physical size of one external unit in kpc, km/s, Myr and solar masses.
typedef struct {
    double length_kpc, velocity_kms, time_myr, mass_msun;
} MWPotUnits;

typedef struct {
    double t, position[3], velocity[3], acceleration[3], potential;
} MWPotOrbitState;

MWPotUnits MWPotUnitsGalactic(void);  // kpc, km/s, Myr, solar masses
MWPotUnits MWPotUnitsNative(void);    // kpc, km/s, kpc/(km/s), solar masses
int MWPotUnitsAreValid(const MWPotUnits *units);

// Use an initialized model. Each optional ID array has the normal library size.
// NULL omits that perturbation. Acceleration is in velocity/time, potential in velocity^2.
// Status-returning functions return zero on success and preserve outputs on failure.
int MWPotEvaluateCartesianInUnits(const MWPotUnits *units, int model, int *spiral_ids, int *bar_ids,
                                 double t, const double position[3], double acceleration[3], double *potential);
double MWPotDensityCartesianInUnits(const MWPotUnits *units, int model, int *spiral_ids, int *bar_ids,
                                   double t, const double position[3]);  // mass/length^3
double MWPotCircularVelocityInUnits(const MWPotUnits *units, int model, double radius);

// Fourth-order symplectic integration. Only t, position and velocity are inputs in state.
// The time step uses the external time unit. With zero steps the final field is still evaluated.
int MWPotIntegrateOrbitInUnits(const MWPotUnits *units, int model, int *spiral_ids, int *bar_ids,
                              double dt, size_t steps, MWPotOrbitState *state);

#ifndef TACT_STACKEL_FUDGE
// InitializeActionForStackelPotential selects the model. A NULL focal distance estimates it.
// A fixed distance uses the external length unit. Actions are returned in length*velocity.
int MWPotActionsInUnits(const MWPotUnits *units, const double position[3], const double velocity[3],
                       const double *focal_distance, double actions[3]);
#endif

#endif
