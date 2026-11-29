// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

#include "MWPotUnits.h"

// Raw spiral APIs use the build's native units. Angles are in radians.

enum {
    NoSpiralModel,
    CoxGomezSpiral,
    CosineSpiral,
    JunqueiraSpiral,
    NymberOfSpiralModel,
    //SpiralModelID,
};

enum{
    RigidSpiral,
    TransientSpiral,
    KinematicSpiral,
};

typedef struct StructSpiralPotentilParametersCoxGomez2002_tag   StructCoxGomes2002;

struct StructSpiralPotentilParametersCoxGomez2002_tag{
    int SpiralModelID;
    int mode;
    int m;              // number of arms
    double p;           // pitch angle
    double pi;          // initial pitch angle for dynamic spiral 
    double Ws;          // pattern speed
    double Rs;          // scale-length of the drop-off in density amplitude
    double R0;          // fiducial radius
    double phi0;        // azimuth angle at R = R0
    double phi0_final;  // azimuth angle at R = R0
    double hs;          // scale height
    double rho0;        // midplane arm density
    double t0;          // start time of growth
    double t1;          // full amplitude time
    double te;          // end time

    // transient spiral model
    int MWModelID;
    double t_lf;    // lifetime of the transient spiral (std. of Gaussian)
    double tpeak;   // the time when the potential is unchanged by the wrapper
}; // SpiralParamCoxGomez; 


int GetNumberOfSpirals(void);
void GetSpiralModelName(int ModelID, char *fname);
void ResetSpiralModel(void);
int GetSpiralModelID(const int SpiralIndex);
int GetSpiralWsModelID(const int SpiralIndex);
void SetSpiralDampingParameters(double fdamp, double tdamp, double tmax);
double SpiralAmplitude(const int SpiralIndex, double t, double R);
double SpiralPatternSpeedRigid(const int SpiralIndex, double t);
double SpiralPatternSpeed(const int SpiralIndex, double t, double R);
double SpiralPhase(const int SpiralIndex, double t, double R, double phi);
void SetPowerIndexForSpiralLifetime(double alpha);
double SpiralLifeTime(const int SpiralIndex, double R);
double SpiralPositionRadius(const int SpiralIndex, double t, double phi);
double SpiralPositionAngle(const int SpiralIndex, double t, double R);
double SpiralPositionAngleFinal(const int SpiralIndex, double R);
double SpiralPitchAngleRigid(const int SpiralIndex);
double SpiralPitchAngle(const int SpiralIndex, double t, double R);
void SetSpiralPitchAngle(const int SpiralIndex, double p);
double PotSpiralAmplitude(const int SpiralIndex, double t, double R, int SpiralModelID);
double PotSpiral(const int SpiralIndex, double t, double R, double phi, double z, int SpiralModelID);
double SpiralStrengthParameter(const int SpiralIndex, double t, double R, double Vcir, int SpiralModelID);

double DensitySpiralTotal(double t, double R, double phi, double z, int *SpiralModelID);
double PotSpiralTotal(double t, double R, double phi, double z, int *SpiralModelID);
double ForceSpiralTotalR(double t, double R, double phi, double z, int *SpiralModelID);
double ForceSpiralTotalA(double t, double R, double phi, double z, int *SpiralModelID);
double ForceSpiralTotalZ(double t, double R, double phi, double z, int *SpiralModelID);

double ForceSpiralR(const int SpiralIndex, double t, double R, double phi, double z, int SpiralModelID);
double ForceSpiralA(const int SpiralIndex, double t, double R, double phi, double z, int SpiralModelID);
double ForceSpiralZ(const int SpiralIndex, double t, double R, double phi, double z, int SpiralModelID);
double TorqueSpiral(const int SpiralIndex, double t, double R, double phi, double z, int SpiralModelID);
double DensitySpiral(const int SpiralIndex, double t, double R, double phi, double z, int SpiralModelID);

// A non-rigid arm tabulates the circular velocity of MWModelID here (0.01-1000 kpc),
// so initialize the Milky Way model first. Model initializers and parameter setters
// refresh the table, so the spiral need not be reinitialized after changing the model.
void InitializeSpiralPotentialCoxGomez2002(const int SpiralIndex, StructCoxGomes2002 InputSpiralParam);
// InUnits initializers return zero on success. Angles are in radians and Ws in velocity/length.
// Cox-Gomez uses length for Rs, R0 and hs, time for epochs and lifetimes, and mass/length^3 for rho0.
int InitializeSpiralPotentialCoxGomez2002InUnits(const MWPotUnits *units, int SpiralIndex, StructCoxGomes2002 input);
double RhoCoxGomezSpiral(const int SpiralIndex, double t, double R, double phi, double z);
double RhoCoxGomezSpiralAmplitude(const int SpiralIndex, double t, double R);
double PotCoxGomezSpiral(const int SpiralIndex, double t, double R, double phi, double z);
double PotCoxGomezSpiralAmplitude(const int SpiralIndex, double t, double R);
void PotAccCoxGomezSpiral(const int SpiralIndex, double t, double R, double phi, double z, double *Pot, double *a_R, double *a_phi, double *a_z);
double ForceRCoxGomezSpiral(const int SpiralIndex, double t, double R, double phi, double z);
double ForceACoxGomezSpiral(const int SpiralIndex, double t, double R, double phi, double z);
double ForceZCoxGomezSpiral(const int SpiralIndex, double t, double R, double phi, double z);


typedef struct {
    int m;          // number of arms
    double p;       // signed pitch angle in radians
    double Ws;      // signed pattern speed in velocity/length
    double Rs, R0;  // radial scale length and reference radius
    double phi0;    // arm angle at R0 and te in radians
    double sigma;   // azimuthal width parameter in length units
    double zeta0;   // potential strength per radius in velocity^2/length
    double t0, t1;  // start and end of growth, t1<0 for full amplitude
    double te;      // reference time of phi0
} StructJunqueira2013;

void InitializeSpiralPotentialJunqueira2013(int SpiralIndex, StructJunqueira2013 input);
// Lengths and times use the selected units. zeta0 is in velocity^2/length.
int InitializeSpiralPotentialJunqueira2013InUnits(const MWPotUnits *units, int SpiralIndex, StructJunqueira2013 input);
double PotJunqueiraSpiralAmplitude(int SpiralIndex, double t, double R);
double PotJunqueiraSpiral(int SpiralIndex, double t, double R, double phi, double z);
void PotAccJunqueiraSpiral(int SpiralIndex, double t, double R, double phi, double z,
                          double *pot, double *a_R, double *a_phi, double *a_z);
double ForceRJunqueiraSpiral(int SpiralIndex, double t, double R, double phi, double z);
double ForceAJunqueiraSpiral(int SpiralIndex, double t, double R, double phi, double z);
double ForceZJunqueiraSpiral(int SpiralIndex, double t, double R, double phi, double z);
// Regular volume density and the separate z=0 sheet implied by the potential.
double RhoJunqueiraSpiral(int SpiralIndex, double t, double R, double phi, double z);
double SurfaceDensityJunqueiraSpiral(int SpiralIndex, double t, double R, double phi);
