// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

//#include "MilkyWayKinematicsAnalysis.h"
#include "MWPotUnits.h"

// Raw bar APIs use the build's native units. Angles are in radians.

enum {
    /* 0*/ NoBarModel,
    /* 1*/ DehnenBarModel,
    /* 2*/ LongMuraliBarModel,
    /* 3*/ MonariBarModel,
    /* 4*/ HuntBovyBarModel,
    /* 5*/ FerrersBarModel,
    /* 6*/ SormaniBarModel,
    /* 7*/ DwekBarModel,
    /* 8*/ McGoughBarModel,
    /* 9*/ WilliamsBarModel,
    /*10*/ LogarithmicBarModel,
    /*11*/ WeggGerhardBarModel,
    NymberOfBarModel,
};

enum{
    ConstWb,
    LinearDownWb,
    ExpDownWb,
    //SpeedDownWb,
    //SpeedUpWb,
    PeriodicWb,
};

typedef struct StructBarPotentilParametersDehnen2000_tag        StructDehnen2000;

struct StructBarPotentilParametersDehnen2000_tag{
    int BarModelID;
    int mode;
    double t0;      // start time of growth
    double t1;      // full amplitude time
    double te;      // end time
    double Wb;      // pattern speed
    double Rb;      // bar radius
    double alpha;   // strength parameter (Dehnen 1999)
    double Ab;      // amplitude (m=2)
    double A4;      // amplitude (m=4)
    double phib0;   // bar PA
    double phib;    // bar PA
    double R0;
    double V0;      // circular velocity at solar position
    double qb;      // flatness parameter (Binney 2018)
    double dWb;     // variable Wb

    // exp-down Wb
    double Wbf;     // pattern speed at and before t1 in ExpDownWb mode
    double tdown;   // speed down time-scale

    // amplitude damping
    double tbpx;    // damping start time 
    double tdamp;   // amplitude damping time-scale

    // Binney & Tremaine's logarithmic bar
    double qy;
    double qz;

    // Ferrers bar
    double Mbar;    // bar mass
    double rho0;    // central density
    double ab;
    double bb;
    double cb;
    
    // variance (McGough et al. 2020)
    double sigma2;
};

int GetNumberOfBars(void);
void GetBarModelName(int ModelID, char *fname);
int GetBarModelID(const int BarIndex);
int GetBarWbModelID(const int BarIndex);
void PrintBarModelID(void);
void PrintAllBarModels(void);
void InitializeVariableBarModel(const int BarIndex, double te);
double BarPatternSpeed(const int BarIndex, double t);
// ExpDownWb returns zero before t1 and the right-hand derivative at t1.
double dBarPatternSpeed(const int BarIndex, double t);
double BarPositionAngleFinal(const int BarIndex);
// Outside the table, LinearDownWb and PeriodicWb integrate the pattern speed from the nearest endpoint.
double BarPositionAngle(const int BarIndex, double t, double R);
double CalcCurrentBarPositionAngle(const int BarIndex, double tnow, double dt);
double CalcInitialBarPositionAngle(const int BarIndex, double tend, double dt);
double BarPhase(const int BarIndex, double t, double phi);
double DensityBar(const int BarIndex, double t, double R, double phi, double z, int BarModelID);
double PotBar(const int BarIndex, double t, double R, double phi, double z, int BarModelID);
double dPotBardR(const int BarIndex, double t, double R, double z, int BarModelID);
double ForceBarR(const int BarIndex, double t, double R, double phi, double z, int BarModelID);
double ForceBarA(const int BarIndex, double t, double R, double phi, double z, int BarModelID);
double ForceBarZ(const int BarIndex, double t, double R, double phi, double z, int BarModelID);
double TorqueBar(const int BarIndex, double t, double R, double phi, double z, int BarModelID);
double DensityBarTotal(double t, double R, double phi, double z, int *BarModelID);
double PotBarTotal(double t, double R, double phi, double z, int *BarModelID);
double ForceBarTotalR(double t, double R, double phi, double z, int *BarModelID);
double ForceBarTotalA(double t, double R, double phi, double z, int *BarModelID);
double ForceBarTotalZ(double t, double R, double phi, double z, int *BarModelID);
double TorqueBarTotal(double t, double R, double phi, double z, int *BarModelID);
double BarAmplitudeFromAlpha(double alpha, double Vc, double Rb, double R);
double BarStrengthParameter(double Amp, double Vc, double Rb, double R);
void SetBarDampingParameters(double fdamp);
double BarAmplitude(const int BarIndex, double t);
// For McGough and Williams-Evans bars this sets the major-axis half-length ab (kpc).
// A nonpositive or nonfinite half-length returns NaN for those models.
double SetBarLength(const int BarIndex, double Rbar);
// For the Williams-Evans model this returns ab, and Rb denotes the core radius.
double BarLength(const int BarIndex, double t);

// Uses input.BarModelID to select the initializer. Angles are in radians,
// Wb and Wbf in velocity/length, and time parameters in the time unit.
// ExpDownWb requires a positive, finite tdown and finite times t1 < te.
// Ab and A4 are in velocity squared except for dimensionless Sormani Ab.
// Returns nonzero on invalid input. Wegg-Gerhard uses slot 0, and Dwek-Wang
// has a separate initializer below.
int InitializeBarPotentialInUnits(const MWPotUnits *units, int BarIndex, StructDehnen2000 input);

void InitializeBarPotentialBinneyLogarithmic(const int BarIndex, StructDehnen2000 InputBarParam);
double RhoBinneyLogarithmicBar(const int BarIndex, double t, double R, double phi, double z);
double PotBinneyLogarithmicBar(const int BarIndex, double t, double R, double phi, double z);
double ForceXBinneyLogarithmicBar(const int BarIndex, double t, double x, double y, double z);
double ForceYBinneyLogarithmicBar(const int BarIndex, double t, double x, double y, double z);
double ForceRBinneyLogarithmicBar(const int BarIndex, double t, double R, double phi, double z);
double ForceABinneyLogarithmicBar(const int BarIndex, double t, double R, double phi, double z);
double ForceZBinneyLogarithmicBar(const int BarIndex, double t, double R, double phi, double z);

void InitializeBarPotentialDehnen(const int BarIndex, StructDehnen2000 InputBarParam);
double PotDehnenBar(const int BarIndex, double t, double R, double phi);
double ForceRDehnenBar(const int BarIndex, double t, double R, double phi);
double ForceADehnenBar(const int BarIndex, double t, double R, double phi);
double ForceZDehnenBar(const int BarIndex, double t, double R, double phi);

void InitializeBarPotentialMonari2016(const int BarIndex, StructDehnen2000 InputBarParam);
double PotMonari2016Bar(const int BarIndex, double t, double R, double phi, double z);
double ForceRMonariBar(const int BarIndex, double t, double R, double phi, double z);
double ForceAMonariBar(const int BarIndex, double t, double R, double phi, double z);
double ForceZMonariBar(const int BarIndex, double t, double R, double phi, double z);

void InitializeBarPotentialHuntBovy2018(const int BarIndex, StructDehnen2000 InputBarParam);
double PotHuntBovy2018Bar(const int BarIndex, double t, double R, double phi, double z);
double ForceRHuntBovy2018Bar(const int BarIndex, double t, double R, double phi, double z);
double ForceAHuntBovy2018Bar(const int BarIndex, double t, double R, double phi, double z);
double ForceZHuntBovy2018Bar(const int BarIndex, double t, double R, double phi, double z);

void InitializeBarPotentialSormani2015(const int BarIndex, StructDehnen2000 InputBarParam);
double RhoSormaniBar(const int BarIndex, double t, double R, double phi, double z);
double PotSormaniBar(const int BarIndex, double t, double R, double phi, double z);
double dPotSormaniBardR(const int BarIndex, double t, double R, double z);
double ForceRSormaniBar(const int BarIndex, double t, double R, double phi, double z);
double ForceASormaniBar(const int BarIndex, double t, double R, double phi, double z);
double ForceZSormaniBar(const int BarIndex, double t, double R, double phi, double z);

void InitializeBarPotentialLongMurali(const int BarIndex, StructDehnen2000 InputBarParam);
double PotLongMuraliBar(const int BarIndex, double t, double R, double phi, double z);
double ForceRLongMuraliBar(const int BarIndex, double t, double R, double phi, double z);
double ForceALongMuraliBar(const int BarIndex, double t, double R, double phi, double z);
double ForceZLongMuraliBar(const int BarIndex, double t, double R, double phi, double z);

void InitializeBarPotentialFerrers(const int BarIndex, StructDehnen2000 InputBarParam);
double CalcCoefficientsForFerrersBar(const int BarIndex, double t, double x, double y, double z);
double FerrersBarShortAxisLength(const int BarIndex, double t);
double QuadrupoleFerrersBar(const int BarIndex, double t);
double MbarFromQuadrupoleFerrersBar(double ab, double bb, double Qb);
void SetMtotFerrersBar(const int BarIndex, double rho0, double t);
double MtotFerrersBar(const int BarIndex);
double Rho0FerrersBar(const int BarIndex, double Mbar, double t);
double RhoFerrersBar(const int BarIndex, double t, double x, double y, double z);
double PotFerrersBar(const int BarIndex, double t, double x, double y, double z);
double ForceXFerrersBar(const int BarIndex, double t, double x, double y, double z);
double ForceYFerrersBar(const int BarIndex, double t, double x, double y, double z);
double ForceRFerrersBar(const int BarIndex, double t, double R, double phi, double z);
double ForceAFerrersBar(const int BarIndex, double t, double R, double phi, double z);
double ForceZFerrersBar(const int BarIndex, double t, double R, double phi, double z);
double PotAccFerrersBar(const int BarIndex, double t, double R, double phi, double z, double *pot, double *a_R, double *a_phi, double *a_z);
double RhoPotAccFerrersBar(const int BarIndex, double t, double R,
        double phi, double z, double *rho, double *pot, double *a_R, double *a_phi, double *a_z);
void PotAccFerrersBarTotal(double t, double R, double phi, double z, double *pot, double *a_R, double *a_phi, double *a_z);
double RhoFerrersBarMonopole(const int BarIndex, double r);
double MrFerrersBarMonopole(const int BarIndex, double r);
double ForceRFerrersBarMonopole(const int BarIndex, double r);

void InitializeBarPotentialWeggGerhard(const int BarIndex, StructDehnen2000 InputBarParam);
double RhoWeggGerhardBar(const int BarIndex, double t, double R, double phi, double z);
double PotWeggGerhardBar(const int BarIndex, double t, double R, double phi, double z);
double ForceRWeggGerhardBar(const int BarIndex, double t, double R, double phi, double z);
double ForceAWeggGerhardBar(const int BarIndex, double t, double R, double phi, double z);
double ForceZWeggGerhardBar(const int BarIndex, double t, double R, double phi, double z);
void RhoPotAccWeggGerhardBar(const int BarIndex, double t, double R, double phi, double z, double *rho, double *pot, double *a_R, double *a_phi, double *a_z);


// ab is the major-axis half-length. ab, sigma2, qb and bb must be positive and finite.
// Growth requires finite t0<=t1 and is instantaneous when they are equal. A finite
// t1<0 bypasses growth. Damping begins at tbpx when tdamp>0.
// ExpDownWb requires a positive, finite tdown and finite times t1 < te. Invalid values are
// reported to stderr and leave the selected bar slot unchanged.
void InitializeBarPotentialMcGough(const int BarIndex, StructDehnen2000 InputBarParam);
double RhoMcGoughBar(const int BarIndex, double t, double R, double phi, double z);
double PotMcGoughBar(const int BarIndex, double t, double R, double phi, double z);
double ForceRMcGoughBar(const int BarIndex, double t, double R, double phi, double z);
double ForceAMcGoughBar(const int BarIndex, double t, double R, double phi, double z);
double ForceZMcGoughBar(const int BarIndex, double t, double R, double phi, double z);
double RhoPotAccMcGoughBar(const int BarIndex, double t, double R, double phi, double z, double *rho, double *pot, double *a_R, double *a_phi, double *a_z);

// ab and Rb must be positive and finite, and qb must be finite and exceed 1/sqrt(2).
// V0, t0 and t1 must be finite. Growth requires t0 <= t1 and is disabled by t1 < 0.
// Wb, tdamp and tbpx must be finite. LinearDownWb requires te != 0.
// ExpDownWb requires a positive, finite tdown and finite times t1 < te.
// Invalid values are reported to stderr and leave the selected bar slot unchanged.
void InitializeBarPotentialWilliamsEvans(const int BarIndex, StructDehnen2000 InputBarParam);
double RhoWilliamsEvansBar(const int BarIndex, double t, double R, double phi, double z);
double PotWilliamsEvansBar(const int BarIndex, double t, double R, double phi, double z);
double ForceRWilliamsEvansBar(const int BarIndex, double t, double R, double phi, double z);
double ForceAWilliamsEvansBar(const int BarIndex, double t, double R, double phi, double z);
double ForceZWilliamsEvansBar(const int BarIndex, double t, double R, double phi, double z);

// rs, x0, y0, z0 and q2 must be positive and finite. LinearDownWb requires te != 0.
// For the 20-term expansion, rs must be between 0.5 and 1.5 times
// max(x0, y0, z0, z0/sqrt(q2)), inclusive. Rejected inputs preserve the existing bar.
// The direct initializer reports these errors to stderr.
void InitializeBarPotentialDwekWang(StructWang2012 MWParamWang2012);
// Returns nonzero on invalid input.
int InitializeBarPotentialDwekWangInUnits(const MWPotUnits *units, StructWang2012 input);
double RhoDwekWangBar(double t, double R, double phi, double z);
double PotAccDwekWangBar(double t, double R, double phi, double z, double *Pot, double *a_R, double *a_phi, double *a_z);
double PotDwekWangBar(double t, double R, double phi, double z);
double ForceRDwekWangBar(double t, double R, double phi, double z);
double ForceADwekWangBar(double t, double R, double phi, double z);
double ForceZDwekWangBar(double t, double R, double phi, double z);
