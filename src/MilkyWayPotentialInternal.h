// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

// Declarations shared by MilkyWayPotential.c and models/*.c (not part of the public API).
#ifndef MILKYWAYPOTENTIALINTERNAL_H
#define MILKYWAYPOTENTIALINTERNAL_H

//#define BABA2025_MW

// central black hole (MilkyWayPotential.c)
extern double Msmbh;
extern double GMsmbh;
double MrSMBH(double r, double GM);
double RhoSMBH(double r, double GM);
double PotSMBH(double r, double GM);
double ForceSMBH(double r, double GM);

// parameters of each model (defined in MilkyWayPotential.c)
extern StructFlynn1996          MWParamFlynn1996;
extern StructIrrgang2013        MWParamIrrgang2013;
extern StructPouliasis2017      MWParamPouliasis2017;
extern StructBarros2016         MWParamBarros2016;
extern StructWang2012           MWParamWang2012;
extern StructBovy2015           MWParamBovy2015;
extern StructWatkins2018        MWParamWatkins2018;
extern StructDierickxLoeb2017   MWParamDierickxLoeb2017;
extern StructBaba2018           MWParamBaba2018;
extern StructFlynn1996          MWParamJilkova2012;
extern StructJohnston1995       MWParamJohnston1995;
extern StructBatsleer1994       MWParamBatsleer1994;
extern StructFamaey2003         MWParamFamaey2003;
extern StructAthanassoula1992   MWParamAthanassoula1992;
extern StructBinneyLogarithmic  MWParamBinneyLogarithmic;

// helpers used across files
enum { MWPotAllModels = -1 };
void RefreshSpiralCircularVelocityTables(int model);
double PotAxisymmetricWang2012(double R, double z);
void PotForceBovy2015(double R, double z, double *pot, double *fR, double *fZ);
void PotForceBatsleer1994(double R, double z, double *pot, double *fR, double *fZ);
void PotForceBatsleerDejonghe1994(double R, double z, double aD, double cD, double aH, double cH,
                                  double k, double Mt, double *pot, double *fR, double *fZ);
void PotAccLongMuraliBar(const int BarIndex, double t, double R, double phi, double z,
                         double *pot, double *a_R, double *a_phi, double *a_z);
void PotAccMcGoughBar(int index, double t, double R, double phi, double z,
                     double *pot, double *a_R, double *a_phi, double *a_z);

#endif
