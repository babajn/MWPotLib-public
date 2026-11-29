// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef __STACKEL_POTENTIAL_H_INCLUDED__
#define __STACKEL_POTENTIAL_H_INCLUDED__
typedef struct StructStackelPotentialParameters_tag{
    double k;   // mass fraction
    double a;   // alpha = -a^2
    double c;   // gamma = -c^2
    double lam;
    double nu;
} ParamStackel;
#endif

void IntegralsForStackel(double pos[], double vel[], double Mt, double alpha, double gamma, double *Pot, double Int[]);

double PotBatsleerDejonghe1994(double R, double z, double aD, double cD, double aH, double cH, double k, double Mt);
double RhoBatsleerDejonghe1994(double R, double z, double aD, double cD, double aH, double cH, double k, double Mt);
double ForceRBatsleerDejonghe1994(double R, double z, double aD, double cD, double aH, double cH, double k, double Mt);
double ForceZBatsleerDejonghe1994(double R, double z, double aD, double cD, double aH, double cH, double k, double Mt);
double ForceRBatsleerDejonghe1994Halo(double R, double z, double aD, double cD, double aH, double cH, double k, double Mt);
double ForceZBatsleerDejonghe1994Halo(double R, double z, double aD, double cD, double aH, double cH, double k, double Mt);
double ForceRBatsleerDejonghe1994Disk(double R, double z, double aD, double cD, double aH, double cH, double k, double Mt);
double ForceZBatsleerDejonghe1994Disk(double R, double z, double aD, double cD, double aH, double cH, double k, double Mt);

double PotFamaeyDejonghe2003(double R, double z, double Mt, ParamStackel thin, ParamStackel thick, ParamStackel  halo);
double RhoFamaeyDejonghe2003(double R, double z, double Mt, ParamStackel thin, ParamStackel thick, ParamStackel  halo);
double ForceRFamaeyDejonghe2003(double R, double z, double Mt, ParamStackel thin, ParamStackel thick, ParamStackel  halo);
double ForceZFamaeyDejonghe2003(double R, double z, double Mt, ParamStackel thin, ParamStackel thick, ParamStackel  halo);

double ForceRFamaeyDejonghe2003Thin(double R, double z, double Mt, ParamStackel thin, ParamStackel thick, ParamStackel  halo);
double ForceRFamaeyDejonghe2003Thick(double R, double z, double Mt, ParamStackel thin, ParamStackel thick, ParamStackel  halo);
double ForceRFamaeyDejonghe2003Halo(double R, double z, double Mt, ParamStackel thin, ParamStackel thick, ParamStackel  halo);

