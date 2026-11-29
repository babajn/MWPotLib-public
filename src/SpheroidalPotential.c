// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

#include "config.h"
#include "SpecialFunctions.h"
#include "SpheroidalPotential.h"
//#include <gsl/gsl_sf_bessel.h>
//#include <gsl/gsl_sf_erf.h>
//#include "RandomNumberGenerator.h"

static double GravConst = MWPOT_G;


//// Launhardt et al. (2002)'s NSD
// ref. Sormani et al. 2020, MNRAS, 499, 7
// rho1 = 15.2e+10 Msun/kpc^3, rho2 = 3.9*rho1
// R1 = 120 pc, R2 = 220 pc, z0 = 45 pc
// nR = 5, nz = 1.4
const double ln2 = 0.693147180559945; // ln(2)
static double rho_R_integrand(double R, double R0, double nR){
    return exp(-ln2*pow(R/R0,nR)); 
}
static double rho_z_integrand(double z, double z0, double nz){
    return exp(-ln2*pow(fabs(z)/z0,nz)); 
}
double RhoNSDLaunhardt2002(double R, double z, double rho0[2], double R0[2], double z0, double nR, double nz){
    double radial = rho0[0]*rho_R_integrand(R,R0[0],nR)
                  + rho0[1]*rho_R_integrand(R,R0[1],nR);
    return radial*rho_z_integrand(z,z0,nz);
}
// NSD gravitational fields are unavailable until the density integrals are implemented.
void PotAccNSDLaunhardt2002(double R, double z, double rho[2], double R0[2], double z0, double nR, double nz, double *aR, double *az, double *pot){
    *aR = *az = *pot = NAN;
}
double PotNSDLaunhardt2002(double R, double z, double rho[2], double R0[2], double z0, double nR, double nz){
    return NAN;
}
double ForceRNSDLaunhardt2002(double R, double z, double rho[2], double R0[2], double z0, double nR, double nz){
    return NAN;
}
double ForceZNSDLaunhardt2002(double R, double z, double rho[2], double R0[2], double z0, double nR, double nz){
    return NAN;
}

//// Chatzopoulos et al. (2015)'s NSD
// ref. Sormani et al. 2020, MNRAS, 499, 7
// rho0 = (3-gamma)*M/(4.*pi*q*a0^3)
// gamma = 0.07, q = 0.28, a0 = 182 pc, M = 6.2e9 Msun
double RhoNSDChatzopoulos2015(double R, double z, double rho0, double a0, double q, double gamma){
    double a = sqrt(SQ(R)+SQ(z/q));
    double x = a/a0;
    return rho0*pow(x,-gamma)*pow(1.+x,gamma-4.);
}
void PotAccNSDChatzopoulos2015(double R, double z, double rho0, double a0, double q, double gamma, double *aR, double *az, double *pot){
    *aR = *az = *pot = NAN;
}
double PotNSDChatzopoulos2015(double R, double z, double rho0, double a0, double q, double gamma){
    return NAN;
}
double ForceRNSDChatzopoulos2015(double R, double z, double rho0, double a0, double q, double gamma){
    return NAN;
}
double ForceZNSDChatzopoulos2015(double R, double z, double rho0, double a0, double q, double gamma){
    return NAN;
}

//// Gallego-Cano et al.(2020)'s NSD
// ref. Sormani et al. 2020, MNRAS, 499, 7
// q = 0.37
// n1 = 0.72, n2  = 0.79
// R1 = 5.06 pc, R2 = 24.6 pc
// rho1/rho2 = 1.311, rho2 = 170e10 Msun/kpc^3
double RhoNSDGallegoCano2020(double R, double z, double rho0[2], double R0[2], double n[2], double q){
    double a = sqrt(SQ(R)+SQ(z/q));
    return rho0[0]*exp(-pow(a/R0[0],n[0])) + rho0[1]*exp(-pow(a/R0[1],n[1]));
}
void PotAccNSDGallegoCano2020(double R, double z, double rho0[2], double R0[2], double n[2], double q, double *aR, double *az, double *pot){
    *aR = *az = *pot = NAN;
}
double PotNSDGallegoCano2020(double R, double z, double rho0[2], double R0[2], double n[2], double q){
    return NAN;
}
double ForceRNSDGallegoCano2020(double R, double z, double rho0[2], double R0[2], double n[2], double q){
    return NAN;
}
double ForceZNSDGallegoCano2020(double R, double z, double rho0[2], double R0[2], double n[2], double q){
    return NAN;
}

