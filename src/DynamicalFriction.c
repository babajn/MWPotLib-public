// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

#include "config.h"
#include "DynamicalFriction.h"
#include "MilkyWayPotential.h"

static double GravConst = MWPOT_G;

/// Coulomb logarithm
// ref. Hashimoto et al. 2003
double lnLamb(double r, double e){
    return MAX(0.0,log(r/(1.4*e)));
}

/// ref. Eq.(7.18) of Binney & Tremaine 1987
// Hashimoto et al. 2003
void GetForceDynamicalFriction(double Acc[], double r, double Msat, double Rsat, double vel[], int MWModelID){
    double rho_h = DensityHalo(r,0.0,MWModelID);
    double sig_v = SigvHalo(r,MWModelID);
    double v = NORM(vel);
    double X = v/(sqrt(2.0)*sig_v);
    double soft = Rsat;
    double a_df = -(4.0*PI*lnLamb(r,soft)*SQ(GravConst)*rho_h*Msat/CUBE(v))*(gsl_sf_erf(X)-2*X*exp(-SQ(X))/sqrt(PI));
    //fprintf(stderr," rho_h = %e sig_v = %f v = %f X = %f\n",
    //        rho_h*CUBE(MWPOT_PC)/MWPOT_MSUN,sig_v/MWPOT_KMS,v/MWPOT_KMS,X);
    for(int dim=0; dim<3; dim++)
        Acc[dim] = a_df*vel[dim];
    return ;
}

void GetForceDynamicalFrictionTotal(double Acc[], double R, double z, double Msat, double Rsat, double vel[], int MWModelID){
    double r     = sqrt(SQ(R)+SQ(z));
    double rho_h = DensityTotal(R,z,MWModelID);
    double sig_v = SigvHalo(r,MWModelID);
    double v = NORM(vel);
    double X = v/(sqrt(2.0)*sig_v);
    double soft = Rsat;
    double a_df = -(4.0*PI*lnLamb(r,soft)*SQ(GravConst)*rho_h*Msat/CUBE(v))*(gsl_sf_erf(X)-2*X*exp(-SQ(X))/sqrt(PI));
    //fprintf(stderr," rho_h = %e sig_v = %f v = %f X = %f\n",
    //        rho_h*CUBE(MWPOT_PC)/MWPOT_MSUN,sig_v/MWPOT_KMS,v/MWPOT_KMS,X);
    for(int dim=0; dim<3; dim++)
        Acc[dim] = a_df*vel[dim];
    return ;
}


