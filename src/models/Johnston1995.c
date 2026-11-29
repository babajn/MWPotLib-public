// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

#include "config.h"
#include "SolarMotionParameters.h"
#include "MilkyWayPotential.h"
#include "SphericalPotential.h"
#include "DiskPotential.h"
#include "SpiralPotential.h"
#include "BarPotential.h"
#include "StackelAxisymmetric.h"
#include "MilkyWayPotentialInternal.h"


// ref. Johnston et al. 1995; Law et al. 2005, ApJ, 619, 807
void InitializeMilkyWayPotentialJohnston1995(void){

    MWParamJohnston1995.R0            = 7.0*MWPOT_KPC;
    MWParamJohnston1995.SolarMotionID = SolarMotionSchonrich2009;

    // Miyamoto-Nagai potential
    double alpha = 1.00;
    MWParamJohnston1995.Md = alpha*1.e+11*MWPOT_MSUN;
    MWParamJohnston1995.ad = 6.50*MWPOT_KPC;
    MWParamJohnston1995.bd = 0.26*MWPOT_KPC;

    // Hernquist bulge
    MWParamJohnston1995.Mb = 3.4e+10*MWPOT_MSUN;
    MWParamJohnston1995.Rb = 0.7*MWPOT_KPC;
    
    // logarithmic halo
    MWParamJohnston1995.Vh = sqrt(2.)*114.0*MWPOT_KMS;
    MWParamJohnston1995.Rh = 12.0*MWPOT_KPC;
    MWParamJohnston1995.qp = 1.e0;

    RefreshSpiralCircularVelocityTables(MWModelJohnston1995);
    return ;
}

double DensityJohnston1995(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    double Rhoh = RhoLogarithmic(r,MWParamJohnston1995.Vh,MWParamJohnston1995.Rh);
    double Rhob = RhoHernquist(r,MWParamJohnston1995.Mb,MWParamJohnston1995.Rb);
    double Rhod = RhoMiyamotoNagai1(R,z,MWParamJohnston1995.Md,MWParamJohnston1995.ad,MWParamJohnston1995.bd);
    return Rhoh + Rhob + Rhod;
}

double PotJohnston1995(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    double Rhoh = PotLogarithmic(r,MWParamJohnston1995.Vh,MWParamJohnston1995.Rh);
    double Rhob = PotHernquist(r,MWParamJohnston1995.Mb,MWParamJohnston1995.Rb);
    double Rhod = PotMiyamotoNagai1(R,z,MWParamJohnston1995.Md,MWParamJohnston1995.ad,MWParamJohnston1995.bd);
    return PotSMBH(r,GMsmbh) + Rhoh + Rhob + Rhod;
}

double ForceRJohnston1995(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    double Frs  = ForceSMBH(r,GMsmbh)*R/r;
    double Frh  = ForceRLogarithmic(R,z,MWParamJohnston1995.Vh,MWParamJohnston1995.Rh);
    double Frb  = ForceRHernquist(R,z,MWParamJohnston1995.Mb,MWParamJohnston1995.Rb);
    double Frd  = ForceRMiyamotoNagai1(R,z,MWParamJohnston1995.Md,MWParamJohnston1995.ad,MWParamJohnston1995.bd);
    return Frs + Frh + Frb + Frd;
}
double ForceZJohnston1995(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    double Fzs  = ForceSMBH(r,GMsmbh)*z/r;
    double Fzh  = ForceZLogarithmic(R,z,MWParamJohnston1995.Vh,MWParamJohnston1995.Rh);
    double Fzb  = ForceZHernquist(R,z,MWParamJohnston1995.Mb,MWParamJohnston1995.Rb);
    double Fzd  = ForceZMiyamotoNagai1(R,z,MWParamJohnston1995.Md,MWParamJohnston1995.ad,MWParamJohnston1995.bd);
    return Fzs + Fzh + Fzb + Fzd;
}

double CircularVelocityJohnston1995(double R){
    double z = 0.e0;
    double Vcs = -R*ForceSMBH(R,GMsmbh);
    double Vch = -R*ForceRLogarithmic(R,z,MWParamJohnston1995.Vh,MWParamJohnston1995.Rh);
    double Vcb = -R*ForceRHernquist(R,z,MWParamJohnston1995.Mb,MWParamJohnston1995.Rb);
    double Vcd = -R*ForceRMiyamotoNagai1(R,z,MWParamJohnston1995.Md,MWParamJohnston1995.ad,MWParamJohnston1995.bd);
    return sqrt(Vcs + Vch + Vcb + Vcd); ///MWPOT_KMS;
}
