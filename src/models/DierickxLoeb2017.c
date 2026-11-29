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


void InitializeMilkyWayPotentialDierickxLoeb2017(void){
    /// ref. Dierickx & Loeb, ApJ, 836, 92, (2017)
    
    MWParamDierickxLoeb2017.R0  = 8.0*MWPOT_KPC;
    MWParamDierickxLoeb2017.SolarMotionID = SolarMotionSchonrich2009;
    
    // halo: Hernquist 
    MWParamDierickxLoeb2017.Mh  = 1.25e+12*MWPOT_MSUN;
    MWParamDierickxLoeb2017.Rh  = 38.35*MWPOT_KPC;

    // disk: 
    MWParamDierickxLoeb2017.Md  = 0.065*MWParamDierickxLoeb2017.Mh;
    MWParamDierickxLoeb2017.b0  = 3.5*MWPOT_KPC;
    MWParamDierickxLoeb2017.c0  = 0.15*MWParamDierickxLoeb2017.b0;
   
    // bulge: Hernquist
    MWParamDierickxLoeb2017.Mb  = 0.01*MWParamDierickxLoeb2017.Mh;
    MWParamDierickxLoeb2017.Rb  = 0.2*MWParamDierickxLoeb2017.b0;

    RefreshSpiralCircularVelocityTables(MWModelDierickxLoeb2017);
    return ;
}

double DensityDierickxLoeb2017(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    double Rhoh = RhoHernquist(r,MWParamDierickxLoeb2017.Mh,MWParamDierickxLoeb2017.Rh);
    double Rhob = RhoHernquist(r,MWParamDierickxLoeb2017.Mb,MWParamDierickxLoeb2017.Rb);
    double Rhod = RhoExpDiskSpherical(r,MWParamDierickxLoeb2017.Md,MWParamDierickxLoeb2017.b0,MWParamDierickxLoeb2017.c0);
    return Rhoh + Rhob + Rhod;
}

double PotDierickxLoeb2017(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    double Rhoh = PotHernquist(r,MWParamDierickxLoeb2017.Mh,MWParamDierickxLoeb2017.Rh);
    double Rhob = PotHernquist(r,MWParamDierickxLoeb2017.Mb,MWParamDierickxLoeb2017.Rb);
    double Rhod = PotExpDiskSpherical(r,MWParamDierickxLoeb2017.Md,MWParamDierickxLoeb2017.b0,MWParamDierickxLoeb2017.c0);
    return PotSMBH(r,GMsmbh) + Rhoh + Rhob + Rhod;
}

double ForceRDierickxLoeb2017(double R, double z){
    double r    = sqrt(SQ(R)+SQ(z));
    double Frs  = ForceSMBH(r,GMsmbh)*R/r;
    double Frh  = ForceRHernquist(R,z,MWParamDierickxLoeb2017.Mh,MWParamDierickxLoeb2017.Rh);
    double Frb  = ForceRHernquist(R,z,MWParamDierickxLoeb2017.Mb,MWParamDierickxLoeb2017.Rb);
    double Frd  = ForceRExpDiskSpherical(R,z,MWParamDierickxLoeb2017.Md,MWParamDierickxLoeb2017.b0,MWParamDierickxLoeb2017.c0);
    return Frs + Frh + Frb + Frd;
}
double ForceZDierickxLoeb2017(double R, double z){
    double r    = sqrt(SQ(R)+SQ(z));
    double Fzs  = ForceSMBH(r,GMsmbh)*z/r;
    double Fzh  = ForceZHernquist(R,z,MWParamDierickxLoeb2017.Mh,MWParamDierickxLoeb2017.Rh);
    double Fzb  = ForceZHernquist(R,z,MWParamDierickxLoeb2017.Mb,MWParamDierickxLoeb2017.Rb);
    double Fzd  = ForceZExpDiskSpherical(R,z,MWParamDierickxLoeb2017.Md,MWParamDierickxLoeb2017.b0,MWParamDierickxLoeb2017.c0);
    return Fzs + Fzh + Fzb + Fzd;
}

double CircularVelocityDierickxLoeb2017(double R){
    double z = 0.e0;
    double Vcs = -R*ForceSMBH(R,GMsmbh);
    double Vch = -R*ForceRHernquist(R,z,MWParamDierickxLoeb2017.Mh,MWParamDierickxLoeb2017.Rh);
    double Vcb = -R*ForceRHernquist(R,z,MWParamDierickxLoeb2017.Mb,MWParamDierickxLoeb2017.Rb);
    double Vcd = -R*ForceRExpDiskSpherical(R,z,MWParamDierickxLoeb2017.Md,MWParamDierickxLoeb2017.b0,MWParamDierickxLoeb2017.c0);
    return sqrt(Vcs + Vch + Vcb + Vcd); ///MWPOT_KMS;
}
