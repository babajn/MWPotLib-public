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


void InitializeMilkyWayPotentialWatkins2018(void){
    /// ref. Watkins, ApJ, (2018)
    
    MWParamWatkins2018.R0    = 8.5*MWPOT_KPC;
    MWParamWatkins2018.SolarMotionID = SolarMotionSchonrich2009;

    // disk: Miyamoto-Nagai potential
    MWParamWatkins2018.Md  = 6.8e+10*MWPOT_MSUN;
    MWParamWatkins2018.ad  = 3.0*MWPOT_KPC;
    MWParamWatkins2018.bd  = 280.0*MWPOT_PC;
   
    // bulge: Hernquist
    MWParamWatkins2018.Mb  = 5.0e+9*MWPOT_MSUN;
    MWParamWatkins2018.Rb  = 1.0*MWPOT_KPC;
    
    // nucleus: Hernquist
    MWParamWatkins2018.Mc  = 1.71e+9*MWPOT_MSUN;
    MWParamWatkins2018.Rc  = 70.0*MWPOT_PC;
    
    // halo: NFW
    //MWParamWatkins2018.Mh   = 5.4e+11*MWPOT_MSUN; // Mvir
    //MWParamWatkins2018.Mh   = 9.481e+11*MWPOT_MSUN;
    MWParamWatkins2018.Mh   = 1.28e+12*MWPOT_MSUN
                            - MWParamWatkins2018.Md
                            - MWParamWatkins2018.Mb
                            - MWParamWatkins2018.Mc;
    MWParamWatkins2018.Rh   = 15.62*MWPOT_KPC;    // Rs
    MWParamWatkins2018.Cnfw = 13.7;

    RefreshSpiralCircularVelocityTables(MWModelWatkins2018);
    return ;
}

double DensityWatkins2018(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    double rvir = MWParamWatkins2018.Cnfw*MWParamWatkins2018.Rh;
    double Rhoh = RhoNFW(r,MWParamWatkins2018.Mh,rvir,MWParamWatkins2018.Cnfw);
    double Rhob = RhoHernquist(r,MWParamWatkins2018.Mb,MWParamWatkins2018.Rb);
    double Rhoc = RhoHernquist(r,MWParamWatkins2018.Mc,MWParamWatkins2018.Rc);
    double Rhod = RhoMiyamotoNagai1(R,z,MWParamWatkins2018.Md,MWParamWatkins2018.ad,MWParamWatkins2018.bd);
    return Rhoh + Rhoc + Rhob + Rhod;
}

double PotWatkins2018(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    double rvir = MWParamWatkins2018.Cnfw*MWParamWatkins2018.Rh;
    double Rhoh = PotNFW(r,MWParamWatkins2018.Mh,rvir,MWParamWatkins2018.Cnfw);
    double Rhob = PotHernquist(r,MWParamWatkins2018.Mb,MWParamWatkins2018.Rb);
    double Rhoc = PotHernquist(r,MWParamWatkins2018.Mc,MWParamWatkins2018.Rc);
    double Rhod = PotMiyamotoNagai1(R,z,MWParamWatkins2018.Md,MWParamWatkins2018.ad,MWParamWatkins2018.bd);
    return PotSMBH(r,GMsmbh) + Rhoh + Rhob + Rhoc + Rhod;
}

double ForceRWatkins2018(double R, double z){
    double rvir = MWParamWatkins2018.Cnfw*MWParamWatkins2018.Rh;
    double r    = sqrt(SQ(R)+SQ(z));
    double Frs  = ForceSMBH(r,GMsmbh)*R/r;
    double Frh  = ForceRNFW(R,z,MWParamWatkins2018.Mh,rvir,MWParamWatkins2018.Cnfw);
    double Frb  = ForceRHernquist(R,z,MWParamWatkins2018.Mb,MWParamWatkins2018.Rb);
    double Frc  = ForceRHernquist(R,z,MWParamWatkins2018.Mc,MWParamWatkins2018.Rc);
    double Frd  = ForceRMiyamotoNagai1(R,z,MWParamWatkins2018.Md,MWParamWatkins2018.ad,MWParamWatkins2018.bd);
    return Frs + Frh + Frb + Frc + Frd;
}
double ForceZWatkins2018(double R, double z){
    double rvir = MWParamWatkins2018.Cnfw*MWParamWatkins2018.Rh;
    double r    = sqrt(SQ(R)+SQ(z));
    double Fzs  = ForceSMBH(r,GMsmbh)*z/r;
    double Fzh  = ForceZNFW(R,z,MWParamWatkins2018.Mh,rvir,MWParamWatkins2018.Cnfw);
    double Fzb  = ForceZHernquist(R,z,MWParamWatkins2018.Mb,MWParamWatkins2018.Rb);
    double Fzc  = ForceZHernquist(R,z,MWParamWatkins2018.Mc,MWParamWatkins2018.Rc);
    double Fzd  = ForceZMiyamotoNagai1(R,z,MWParamWatkins2018.Md,MWParamWatkins2018.ad,MWParamWatkins2018.bd);
    return Fzs + Fzh + Fzb + Fzc + Fzd;
}

double CircularVelocityWatkins2018(double R){
    double z = 0.e0;
    double rvir = MWParamWatkins2018.Cnfw*MWParamWatkins2018.Rh;
    double Vcs  = -R*ForceSMBH(R,GMsmbh);
    double Vch  = -R*ForceRNFW(R,z,MWParamWatkins2018.Mh,rvir,MWParamWatkins2018.Cnfw);
    double Vcb  = -R*ForceRHernquist(R,z,MWParamWatkins2018.Mb,MWParamWatkins2018.Rb);
    double Vcc  = -R*ForceRHernquist(R,z,MWParamWatkins2018.Mc,MWParamWatkins2018.Rc);
    double Vcd  = -R*ForceRMiyamotoNagai1(R,z,MWParamWatkins2018.Md,MWParamWatkins2018.ad,MWParamWatkins2018.bd);
    return sqrt(Vcs + Vch + Vcb + Vcc + Vcd); ///MWPOT_KMS;
}
