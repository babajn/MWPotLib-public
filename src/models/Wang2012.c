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


void InitializeMilkyWayPotentialWang2012(void){
    /// ref. Wang et al., MNRAS, 427, 1429, (2012)

    MWParamWang2012.R0            =  8.3*MWPOT_KPC;
    MWParamWang2012.SolarMotionID = SolarMotionSchonrich2009;
    
    // Dwek bar
    MWParamWang2012.Mb   =  2.e10*MWPOT_MSUN;
    MWParamWang2012.rs   =  1.0*MWPOT_KPC;
    MWParamWang2012.x0   =  1.49*MWPOT_KPC;
    MWParamWang2012.y0   =  0.58*MWPOT_KPC;
    MWParamWang2012.z0   =  0.40*MWPOT_KPC;
    MWParamWang2012.q2   =  SQ(0.6);
    MWParamWang2012.Wb   = -60.0*MWPOT_KMS/MWPOT_KPC;
    MWParamWang2012.phib = -20.*DegToRad;    // azimuth angle at R = R0
    MWParamWang2012.te   =  3.*MWPOT_GYR;
    
    // disk: Miyamoto-Nagai potential
#if 0
    // (from Pouliasis+2017 II) 
    //MWParamWang2012.Md = 1.6e+3*2.32e+7*MWPOT_MSUN;
    //MWParamWang2012.ad = 4.8*MWPOT_KPC;
    //MWParamWang2012.bd = 0.25*MWPOT_KPC;
    // (from Irrgang+2013 III)
    //MWParamWang2012.Md = 3096*2.325e+7*MWPOT_MSUN;
    MWParamWang2012.Md = 2300*2.325e+7*MWPOT_MSUN;
    MWParamWang2012.ad = 3.262*MWPOT_KPC;
    MWParamWang2012.bd = 0.289*MWPOT_KPC;
#else
    // (from Wang et al. 2012) 
    MWParamWang2012.Md = 1.e+11*MWPOT_MSUN;
    MWParamWang2012.ad = 6.5*MWPOT_KPC;
    MWParamWang2012.bd = 0.26*MWPOT_KPC;
#endif
    
    // logarithmic halo
    // from Flynn et al. 1996
    //MWParamWang2012.Vh = 220*MWPOT_KMS;
    //MWParamWang2012.Rh = 8.5*MWPOT_KPC;
    // from Barros et al. 2016
    MWParamWang2012.Vh = 166*MWPOT_KMS;
    MWParamWang2012.Rh = 5.4*MWPOT_KPC;

    InitializeBarPotentialDwekWang(MWParamWang2012);

    return ;
}

double DensityWang2012(double R, double z){
    double r    = sqrt(SQ(R)+SQ(z));
    double te   = 5.0*MWPOT_GYR;
    //double phi  = (90+20)*DegToRad;   // mid-axis
    double phi  = 20*DegToRad; // major-axis
    double Rhob = RhoDwekWangBar(te,R,phi,z);
    double Rhoh = RhoLogarithmic(r,MWParamWang2012.Vh,MWParamWang2012.Rh);
    double Rhod = RhoMiyamotoNagai1(R,z,MWParamWang2012.Md,MWParamWang2012.ad,MWParamWang2012.bd);
    return Rhob + Rhoh + Rhod;
}

double Density2DWang2012(double t, double R, double phi, double z){
    if(R==0.e0) phi = 0.e0;
    double r    = sqrt(SQ(R)+SQ(z));
    double te   = t; 
    //double phi  = 20*DegToRad; // major-axis
    double Rhob = RhoDwekWangBar(te,R,phi,z);
    double Rhoh = RhoLogarithmic(r,MWParamWang2012.Vh,MWParamWang2012.Rh);
    double Rhod = RhoMiyamotoNagai1(R,z,MWParamWang2012.Md,MWParamWang2012.ad,MWParamWang2012.bd);
    return Rhob + Rhoh + Rhod;
}

double PotAxisymmetricWang2012(double R, double z){
    double r = hypot(R,z);
    double disk = PotMiyamotoNagai1(R,z,MWParamWang2012.Md,MWParamWang2012.ad,MWParamWang2012.bd);
    double halo = PotLogarithmic(r,MWParamWang2012.Vh,MWParamWang2012.Rh);
    return PotSMBH(r,GMsmbh) + disk + halo;
}

double PotWang2012(double R, double z){
    double t = 5.0*MWPOT_GYR;
    double phi = 20*DegToRad; // major-axis
    return Pot2DWang2012(t,R,phi,z);
}

double Pot2DWang2012(double t, double R, double phi, double z){
    double bar, a_R, a_phi, a_z;
    PotAccDwekWangBar(t,R,phi,z,&bar,&a_R,&a_phi,&a_z);
    return PotAxisymmetricWang2012(R,z) + bar;
}

double ForceRWang2012(double R, double z){
    // without triaxial bulge force
    double r   = sqrt(SQ(R)+SQ(z));
    double Frs = ForceSMBH(r,GMsmbh)*R/r;
    double Frd = ForceRMiyamotoNagai1(R,z,MWParamWang2012.Md,MWParamWang2012.ad,MWParamWang2012.bd);
    double Frh = ForceRLogarithmic(R,z,MWParamWang2012.Vh,MWParamWang2012.Rh);
    return Frs + Frd + Frh;
}
double ForceZWang2012(double R, double z){
    // without triaxial bulge force
    double r   = sqrt(SQ(R)+SQ(z));
    double Fzs = ForceSMBH(r,GMsmbh)*z/r;
    double Fzd = ForceZMiyamotoNagai1(R,z,MWParamWang2012.Md,MWParamWang2012.ad,MWParamWang2012.bd);
    double Fzh = ForceZLogarithmic(R,z,MWParamWang2012.Vh,MWParamWang2012.Rh);
    return Fzs + Fzd + Fzh;
}

double CircularVelocityWang2012(double R){
    double phi = (90+20)*DegToRad, z = 0.e0;
    double Pot, a_r, a_phi, a_theta;
    PotAccDwekWangBar(5.0*MWPOT_GYR,R,phi,z,&Pot,&a_r,&a_phi,&a_theta);
    double Vcs = -R*ForceSMBH(R,GMsmbh);
    double Vcb = -R*a_r;
    double Vcd = -R*ForceRMiyamotoNagai1(R,z,MWParamWang2012.Md,MWParamWang2012.ad,MWParamWang2012.bd);
    double Vch = -R*ForceRLogarithmic(R,z,MWParamWang2012.Vh,MWParamWang2012.Rh);
    return sqrt(Vcs + Vcb + Vcd + Vch); ///MWPOT_KMS;
}
