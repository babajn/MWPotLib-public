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


    
// ref. Jilkova et al. 2012, A&A, 541, A64
void InitializeMilkyWayPotentialJilkova2012(void){
   
    MWParamJilkova2012.R0    =  8.4*MWPOT_KPC;
    MWParamJilkova2012.SolarMotionID = SolarMotionMihalasBinney1981;

    // 3 component Miyamoto-Nagai potential
    MWParamJilkova2012.Md[0] =  8.9e+10*MWPOT_MSUN;
    MWParamJilkova2012.Md[1] = -6.9e+10*MWPOT_MSUN;
    MWParamJilkova2012.Md[2] =  2.8e+10*MWPOT_MSUN;
    MWParamJilkova2012.ad[0] =  5.0*MWPOT_KPC;
    MWParamJilkova2012.ad[1] = 15.8*MWPOT_KPC;
    MWParamJilkova2012.ad[2] = 33.0*MWPOT_KPC;
    MWParamJilkova2012.bd[0] = 
    MWParamJilkova2012.bd[1] = 
    MWParamJilkova2012.bd[2] =  0.3*MWPOT_KPC;
   
    // Plummer bulge
    MWParamJilkova2012.Mb    = 3.0e+9*MWPOT_MSUN;
    MWParamJilkova2012.Rb    = 2.7*MWPOT_KPC;
    
    // Plummer central component   
    MWParamJilkova2012.Mc    = 1.6e+10*MWPOT_MSUN;
    MWParamJilkova2012.Rc    = 0.42*MWPOT_KPC;
    
    // logarithmic halo
    MWParamJilkova2012.Vh    = 225*MWPOT_KMS;
    MWParamJilkova2012.Rh    = 8.4*MWPOT_KPC;

    RefreshSpiralCircularVelocityTables(MWModelJilkova2012);
    return ;
}

double DensityJilkova2012(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    double Rhoh = RhoLogarithmic(r,MWParamJilkova2012.Vh,MWParamJilkova2012.Rh);
    double Rhob = RhoPlummer(r,MWParamJilkova2012.Mb,MWParamJilkova2012.Rb);
    double Rhoc = RhoPlummer(r,MWParamJilkova2012.Mc,MWParamJilkova2012.Rc);
    double Rhod = RhoMiyamotoNagaiFlynn1996(R,z,MWParamJilkova2012.Md,MWParamJilkova2012.ad,MWParamJilkova2012.bd);
    return Rhoh + Rhob + Rhoc + Rhod;
}

double PotJilkova2012(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    double Rhoh = PotLogarithmic(r,MWParamJilkova2012.Vh,MWParamJilkova2012.Rh);
    double Rhob = PotPlummer(r,MWParamJilkova2012.Mb,MWParamJilkova2012.Rb);
    double Rhoc = PotPlummer(r,MWParamJilkova2012.Mc,MWParamJilkova2012.Rc);
    double Rhod = PotMiyamotoNagaiFlynn1996(R,z,MWParamJilkova2012.Md,MWParamJilkova2012.ad,MWParamJilkova2012.bd);
    return PotSMBH(r,GMsmbh) + Rhoh + Rhob + Rhoc + Rhod;
}

double ForceRJilkova2012(double R, double z){
    double r    = sqrt(SQ(R)+SQ(z));
    double Frs  = ForceSMBH(r,GMsmbh)*R/r;
    double Frh  = ForceRLogarithmic(R,z,MWParamJilkova2012.Vh,MWParamJilkova2012.Rh);
    double Frb  = ForceRPlummer(R,z,MWParamJilkova2012.Mb,MWParamJilkova2012.Rb);
    double Frc  = ForceRPlummer(R,z,MWParamJilkova2012.Mc,MWParamJilkova2012.Rc);
    double Frd  = ForceRMiyamotoNagaiFlynn1996(R,z,MWParamJilkova2012.Md,MWParamJilkova2012.ad,MWParamJilkova2012.bd);
    return Frs + Frh + Frb + Frc + Frd;
}
double ForceZJilkova2012(double R, double z){
    double r    = sqrt(SQ(R)+SQ(z));
    double Fzs  = ForceSMBH(r,GMsmbh)*z/r;
    double Fzh  = ForceZLogarithmic(R,z,MWParamJilkova2012.Vh,MWParamJilkova2012.Rh);
    double Fzb  = ForceZPlummer(R,z,MWParamJilkova2012.Mb,MWParamJilkova2012.Rb);
    double Fzc  = ForceZPlummer(R,z,MWParamJilkova2012.Mc,MWParamJilkova2012.Rc);
    double Fzd  = ForceZMiyamotoNagaiFlynn1996(R,z,MWParamJilkova2012.Md,MWParamJilkova2012.ad,MWParamJilkova2012.bd);
    return Fzs + Fzh + Fzb + Fzc + Fzd;
}

double CircularVelocityJilkova2012(double R){
    double z = 0.e0;
    double Vcs = -R*ForceSMBH(R,GMsmbh);
    double Vch = -R*ForceRLogarithmic(R,z,MWParamJilkova2012.Vh,MWParamJilkova2012.Rh);
    double Vcb = -R*ForceRPlummer(R,z,MWParamJilkova2012.Mb,MWParamJilkova2012.Rb);
    double Vcc = -R*ForceRPlummer(R,z,MWParamJilkova2012.Mc,MWParamJilkova2012.Rc);
    double Vcd = -R*ForceRMiyamotoNagaiFlynn1996(R,z,MWParamJilkova2012.Md,MWParamJilkova2012.ad,MWParamJilkova2012.bd);
    return sqrt(Vcs + Vch + Vcb + Vcc + Vcd); ///MWPOT_KMS;
}
