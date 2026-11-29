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


void InitializeMilkyWayPotentialBarros2016(void){
    
    MWParamBarros2016.R0          =  8.0*MWPOT_KPC;
    MWParamBarros2016.SolarMotionID = SolarMotionSchonrich2009;

    // 3 component Miyamoto-Nagai potential
    // Table 3 of Barros et al. 2016
    MWParamBarros2016.MNid_th     =  3;
    MWParamBarros2016.Md_thin[0]  =  2.106e+10*MWPOT_MSUN;
    MWParamBarros2016.Md_thin[1]  =  2.162e+10*MWPOT_MSUN;
    MWParamBarros2016.Md_thin[2]  = -1.704e+10*MWPOT_MSUN;
    MWParamBarros2016.ad_thin[0]  =  3.859*MWPOT_KPC;
    MWParamBarros2016.ad_thin[1]  =  9.052*MWPOT_KPC;
    MWParamBarros2016.ad_thin[2]  =  3.107*MWPOT_KPC;
    MWParamBarros2016.bd_thin[0]  =  0.243*MWPOT_KPC;
    MWParamBarros2016.bd_thin[1]  =  0.243*MWPOT_KPC;
    MWParamBarros2016.bd_thin[2]  =  0.243*MWPOT_KPC;
    
    MWParamBarros2016.MNid_TH     =  1;
    MWParamBarros2016.Md_thick[0] =  0.056e+10*MWPOT_MSUN;
    MWParamBarros2016.Md_thick[1] =  3.766e+10*MWPOT_MSUN;
    MWParamBarros2016.Md_thick[2] = -3.250e+10*MWPOT_MSUN;
    MWParamBarros2016.ad_thick[0] =  0.993*MWPOT_KPC;
    MWParamBarros2016.ad_thick[1] =  6.555*MWPOT_KPC;
    MWParamBarros2016.ad_thick[2] =  7.651*MWPOT_KPC;
    MWParamBarros2016.bd_thick[0] =  0.776*MWPOT_KPC;
    MWParamBarros2016.bd_thick[1] =  0.776*MWPOT_KPC;
    MWParamBarros2016.bd_thick[2] =  0.776*MWPOT_KPC;
   
    // 3 component Miyamoto-Nagai potential
    // gas disk
    MWParamBarros2016.MNid_HI     =  2;
    MWParamBarros2016.Md_HI[0]    =  2.046e+10*MWPOT_MSUN;
    MWParamBarros2016.Md_HI[1]    =  2.169e+10*MWPOT_MSUN;
    MWParamBarros2016.Md_HI[2]    = -3.049e+10*MWPOT_MSUN;
    MWParamBarros2016.ad_HI[0]    =  9.021*MWPOT_KPC;
    MWParamBarros2016.ad_HI[1]    =  9.143*MWPOT_KPC;
    MWParamBarros2016.ad_HI[2]    =  7.758*MWPOT_KPC;
    MWParamBarros2016.bd_HI[0]    =  0.168*MWPOT_KPC;
    MWParamBarros2016.bd_HI[1]    =  0.168*MWPOT_KPC;
    MWParamBarros2016.bd_HI[2]    =  0.168*MWPOT_KPC;
    
    MWParamBarros2016.MNid_H2     =  3;
    MWParamBarros2016.Md_H2[0]    =  0.928e+10*MWPOT_MSUN;
    MWParamBarros2016.Md_H2[1]    =  0.163e+10*MWPOT_MSUN;
    MWParamBarros2016.Md_H2[2]    = -0.837e+10*MWPOT_MSUN;
    MWParamBarros2016.ad_H2[0]    =  6.062*MWPOT_KPC;
    MWParamBarros2016.ad_H2[1]    =  3.141*MWPOT_KPC;
    MWParamBarros2016.ad_H2[2]    =  4.485*MWPOT_KPC;
    MWParamBarros2016.bd_H2[0]    =  0.128*MWPOT_KPC;
    MWParamBarros2016.bd_H2[1]    =  0.128*MWPOT_KPC;
    MWParamBarros2016.bd_H2[2]    =  0.128*MWPOT_KPC;

    // Hernquist bulge
    MWParamBarros2016.Mb = 2.61e+10*MWPOT_MSUN;
    MWParamBarros2016.Rb = 0.44*MWPOT_KPC;
    
    // logarithmic halo
    MWParamBarros2016.Vh = 166*MWPOT_KMS;
    MWParamBarros2016.Rh = 5.4*MWPOT_KPC;
    MWParamBarros2016.qp = 1.e0;

    RefreshSpiralCircularVelocityTables(MWModelBarros2016);
    return ;
}

double DensityBarros2016(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    double Rhob  = RhoHernquist(r,MWParamBarros2016.Mb,MWParamBarros2016.Rb);
    double Rhoh  = RhoLogarithmic(r,MWParamBarros2016.Vh,MWParamBarros2016.Rh);
    double Rhoth = RhoMiyamotoNagaiBarros2016(R,z,MWParamBarros2016.Md_thin ,MWParamBarros2016.ad_thin ,MWParamBarros2016.bd_thin ,MWParamBarros2016.MNid_th);
    double RhoTH = RhoMiyamotoNagaiBarros2016(R,z,MWParamBarros2016.Md_thick,MWParamBarros2016.ad_thick,MWParamBarros2016.bd_thick,MWParamBarros2016.MNid_TH);
    double RhoHI = RhoMiyamotoNagaiBarros2016(R,z,MWParamBarros2016.Md_HI   ,MWParamBarros2016.ad_HI   ,MWParamBarros2016.bd_HI   ,MWParamBarros2016.MNid_HI);
    double RhoH2 = RhoMiyamotoNagaiBarros2016(R,z,MWParamBarros2016.Md_H2   ,MWParamBarros2016.ad_H2   ,MWParamBarros2016.bd_H2   ,MWParamBarros2016.MNid_H2);
    return Rhob + Rhoh + Rhoth + RhoTH + RhoHI + RhoH2; 
}

double PotBarros2016(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    double Rhob  = PotHernquist(r,MWParamBarros2016.Mb,MWParamBarros2016.Rb);
    double Rhoh  = PotLogarithmic(r,MWParamBarros2016.Vh,MWParamBarros2016.Rh);
    double Rhoth = PotMiyamotoNagaiBarros2016(R,z,MWParamBarros2016.Md_thin ,MWParamBarros2016.ad_thin ,MWParamBarros2016.bd_thin ,MWParamBarros2016.MNid_th);
    double RhoTH = PotMiyamotoNagaiBarros2016(R,z,MWParamBarros2016.Md_thick,MWParamBarros2016.ad_thick,MWParamBarros2016.bd_thick,MWParamBarros2016.MNid_TH);
    double RhoHI = PotMiyamotoNagaiBarros2016(R,z,MWParamBarros2016.Md_HI   ,MWParamBarros2016.ad_HI   ,MWParamBarros2016.bd_HI   ,MWParamBarros2016.MNid_HI);
    double RhoH2 = PotMiyamotoNagaiBarros2016(R,z,MWParamBarros2016.Md_H2   ,MWParamBarros2016.ad_H2   ,MWParamBarros2016.bd_H2   ,MWParamBarros2016.MNid_H2);
    return PotSMBH(r,GMsmbh) + Rhob + Rhoh + Rhoth + RhoTH + RhoHI + RhoH2; 
}
double ForceZBarros2016(double R, double z){
    double r    = sqrt(SQ(R)+SQ(z));
    double Fzs  = ForceSMBH(r,GMsmbh)*z/r;
    double Fzb  = ForceZHernquist(R,z,MWParamBarros2016.Mb,MWParamBarros2016.Rb);
    double Fzh  = ForceZLogarithmic(R,z,MWParamBarros2016.Vh,MWParamBarros2016.Rh);
    double Fzth = ForceZMiyamotoNagaiBarros2016(R,z,MWParamBarros2016.Md_thin ,MWParamBarros2016.ad_thin ,MWParamBarros2016.bd_thin ,MWParamBarros2016.MNid_th);
    double FzTH = ForceZMiyamotoNagaiBarros2016(R,z,MWParamBarros2016.Md_thick,MWParamBarros2016.ad_thick,MWParamBarros2016.bd_thick,MWParamBarros2016.MNid_TH);
    double FzHI = ForceZMiyamotoNagaiBarros2016(R,z,MWParamBarros2016.Md_HI   ,MWParamBarros2016.ad_HI   ,MWParamBarros2016.bd_HI   ,MWParamBarros2016.MNid_HI);
    double FzH2 = ForceZMiyamotoNagaiBarros2016(R,z,MWParamBarros2016.Md_H2   ,MWParamBarros2016.ad_H2   ,MWParamBarros2016.bd_H2   ,MWParamBarros2016.MNid_H2);
    return Fzs + Fzb + Fzh + Fzth + FzTH + FzHI + FzH2; 
}

double CircularVelocityBarros2016(double R){
    double z = 0.e0;
    double Vcs  = -R*ForceSMBH(R,GMsmbh);
    double Vch  = -R*ForceRLogarithmic(R,z,MWParamBarros2016.Vh,MWParamBarros2016.Rh);
    double Vcb  = -R*ForceRHernquist(R,z,MWParamBarros2016.Mb,MWParamBarros2016.Rb);
    double Vcth = -R*ForceRMiyamotoNagaiBarros2016(R,z,MWParamBarros2016.Md_thin ,MWParamBarros2016.ad_thin ,MWParamBarros2016.bd_thin ,MWParamBarros2016.MNid_th);
    double VcTH = -R*ForceRMiyamotoNagaiBarros2016(R,z,MWParamBarros2016.Md_thick,MWParamBarros2016.ad_thick,MWParamBarros2016.bd_thick,MWParamBarros2016.MNid_TH);
    double VcHI = -R*ForceRMiyamotoNagaiBarros2016(R,z,MWParamBarros2016.Md_HI   ,MWParamBarros2016.ad_HI   ,MWParamBarros2016.bd_HI   ,MWParamBarros2016.MNid_HI);
    double VcH2 = -R*ForceRMiyamotoNagaiBarros2016(R,z,MWParamBarros2016.Md_H2   ,MWParamBarros2016.ad_H2   ,MWParamBarros2016.bd_H2   ,MWParamBarros2016.MNid_H2);
    return sqrt(Vcs + Vch + Vcb + Vcth + VcTH + VcHI + VcH2); 
}
