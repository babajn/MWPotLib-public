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


void InitializeMilkyWayPotentialPouliasis2017ModelI(void){
    
    MWParamPouliasis2017.R0    = 8.5*MWPOT_KPC;
    MWParamPouliasis2017.SolarMotionID = SolarMotionSchonrich2009;

    // thin disk: Miyamoto-Nagai potential
    MWParamPouliasis2017.Md_th = 1.7e+3*2.32e+7*MWPOT_MSUN;
    MWParamPouliasis2017.ad_th = 5.3*MWPOT_KPC;
    MWParamPouliasis2017.bd_th = 0.25*MWPOT_KPC;
    
    // thick disk: Miyamoto-Nagai potential
    MWParamPouliasis2017.Md_TH = 1.7e+3*2.32e+7*MWPOT_MSUN;
    MWParamPouliasis2017.ad_TH = 2.6*MWPOT_KPC;
    MWParamPouliasis2017.bd_TH = 0.8*MWPOT_KPC;
   
    // Plummer bulge
    MWParamPouliasis2017.Mb    = 4.6e+2*2.32e+7*MWPOT_MSUN;
    MWParamPouliasis2017.Rb    = 0.3*MWPOT_KPC;
    
    // halo
    MWParamPouliasis2017.Mh    = 6.0e+3*2.32e+7*MWPOT_MSUN;
    MWParamPouliasis2017.Rh    = 14.0*MWPOT_KPC;

    RefreshSpiralCircularVelocityTables(MWModelPouliasis2017ModelI);
    return ;
}

void InitializeMilkyWayPotentialPouliasis2017ModelII(void){

    MWParamPouliasis2017.R0    = 8.5*MWPOT_KPC;
    MWParamPouliasis2017.SolarMotionID = SolarMotionSchonrich2009;

    // thin disk: Miyamoto-Nagai potential
    MWParamPouliasis2017.Md_th = 1.6e+3*2.32e+7*MWPOT_MSUN;
    MWParamPouliasis2017.ad_th = 4.8*MWPOT_KPC;
    MWParamPouliasis2017.bd_th = 0.25*MWPOT_KPC;
    
    // thick disk: Miyamoto-Nagai potential
    MWParamPouliasis2017.Md_TH = 1.7e+3*2.32e+7*MWPOT_MSUN;
    MWParamPouliasis2017.ad_TH = 2.0*MWPOT_KPC;
    MWParamPouliasis2017.bd_TH = 0.8*MWPOT_KPC;
   
    // Plummer bulge
    MWParamPouliasis2017.Mb    = 0.0;
    MWParamPouliasis2017.Rb    = 0.3*MWPOT_KPC;
    
    // halo
    MWParamPouliasis2017.Mh    = 9.0e+3*2.32e+7*MWPOT_MSUN;
    MWParamPouliasis2017.Rh    = 14.0*MWPOT_KPC;

    RefreshSpiralCircularVelocityTables(MWModelPouliasis2017ModelII);
    return ;
}

double DensityPouliasis2017(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    double Rhoh  = RhoAM1986(r,MWParamPouliasis2017.Mh,MWParamPouliasis2017.Rh);
    double Rhob  = RhoPlummer(r,MWParamPouliasis2017.Mb,MWParamPouliasis2017.Rb);
    double Rhoth = RhoMiyamotoNagai1(R,z,MWParamPouliasis2017.Md_th,MWParamPouliasis2017.ad_th,MWParamPouliasis2017.bd_th);
    double RhoTH = RhoMiyamotoNagai1(R,z,MWParamPouliasis2017.Md_TH,MWParamPouliasis2017.ad_TH,MWParamPouliasis2017.bd_TH);
    return Rhoh + Rhob + Rhoth + RhoTH;
}

double PotPouliasis2017(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    double Rhoh  = PotAM1986(r,MWParamPouliasis2017.Mh,MWParamPouliasis2017.Rh);
    double Rhob  = PotPlummer(r,MWParamPouliasis2017.Mb,MWParamPouliasis2017.Rb);
    double Rhoth = PotMiyamotoNagai1(R,z,MWParamPouliasis2017.Md_th,MWParamPouliasis2017.ad_th,MWParamPouliasis2017.bd_th);
    double RhoTH = PotMiyamotoNagai1(R,z,MWParamPouliasis2017.Md_TH,MWParamPouliasis2017.ad_TH,MWParamPouliasis2017.bd_TH);
    return PotSMBH(r,GMsmbh) + Rhoh + Rhob + Rhoth + RhoTH;
}

double ForceRPouliasis2017(double R, double z){
    double r    = sqrt(SQ(R)+SQ(z));
    double Frs  = ForceSMBH(r,GMsmbh)*R/r;
    double Frh  = ForceRAM1986(R,z,MWParamPouliasis2017.Mh,MWParamPouliasis2017.Rh);
    double Frb  = ForceRPlummer(R,z,MWParamPouliasis2017.Mb,MWParamPouliasis2017.Rb);
    double Frth = ForceRMiyamotoNagai1(R,z,MWParamPouliasis2017.Md_th,MWParamPouliasis2017.ad_th,MWParamPouliasis2017.bd_th);
    double FrTH = ForceRMiyamotoNagai1(R,z,MWParamPouliasis2017.Md_TH,MWParamPouliasis2017.ad_TH,MWParamPouliasis2017.bd_TH);
    return Frs + Frh + Frb + Frth + FrTH;
};
double ForceZPouliasis2017(double R, double z){
    double r    = sqrt(SQ(R)+SQ(z));
    double Fzs  = ForceSMBH(r,GMsmbh)*z/r;
    double Fzh  = ForceZAM1986(R,z,MWParamPouliasis2017.Mh,MWParamPouliasis2017.Rh);
    double Fzb  = ForceZPlummer(R,z,MWParamPouliasis2017.Mb,MWParamPouliasis2017.Rb);
    double Fzth = ForceZMiyamotoNagai1(R,z,MWParamPouliasis2017.Md_th,MWParamPouliasis2017.ad_th,MWParamPouliasis2017.bd_th);
    double FzTH = ForceZMiyamotoNagai1(R,z,MWParamPouliasis2017.Md_TH,MWParamPouliasis2017.ad_TH,MWParamPouliasis2017.bd_TH);
    return Fzs + Fzh + Fzb + Fzth + FzTH;
};

double ForceRBarros2016(double R, double z){
    double r    = sqrt(SQ(R)+SQ(z));
    double Frs  = ForceSMBH(r,GMsmbh)*R/r;
    double Frb  = ForceRHernquist(R,z,MWParamBarros2016.Mb,MWParamBarros2016.Rb);
    double Frh  = ForceRLogarithmic(R,z,MWParamBarros2016.Vh,MWParamBarros2016.Rh);
    double Frth = ForceRMiyamotoNagaiBarros2016(R,z,MWParamBarros2016.Md_thin ,MWParamBarros2016.ad_thin ,MWParamBarros2016.bd_thin ,MWParamBarros2016.MNid_th);
    double FrTH = ForceRMiyamotoNagaiBarros2016(R,z,MWParamBarros2016.Md_thick,MWParamBarros2016.ad_thick,MWParamBarros2016.bd_thick,MWParamBarros2016.MNid_TH);
    double FrHI = ForceRMiyamotoNagaiBarros2016(R,z,MWParamBarros2016.Md_HI   ,MWParamBarros2016.ad_HI   ,MWParamBarros2016.bd_HI   ,MWParamBarros2016.MNid_HI);
    double FrH2 = ForceRMiyamotoNagaiBarros2016(R,z,MWParamBarros2016.Md_H2   ,MWParamBarros2016.ad_H2   ,MWParamBarros2016.bd_H2   ,MWParamBarros2016.MNid_H2);
    return Frs + Frb + Frh + Frth + FrTH + FrHI + FrH2; 
}

double CircularVelocityPouliasis2017(double R){
    double z = 0.e0;
    double Vcs  = -R*ForceSMBH(R,GMsmbh);
    double Vch  = -R*ForceRAM1986(R,z,MWParamPouliasis2017.Mh,MWParamPouliasis2017.Rh);
    double Vcb  = -R*ForceRPlummer(R,z,MWParamPouliasis2017.Mb,MWParamPouliasis2017.Rb);
    double Vcth = -R*ForceRMiyamotoNagai1(R,z,MWParamPouliasis2017.Md_th,MWParamPouliasis2017.ad_th,MWParamPouliasis2017.bd_th);
    double VcTH = -R*ForceRMiyamotoNagai1(R,z,MWParamPouliasis2017.Md_TH,MWParamPouliasis2017.ad_TH,MWParamPouliasis2017.bd_TH);
    double Vcd  = Vcth + VcTH;
    return sqrt(Vcs + Vch + Vcb + Vcd); 
}
