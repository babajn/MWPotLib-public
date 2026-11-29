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


void InitializeMilkyWayPotentialFlynn1996(void){
    
    MWParamFlynn1996.R0    =  8.0*MWPOT_KPC;
    MWParamFlynn1996.SolarMotionID = SolarMotionMihalasBinney1981;

    // 3 component Miyamoto-Nagai potential
    MWParamFlynn1996.Md[0] =  6.6e+10*MWPOT_MSUN;
    MWParamFlynn1996.Md[1] = -2.9e+10*MWPOT_MSUN;
    MWParamFlynn1996.Md[2] =  3.3e+9 *MWPOT_MSUN;
    MWParamFlynn1996.ad[0] =  5.81*MWPOT_KPC;
    MWParamFlynn1996.ad[1] = 17.43*MWPOT_KPC;
    MWParamFlynn1996.ad[2] = 34.86*MWPOT_KPC;
    MWParamFlynn1996.bd[0] =  
    MWParamFlynn1996.bd[1] =  
    MWParamFlynn1996.bd[2] =  0.3*MWPOT_KPC;
   
    // Plummer bulge
    MWParamFlynn1996.Mb    = 3.0e+9*MWPOT_MSUN;
    MWParamFlynn1996.Rb    = 2.7*MWPOT_KPC;
    
    // Plummer central component   
    MWParamFlynn1996.Mc    = 1.6e+10*MWPOT_MSUN;
    MWParamFlynn1996.Rc    = 0.42*MWPOT_KPC;
    
    // logarithmic halo
    MWParamFlynn1996.Vh    = 220*MWPOT_KMS;
    MWParamFlynn1996.Rh    = 8.5*MWPOT_KPC;

    RefreshSpiralCircularVelocityTables(MWModelFlynn1996);
    return ;
}

double DensityFlynn1996(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    double Rhoh  = RhoLogarithmic(r,MWParamFlynn1996.Vh,MWParamFlynn1996.Rh);
    double Rhob  = RhoPlummer(r,MWParamFlynn1996.Mb,MWParamFlynn1996.Rb);
    double Rhoc  = RhoPlummer(r,MWParamFlynn1996.Mc,MWParamFlynn1996.Rc);
    double Rhod  = RhoMiyamotoNagaiFlynn1996(R,z,MWParamFlynn1996.Md,MWParamFlynn1996.ad,MWParamFlynn1996.bd);
    return Rhoh + Rhob + Rhoc + Rhod;
}

double PotFlynn1996(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    double Rhoh = PotLogarithmic(r,MWParamFlynn1996.Vh,MWParamFlynn1996.Rh);
    double Rhob = PotPlummer(r,MWParamFlynn1996.Mb,MWParamFlynn1996.Rb);
    double Rhoc = PotPlummer(r,MWParamFlynn1996.Mc,MWParamFlynn1996.Rc);
    double Rhod = PotMiyamotoNagaiFlynn1996(R,z,MWParamFlynn1996.Md,MWParamFlynn1996.ad,MWParamFlynn1996.bd);
    return PotSMBH(r,GMsmbh) + Rhoh + Rhob + Rhoc + Rhod;
}
//double ForceRTotalSpiralBar(double R, double z, int MWModelID, int SpiralID, int BarID){
//    int i = MWModelID;
//    double fR_0 = ForceRTotal(R,z,MWModelID);
//    double fR_s = 0.e0;
//    double fR_b = 0.e0;
//    double ForceRMonariBar(double t, double R, double phi, double z, StructDehnen2000 BarParam);
//    return fR_0 + fR_s + fR_b;
//}
//double ForceATotalSpiralBar(double R, double z, int MWModelID, int SpiralID, int BarID){
//    int i = MWModelID;
//    double fA_0 = ForceATotal(R,z,MWModelID);
//    double fA_s = 0.e0;
//    double fA_b = 0.e0;
//    double ForceAMonariBar(double t, double R, double phi, double z, StructDehnen2000 BarParam);
//    return fA_0 + fA_s + fA_b;
//}
//double ForceZTotalSpiralBar(double R, double z, int MWModelID, int SpiralID, int BarID){
//    int i = MWModelID;
//    double fZ_0 = ForceZTotal(R,z,MWModelID);
//    double fZ_s = 0.e0;
//    double fZ_b = 0.e0;
//    double ForceZMonariBar(double t, double R, double phi, double z, StructDehnen2000 BarParam);
//    return fZ_0 + fZ_s + fZ_b;
//}

double ForceRFlynn1996(double R, double z){
    double r    = sqrt(SQ(R)+SQ(z));
    double Frs  = ForceSMBH(r,GMsmbh)*R/r;
    double Frh  = ForceRLogarithmic(R,z,MWParamFlynn1996.Vh,MWParamFlynn1996.Rh);
    double Frb  = ForceRPlummer(R,z,MWParamFlynn1996.Mb,MWParamFlynn1996.Rb);
    double Frc  = ForceRPlummer(R,z,MWParamFlynn1996.Mc,MWParamFlynn1996.Rc);
    double Frd  = ForceRMiyamotoNagaiFlynn1996(R,z,MWParamFlynn1996.Md,MWParamFlynn1996.ad,MWParamFlynn1996.bd);
    return Frs + Frh + Frb + Frc + Frd;
}
double ForceZFlynn1996(double R, double z){
    double r    = sqrt(SQ(R)+SQ(z));
    double Fzs  = ForceSMBH(r,GMsmbh)*z/r;
    double Fzh  = ForceZLogarithmic(R,z,MWParamFlynn1996.Vh,MWParamFlynn1996.Rh);
    double Fzb  = ForceZPlummer(R,z,MWParamFlynn1996.Mb,MWParamFlynn1996.Rb);
    double Fzc  = ForceZPlummer(R,z,MWParamFlynn1996.Mc,MWParamFlynn1996.Rc);
    double Fzd  = ForceZMiyamotoNagaiFlynn1996(R,z,MWParamFlynn1996.Md,MWParamFlynn1996.ad,MWParamFlynn1996.bd);
    return Fzs + Fzh + Fzb + Fzc + Fzd;
}

double CircularVelocityFlynn1996(double R){
    double z = 0.e0;
    double Vcs = -R*ForceSMBH(R,GMsmbh);
    double Vch = -R*ForceRLogarithmic(R,z,MWParamFlynn1996.Vh,MWParamFlynn1996.Rh);
    double Vcb = -R*ForceRPlummer(R,z,MWParamFlynn1996.Mb,MWParamFlynn1996.Rb);
    double Vcc = -R*ForceRPlummer(R,z,MWParamFlynn1996.Mc,MWParamFlynn1996.Rc);
    double Vcd = -R*ForceRMiyamotoNagaiFlynn1996(R,z,MWParamFlynn1996.Md,MWParamFlynn1996.ad,MWParamFlynn1996.bd);
    //fprintf(stderr,"R = %f Vch = %f Vcb = %f Vcc = %f Vcd = %f\n",
    //        R/MWPOT_KPC,sqrt(Vch)/MWPOT_KMS,sqrt(Vcb)/MWPOT_KMS,sqrt(Vcc)/MWPOT_KMS,sqrt(Vcd)/MWPOT_KMS);
    return sqrt(Vcs + Vch + Vcb + Vcc + Vcd); ///MWPOT_KMS;
}
