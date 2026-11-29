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

        
void InitializeMilkyWayPotentialIrrgang2013ModelI(void){
    // Table 1 of Irrgang et al. 2013
    double Mgal = 2.325e+7*MWPOT_MSUN;
    
    MWParamIrrgang2013.R0 = 8.40*MWPOT_KPC;
    MWParamIrrgang2013.SolarMotionID = SolarMotionSchonrich2009;

    // Miyamoto-Nagao disk
    MWParamIrrgang2013.Md = 2856*Mgal;
    MWParamIrrgang2013.ad = 4.22*MWPOT_KPC;
    MWParamIrrgang2013.bd = 0.292*MWPOT_KPC;

    // Plummer bulge
    MWParamIrrgang2013.Mb = 409*Mgal;
    MWParamIrrgang2013.Rb = 0.23*MWPOT_KPC;

    // Allen & Martos halo
    MWParamIrrgang2013.Mh = 1018*Mgal;
    MWParamIrrgang2013.Rh = 2.562*MWPOT_KPC;

    RefreshSpiralCircularVelocityTables(MWModelIrrgang2013ModelI);
    return ;
}

void InitializeMilkyWayPotentialIrrgang2013ModelII(void){
    // Table 2 of Irrgang et al. 2013
    double Mgal = 2.325e+7*MWPOT_MSUN;
    
    MWParamIrrgang2013.R0 = 8.35*MWPOT_KPC;
    MWParamIrrgang2013.SolarMotionID = SolarMotionSchonrich2009;

    // Miyamoto & Nagai disk
    MWParamIrrgang2013.Md = 2829*Mgal;
    MWParamIrrgang2013.ad = 4.85*MWPOT_KPC;
    MWParamIrrgang2013.bd = 0.305*MWPOT_KPC;

    // Plummer bulge
    MWParamIrrgang2013.Mb = 175*Mgal;
    MWParamIrrgang2013.Rb = 0.184*MWPOT_KPC;

    // Wilkinson & Evans halo
    MWParamIrrgang2013.Mh = 69725*Mgal;
    MWParamIrrgang2013.Rh = 200*MWPOT_KPC;
 
    RefreshSpiralCircularVelocityTables(MWModelIrrgang2013ModelII);
    return ;
}

void InitializeMilkyWayPotentialIrrgang2013ModelIII(void){
    // Table 3 of Irrgang et al. 2013
    double Mgal = 2.325e+7*MWPOT_MSUN;
    
    MWParamIrrgang2013.R0 = 8.33*MWPOT_KPC;
    MWParamIrrgang2013.SolarMotionID = SolarMotionSchonrich2009;

    // Miyamoto & Nagai disk
    MWParamIrrgang2013.Md = 3096*Mgal; 
    MWParamIrrgang2013.ad = 3.262*MWPOT_KPC;
    MWParamIrrgang2013.bd = 0.289*MWPOT_KPC;
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," MN disk: Md = %eMsun a = %fkpc b = %fkpc\n",
                MWParamIrrgang2013.Md/MWPOT_MSUN,
                MWParamIrrgang2013.ad/MWPOT_KPC,
                MWParamIrrgang2013.bd/MWPOT_KPC);
    }

    // Plummer bulge
    MWParamIrrgang2013.Mb = 439*Mgal;
    MWParamIrrgang2013.Rb = 0.236*MWPOT_KPC;
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Plummer bulge: Mb = %eMsun Rb = %fkpc\n",
                MWParamIrrgang2013.Mb/MWPOT_MSUN,
                MWParamIrrgang2013.Rb/MWPOT_KPC);
    }

    // NFW halo 
    MWParamIrrgang2013.Mh   = 142200*Mgal;
    MWParamIrrgang2013.Rh   = 45.02*MWPOT_KPC;
    //MWParamIrrgang2013.Cnfw = ;
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," NFW halo: Mh = %eMsun Rs = %fkpc\n",
                MWParamIrrgang2013.Mh/MWPOT_MSUN,
                MWParamIrrgang2013.Rh/MWPOT_KPC);
    }

    RefreshSpiralCircularVelocityTables(MWModelIrrgang2013ModelIII);
    return ;
}

double DensityIrrgang2013ModelI(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    double Rhoh = RhoAM1986(r,MWParamIrrgang2013.Mh,MWParamIrrgang2013.Rh);
    double Rhob = RhoPlummer(r,MWParamIrrgang2013.Mb,MWParamIrrgang2013.Rb);
    double Rhod = RhoMiyamotoNagai1(R,z,MWParamIrrgang2013.Md,MWParamIrrgang2013.ad,MWParamIrrgang2013.bd);
    return Rhoh + Rhob + Rhod;
}

double DensityIrrgang2013ModelII(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    double Rhoh = RhoWE1999(r,MWParamIrrgang2013.Mh,MWParamIrrgang2013.Rh);
    double Rhob = RhoPlummer(r,MWParamIrrgang2013.Mb,MWParamIrrgang2013.Rb);
    double Rhod = RhoMiyamotoNagai1(R,z,MWParamIrrgang2013.Md,MWParamIrrgang2013.ad,MWParamIrrgang2013.bd);
    return Rhoh + Rhob + Rhod;
}

double DensityIrrgang2013ModelIII(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    double Rhoh = RhoNFW_Rs(r,MWParamIrrgang2013.Mh,MWParamIrrgang2013.Rh);
    double Rhob = RhoPlummer(r,MWParamIrrgang2013.Mb,MWParamIrrgang2013.Rb);
    double Rhod = RhoMiyamotoNagai1(R,z,MWParamIrrgang2013.Md,MWParamIrrgang2013.ad,MWParamIrrgang2013.bd);
    return Rhoh + Rhob + Rhod;
}

double PotIrrgang2013ModelI(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    double Rhoh = PotAM1986(r,MWParamIrrgang2013.Mh,MWParamIrrgang2013.Rh);
    double Rhob = PotPlummer(r,MWParamIrrgang2013.Mb,MWParamIrrgang2013.Rb);
    double Rhod = PotMiyamotoNagai1(R,z,MWParamIrrgang2013.Md,MWParamIrrgang2013.ad,MWParamIrrgang2013.bd);
    return PotSMBH(r,GMsmbh) + Rhoh + Rhob + Rhod;
}

double PotIrrgang2013ModelII(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    double Rhoh = PotWE1999(r,MWParamIrrgang2013.Mh,MWParamIrrgang2013.Rh);
    double Rhob = PotPlummer(r,MWParamIrrgang2013.Mb,MWParamIrrgang2013.Rb);
    double Rhod = PotMiyamotoNagai1(R,z,MWParamIrrgang2013.Md,MWParamIrrgang2013.ad,MWParamIrrgang2013.bd);
    return PotSMBH(r,GMsmbh) + Rhoh + Rhob + Rhod;
}

double PotIrrgang2013ModelIII(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    double Rhoh = PotNFW_Rs(r,MWParamIrrgang2013.Mh,MWParamIrrgang2013.Rh);
    double Rhob = PotPlummer(r,MWParamIrrgang2013.Mb,MWParamIrrgang2013.Rb);
    double Rhod = PotMiyamotoNagai1(R,z,MWParamIrrgang2013.Md,MWParamIrrgang2013.ad,MWParamIrrgang2013.bd);
    return PotSMBH(r,GMsmbh) + Rhoh + Rhob + Rhod;
}

double ForceRIrrgang2013ModelI(double R, double z){
    double r    = sqrt(SQ(R)+SQ(z));
    double Frs  = ForceSMBH(r,GMsmbh)*R/r;
    double Frh  = ForceRAM1986(R,z,MWParamIrrgang2013.Mh,MWParamIrrgang2013.Rh);
    double Frb  = ForceRPlummer(R,z,MWParamIrrgang2013.Mb,MWParamIrrgang2013.Rb);
    double Frd  = ForceRMiyamotoNagai1(R,z,MWParamIrrgang2013.Md,MWParamIrrgang2013.ad,MWParamIrrgang2013.bd);
    return Frs + Frh + Frb + Frd;
}
double ForceZIrrgang2013ModelI(double R, double z){
    double r    = sqrt(SQ(R)+SQ(z));
    double Fzs  = ForceSMBH(r,GMsmbh)*z/r;
    double Fzh  = ForceZAM1986(R,z,MWParamIrrgang2013.Mh,MWParamIrrgang2013.Rh);
    double Fzb  = ForceZPlummer(R,z,MWParamIrrgang2013.Mb,MWParamIrrgang2013.Rb);
    double Fzd  = ForceZMiyamotoNagai1(R,z,MWParamIrrgang2013.Md,MWParamIrrgang2013.ad,MWParamIrrgang2013.bd);
    return Fzs + Fzh + Fzb + Fzd;
}

double ForceRIrrgang2013ModelII(double R, double z){
    double r    = sqrt(SQ(R)+SQ(z));
    double Frs  = ForceSMBH(r,GMsmbh)*R/r;
    double Frh  = ForceRWE1999(R,z,MWParamIrrgang2013.Mh,MWParamIrrgang2013.Rh);
    double Frb  = ForceRPlummer(R,z,MWParamIrrgang2013.Mb,MWParamIrrgang2013.Rb);
    double Frd  = ForceRMiyamotoNagai1(R,z,MWParamIrrgang2013.Md,MWParamIrrgang2013.ad,MWParamIrrgang2013.bd);
    return Frs + Frh + Frb + Frd;
}
double ForceZIrrgang2013ModelII(double R, double z){
    double r    = sqrt(SQ(R)+SQ(z));
    double Fzs  = ForceSMBH(r,GMsmbh)*z/r;
    double Fzh  = ForceZWE1999(R,z,MWParamIrrgang2013.Mh,MWParamIrrgang2013.Rh);
    double Fzb  = ForceZPlummer(R,z,MWParamIrrgang2013.Mb,MWParamIrrgang2013.Rb);
    double Fzd  = ForceZMiyamotoNagai1(R,z,MWParamIrrgang2013.Md,MWParamIrrgang2013.ad,MWParamIrrgang2013.bd);
    return Fzs + Fzh + Fzb + Fzd;
}

double ForceRIrrgang2013ModelIII(double R, double z){
    double r    = sqrt(SQ(R)+SQ(z));
    double Frs  = ForceSMBH(r,GMsmbh)*R/r;
    double Frh  = ForceRNFW_Rs(R,z,MWParamIrrgang2013.Mh,MWParamIrrgang2013.Rh);
    double Frb  = ForceRPlummer(R,z,MWParamIrrgang2013.Mb,MWParamIrrgang2013.Rb);
    double Frd  = ForceRMiyamotoNagai1(R,z,MWParamIrrgang2013.Md,MWParamIrrgang2013.ad,MWParamIrrgang2013.bd);
    return Frs + Frh + Frb + Frd;
}
double ForceZIrrgang2013ModelIII(double R, double z){
    double r    = sqrt(SQ(R)+SQ(z));
    double Fzs  = ForceSMBH(r,GMsmbh)*z/r;
    double Fzh  = ForceZNFW_Rs(R,z,MWParamIrrgang2013.Mh,MWParamIrrgang2013.Rh);
    double Fzb  = ForceZPlummer(R,z,MWParamIrrgang2013.Mb,MWParamIrrgang2013.Rb);
    double Fzd  = ForceZMiyamotoNagai1(R,z,MWParamIrrgang2013.Md,MWParamIrrgang2013.ad,MWParamIrrgang2013.bd);
    return Fzs + Fzh + Fzb + Fzd;
}

double CircularVelocityIrrgang2013ModelI(double R){
    double z = 0.e0;
    double Vcs = -R*ForceSMBH(R,GMsmbh);
    double Vch = -R*ForceRAM1986(R,z,MWParamIrrgang2013.Mh,MWParamIrrgang2013.Rh);
    double Vcb = -R*ForceRPlummer(R,z,MWParamIrrgang2013.Mb,MWParamIrrgang2013.Rb);
    double Vcd = -R*ForceRMiyamotoNagai1(R,z,MWParamIrrgang2013.Md,MWParamIrrgang2013.ad,MWParamIrrgang2013.bd);
    return sqrt(Vcs + Vch + Vcb + Vcd); ///MWPOT_KMS;
}

double CircularVelocityIrrgang2013ModelII(double R){
    double z = 0.e0;
    double Vcs = -R*ForceSMBH(R,GMsmbh);
    double Vch = -R*ForceRWE1999(R,z,MWParamIrrgang2013.Mh,MWParamIrrgang2013.Rh);
    double Vcb = -R*ForceRPlummer(R,z,MWParamIrrgang2013.Mb,MWParamIrrgang2013.Rb);
    double Vcd = -R*ForceRMiyamotoNagai1(R,z,MWParamIrrgang2013.Md,MWParamIrrgang2013.ad,MWParamIrrgang2013.bd);
    return sqrt(Vcs + Vch + Vcb + Vcd); ///MWPOT_KMS;
}

double CircularVelocityIrrgang2013ModelIII(double R){
    double z = 0.e0;
    double Vcs = -R*ForceSMBH(R,GMsmbh);
    double Vch = -R*ForceRNFW_Rs(R,z,MWParamIrrgang2013.Mh,MWParamIrrgang2013.Rh);
    double Vcb = -R*ForceRPlummer(R,z,MWParamIrrgang2013.Mb,MWParamIrrgang2013.Rb);
    double Vcd = -R*ForceRMiyamotoNagai1(R,z,MWParamIrrgang2013.Md,MWParamIrrgang2013.ad,MWParamIrrgang2013.bd);
    return sqrt(Vcs + Vch + Vcb + Vcd); ///MWPOT_KMS;
}
