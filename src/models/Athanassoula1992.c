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

static double GravConst = MWPOT_G;



void InitializeMilkyWayPotentialAthanassoula1992(void){
    
    // ref: table 1 of Maciejewski & Sparke (2000)
    
    MWParamAthanassoula1992.R0  = 8.2*MWPOT_KPC;
    MWParamAthanassoula1992.SolarMotionID = SolarMotionSchonrich2009;
    
    // modified Hubble bulge
    double Mb   = 5.e+10*MWPOT_MSUN; // r < 10 kpc; table 1 of MS2000
    MWParamAthanassoula1992.Rb   = 0.535*MWPOT_KPC; // tentative
    MWParamAthanassoula1992.rhob = Mb/MrModifiedHubble(10.*MWPOT_KPC,1.e0,MWParamAthanassoula1992.Rb);
    
    // Kuzmin/Toomre disk
    double rmax = 20.0*MWPOT_KPC;
    double vmax = 164.*MWPOT_KMS;
    double Rd   = rmax/sqrt(2.0);
    double sig0 = pow(3.,1.5)*SQ(vmax)/(4.*PI*GravConst*Rd);
    MWParamAthanassoula1992.Md   = 2.*PI*sig0*SQ(Rd);
    MWParamAthanassoula1992.Rd   = Rd;
    MWParamAthanassoula1992.Zd   = 0.e0;
    
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Mb = %e Msun, Rb = %f kpc, rhob = %e Msun/kpc^3\n",
                Mb/MWPOT_MSUN,MWParamAthanassoula1992.Rb/MWPOT_KPC,MWParamAthanassoula1992.rhob/(MWPOT_MSUN/CUBE(MWPOT_KPC)));
        fprintf(stderr," Md = %e Msun, Rd = %f kpc, sig0 = %e Msun/kpc^2\n",
                MWParamAthanassoula1992.Md/MWPOT_MSUN,MWParamAthanassoula1992.Rd/MWPOT_KPC,sig0/(MWPOT_MSUN/SQ(MWPOT_KPC)));
        fprintf(stderr," Md = %e Msun, Rd = %f kpc, Zd = %f kpc sig0 = %e Msun/kpc^2\n",
                MWParamAthanassoula1992.Md/MWPOT_MSUN,MWParamAthanassoula1992.Rd/MWPOT_KPC,
                MWParamAthanassoula1992.Zd/MWPOT_KPC,sig0/(MWPOT_MSUN/SQ(MWPOT_KPC)));
    }

    RefreshSpiralCircularVelocityTables(MWModelAthanassoula1992);
    return ;
}
        

void InitializeMilkyWayPotentialMaciejewskiSparke2000ModelII(void){
    // ref: table 1 of Maciejewski & Sparke (2000)
    
    MWParamAthanassoula1992.R0  = 8.2*MWPOT_KPC;
    MWParamAthanassoula1992.SolarMotionID = SolarMotionSchonrich2009;
    
    // modified Hubble bulge
    double Mb   = 5.e+10*MWPOT_MSUN; // r < 10 kpc; table 1 of MS2000
    MWParamAthanassoula1992.Rb   = 0.30*MWPOT_KPC; // tentative
    MWParamAthanassoula1992.rhob = Mb/MrModifiedHubble(10.*MWPOT_KPC,1.e0,MWParamAthanassoula1992.Rb);
    
    // Kuzmin/Toomre disk
    double rmax = 20.0*MWPOT_KPC;
    double vmax = 164.*MWPOT_KMS;
    double Rd   = rmax/sqrt(2.0);
    double sig0 = pow(3.,1.5)*SQ(vmax)/(4.*PI*GravConst*Rd);
    MWParamAthanassoula1992.Md   = 2.*PI*sig0*SQ(Rd);
    MWParamAthanassoula1992.Rd   = Rd;
    MWParamAthanassoula1992.Zd   = 200.*MWPOT_PC;
    //MWParamAthanassoula1992.Zd   = 0.*MWPOT_PC;
    
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Mb = %e Msun, Rb = %f kpc, rhob = %e Msun/kpc^3\n",
                Mb/MWPOT_MSUN,MWParamAthanassoula1992.Rb/MWPOT_KPC,MWParamAthanassoula1992.rhob/(MWPOT_MSUN/CUBE(MWPOT_KPC)));
        fprintf(stderr," Md = %e Msun, Rd = %f kpc, Zd = %f kpc sig0 = %e Msun/kpc^2\n",
                MWParamAthanassoula1992.Md/MWPOT_MSUN,MWParamAthanassoula1992.Rd/MWPOT_KPC,
                MWParamAthanassoula1992.Zd/MWPOT_KPC,sig0/(MWPOT_MSUN/SQ(MWPOT_KPC)));
    }

    RefreshSpiralCircularVelocityTables(MWModelMaciejewski2000ModelII);
    return ;
}

double DensityAthanassoula1992(double R, double z){
    return 0.e0;
}

double PotAthanassoula1992(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    double Rhob = PotModifiedHubble(r,MWParamAthanassoula1992.rhob,MWParamAthanassoula1992.Rb);
    double Rhod = 0.e0;
    if(MWParamAthanassoula1992.Zd==0.0)
        Rhod = PotKuzminToomreDisk(R,z,MWParamAthanassoula1992.Md,MWParamAthanassoula1992.Rd);
    else
        Rhod = PotKuzminToomreDisk3D(R,z,MWParamAthanassoula1992.Md,MWParamAthanassoula1992.Rd,MWParamAthanassoula1992.Zd);
    return PotSMBH(r,GMsmbh) + Rhob + Rhod;
}

double ForceRAthanassoula1992(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    double Frs = ForceSMBH(r,GMsmbh)*R/r;
    double Frb = ForceRModifiedHubble(R,z,MWParamAthanassoula1992.rhob,MWParamAthanassoula1992.Rb);
    double Frd = 0.e0;
    if(MWParamAthanassoula1992.Zd==0.0)
        Frd = ForceRKuzminToomreDisk(R,z,MWParamAthanassoula1992.Md,MWParamAthanassoula1992.Rd);
    else
        Frd = ForceRKuzminToomreDisk3D(R,z,MWParamAthanassoula1992.Md,MWParamAthanassoula1992.Rd,MWParamAthanassoula1992.Zd);
    return Frs + Frb + Frd;
}
double ForceZAthanassoula1992(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    double Fzs = ForceSMBH(r,GMsmbh)*z/r;
    double Fzb = ForceZModifiedHubble(R,z,MWParamAthanassoula1992.rhob,MWParamAthanassoula1992.Rb);
    double Fzd = 0.e0; //ForceZKuzminToomreDisk(R,z,MWParamAthanassoula1992.Md,MWParamAthanassoula1992.Rd);
    if(MWParamAthanassoula1992.Zd==0.0)
        Fzd = ForceZKuzminToomreDisk(R,z,MWParamAthanassoula1992.Md,MWParamAthanassoula1992.Rd);
    else
        Fzd = ForceZKuzminToomreDisk3D(R,z,MWParamAthanassoula1992.Md,MWParamAthanassoula1992.Rd,MWParamAthanassoula1992.Zd);
    return Fzs + Fzb + Fzd;
}


double CircularVelocityAthanassoula1992(double R){
    double z = 0.e0;
    double Vcs = -R*ForceSMBH(R,GMsmbh);
    double Vcb = -R*ForceRModifiedHubble(R,z,MWParamAthanassoula1992.rhob,MWParamAthanassoula1992.Rb);
    double Vcd = -R*ForceRKuzminToomreDisk(R,z,MWParamAthanassoula1992.Md,MWParamAthanassoula1992.Rd);
    return sqrt(Vcs + Vcb + Vcd); ///MWPOT_KMS;
}
