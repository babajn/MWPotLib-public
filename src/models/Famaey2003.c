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


// ref. Famaey & Dejonghe 2003, MNRAS, 340, 752
void InitializeMilkyWayPotentialFamaey2003(void){
    
    MWParamFamaey2003.R0  = 8.2*MWPOT_KPC;
    MWParamFamaey2003.SolarMotionID = SolarMotionSchonrich2009;

    double E_F = 9.86;
    double r_s = 0.93;
    double e_thin  = 25.;
    double e_thick = 2.;
    double e_halo  = 1.02;
    MWParamFamaey2003.Mt     = 1.e+12*MWPOT_MSUN;
    MWParamFamaey2003.thin.k = 0.07;
    MWParamFamaey2003.thin.c = 0.05*MWPOT_KPC;
    //MWParamFamaey2003.thin.a = e_thin*MWParamFamaey2003.thin.c;
    MWParamFamaey2003.thin.a = 2.3*MWPOT_KPC;
    
    MWParamFamaey2003.thick.k = 0.01;
    MWParamFamaey2003.thick.c = 3.*MWParamFamaey2003.thin.c;
    double q1 = -SQ(MWParamFamaey2003.thin.c)+SQ(MWParamFamaey2003.thick.c);
    MWParamFamaey2003.thick.a = sqrt(q1 + SQ(MWParamFamaey2003.thin.a));
    
    MWParamFamaey2003.halo.k = 1.-MWParamFamaey2003.thin.k-MWParamFamaey2003.thick.k;
    MWParamFamaey2003.halo.c = 15.0*MWPOT_KPC;
    double q2 = -SQ(MWParamFamaey2003.thin.c)+SQ(MWParamFamaey2003.halo.c);
    MWParamFamaey2003.halo.a = sqrt(q2 + SQ(MWParamFamaey2003.thin.a));
    //MWParamFamaey2003.halo.a = e_halo*MWParamFamaey2003.halo.c;
    
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Mt = %e q1 = %f q2 = %f\n",
                MWParamFamaey2003.Mt/MWPOT_MSUN,q1/SQ(MWPOT_KPC),q2/SQ(MWPOT_KPC));
        fprintf(stderr," Thin : k = %f a = %f c = %f\n",
                MWParamFamaey2003.thin.k ,MWParamFamaey2003.thin.a /MWPOT_KPC,MWParamFamaey2003.thin.c /MWPOT_KPC);
        fprintf(stderr," Thick: k = %f a = %f c = %f\n",
                MWParamFamaey2003.thick.k,MWParamFamaey2003.thick.a/MWPOT_KPC,MWParamFamaey2003.thick.c/MWPOT_KPC);
        fprintf(stderr," Halo : k = %f a = %f c = %f\n",
                MWParamFamaey2003.halo.k ,MWParamFamaey2003.halo.a /MWPOT_KPC,MWParamFamaey2003.halo.c /MWPOT_KPC);
    }

    RefreshSpiralCircularVelocityTables(MWModelFamaey2003);
    return ;
}
        
double DensityFamaey2003(double R, double z){
    //fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
    //exit(1);
    return 0.e0;
}

double PotFamaey2003(double R, double z){
    return PotFamaeyDejonghe2003(R,z,MWParamFamaey2003.Mt,MWParamFamaey2003.thin,MWParamFamaey2003.thick,MWParamFamaey2003.halo);
}

double ForceRFamaey2003(double R, double z){
    return ForceRFamaeyDejonghe2003(R,z,MWParamFamaey2003.Mt,MWParamFamaey2003.thin,MWParamFamaey2003.thick,MWParamFamaey2003.halo);
}
double ForceZFamaey2003(double R, double z){
    return ForceZFamaeyDejonghe2003(R,z,MWParamFamaey2003.Mt,MWParamFamaey2003.thin,MWParamFamaey2003.thick,MWParamFamaey2003.halo);
}

double CircularVelocityFamaey2003(double R){
    double z = 0.e0;
    double Vc2 = -R*ForceRFamaey2003(R,z);
    return sqrt(Vc2);
}
