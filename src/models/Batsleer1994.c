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


// ref. Batsleer & Dejonghe 1994, A&A, 287, 43
void InitializeMilkyWayPotentialBatsleer1994(void){
    
    MWParamBatsleer1994.R0  = 8.2*MWPOT_KPC;
    MWParamBatsleer1994.SolarMotionID = SolarMotionSchonrich2009;

#if 1
    // Chiba's text, p.43
    double c_over_a_D = 0.02;
    double c_over_a_H = 0.99;
    MWParamBatsleer1994.Mt    = 1.e+12*MWPOT_MSUN;
    MWParamBatsleer1994.fdisk = 0.09;
    MWParamBatsleer1994.cD    = 0.052*MWPOT_KPC;
    MWParamBatsleer1994.cH    = 17.5*MWPOT_KPC;
    MWParamBatsleer1994.aD    = MWParamBatsleer1994.cD/c_over_a_D;
    //MWParamBatsleer1994.aH    = MWParamBatsleer1994.cH/c_over_a_H;
    double q = SQ(MWParamBatsleer1994.cD)-SQ(MWParamBatsleer1994.cH);
    MWParamBatsleer1994.aH    = sqrt(SQ(MWParamBatsleer1994.aD)-q);
#else 
    double a_over_c_D = 0.02;
    double a_over_c_H = 0.99;
#endif
    fprintf(stderr,"Mt = %e\n",MWParamBatsleer1994.Mt/MWPOT_MSUN);

    RefreshSpiralCircularVelocityTables(MWModelBatsleer1994);
    return ;
}

double DensityBatsleer1994(double R, double z){
    //fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
    //exit(1);
    return 0.e0;
}

double PotBatsleer1994(double R, double z){
    return PotBatsleerDejonghe1994(R,z,MWParamBatsleer1994.aD,MWParamBatsleer1994.cD,
                                       MWParamBatsleer1994.aH,MWParamBatsleer1994.cH,
                                       MWParamBatsleer1994.fdisk,MWParamBatsleer1994.Mt);
}

void PotForceBatsleer1994(double R, double z, double *pot, double *fR, double *fZ){
    const StructBatsleer1994 *model = &MWParamBatsleer1994;
    PotForceBatsleerDejonghe1994(R,z,model->aD,model->cD,model->aH,model->cH,model->fdisk,model->Mt,pot,fR,fZ);
}

double ForceRBatsleer1994(double R, double z){
    return ForceRBatsleerDejonghe1994(R,z,MWParamBatsleer1994.aD,MWParamBatsleer1994.cD,
                                          MWParamBatsleer1994.aH,MWParamBatsleer1994.cH,
                                          MWParamBatsleer1994.fdisk,MWParamBatsleer1994.Mt);
}
double ForceZBatsleer1994(double R, double z){
    return ForceZBatsleerDejonghe1994(R,z,MWParamBatsleer1994.aD,MWParamBatsleer1994.cD,
                                          MWParamBatsleer1994.aH,MWParamBatsleer1994.cH,
                                          MWParamBatsleer1994.fdisk,MWParamBatsleer1994.Mt);
}

double CircularVelocityBatsleer1994(double R){
    double z = 0.e0;
    double Vc2 = -R*ForceRBatsleer1994(R,z);
    if(Vc2<0){
        fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr,"ERROR!: R = %f\n",R/MWPOT_KPC);
        fprintf(stderr,"ERROR!: Vc2 = %f\n",Vc2);
        exit(1);
    }
    return sqrt(Vc2);
}
