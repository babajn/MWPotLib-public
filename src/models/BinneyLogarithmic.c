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



void InitializeMilkyWayPotentialBinneyLogarithmic(double V0, double Rc, double qz){
    
    MWParamBinneyLogarithmic.R0  = 8.2*MWPOT_KPC;
    MWParamBinneyLogarithmic.SolarMotionID = SolarMotionSchonrich2009;
    
    MWParamBinneyLogarithmic.V0 = V0;
    MWParamBinneyLogarithmic.Rc = Rc;
    MWParamBinneyLogarithmic.qz = qz;
    
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," V0 = %f km/s\n",V0/MWPOT_KMS);
        fprintf(stderr," Rc = %f kpc \n",Rc/MWPOT_KPC);
        fprintf(stderr," qz = %f     \n",qz);
    }

    RefreshSpiralCircularVelocityTables(MWModelBinneyLogarithmic);
    return ;
}
        
double DensityBinneyLogarithmic(double R, double z){
    return 0.e0;
}

double PotBinneyLogarithmic(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    return PotSMBH(r,GMsmbh) + PotBinneyLogarithmicDisk(R,z,MWParamBinneyLogarithmic.V0,MWParamBinneyLogarithmic.Rc,MWParamBinneyLogarithmic.qz);
}

double ForceRBinneyLogarithmic(double R, double z){
    return ForceRBinneyLogarithmicDisk(R,z,MWParamBinneyLogarithmic.V0,MWParamBinneyLogarithmic.Rc,MWParamBinneyLogarithmic.qz);
}
double ForceZBinneyLogarithmic(double R, double z){
    return ForceZBinneyLogarithmicDisk(R,z,MWParamBinneyLogarithmic.V0,MWParamBinneyLogarithmic.Rc,MWParamBinneyLogarithmic.qz);
}
    
double CircularVelocityBinneyLogarithmic(double R){
    double z = 0.e0;
    double Vcd = -R*ForceRBinneyLogarithmicDisk(R,z,MWParamBinneyLogarithmic.V0,MWParamBinneyLogarithmic.Rc,MWParamBinneyLogarithmic.qz);
    return sqrt(Vcd); ///MWPOT_KMS;
}
