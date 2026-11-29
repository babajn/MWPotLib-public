// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

#include "config.h"
#include "SolarMotionParameters.h"

const double AngularVelocitySun = 30.24; // km/s/kpc (Reid & Nrunthaler 2004)

void GetSolarMotionModelName(int SolarMotionID, char *fname){
    if(SolarMotionID==SolarMotionDehnenBinney1998)
        sprintf(fname,"Dehnen & Binney 1998");
    if(SolarMotionID==SolarMotionSchonrich2009)
        sprintf(fname,"Schonrich+2009");
    if(SolarMotionID==SolarMotionMihalasBinney1981)
        sprintf(fname,"Mihalas & Binney 1981");
    //if(ModelID==SolarMotionMcMillan2011)
    //    sprintf(fname,"McMillan 2011");
    //if(ModelID==SolarMotionBoby2012)
    //    sprintf(fname,"Bovy+2012");
    return ; 
}

void SetSolarPeculiarMotion(double *U, double *V, double *W, int SolarMotionID){
    if(SolarMotionID==SolarMotionDehnenBinney1998){
        *U = 10.0*MWPOT_KMS;
        *V =  5.25*MWPOT_KMS;
        *W =  7.17*MWPOT_KMS;
    } else if(SolarMotionID==SolarMotionSchonrich2009){
        *U = 11.10*MWPOT_KMS;
        *V = 12.24*MWPOT_KMS;
        *W =  7.25*MWPOT_KMS;
    } else if(SolarMotionID==SolarMotionMihalasBinney1981){
        *U =  9.00*MWPOT_KMS;
        *V = 12.00*MWPOT_KMS;
        *W =  7.00*MWPOT_KMS;
    } else {
        fprintf(stderr,"Error: Solar Motion ID\n");
        exit(1);
    }
}

double GetSolarAngularVelocity(void){
    return AngularVelocitySun;
}

double RotaionVelocityLSR(double R0, int SolarMotionID){
    double Us, Vs, Ws;
    SetSolarPeculiarMotion(&Us,&Vs,&Ws,SolarMotionID);
    double W_LSR = AngularVelocitySun*(MWPOT_KMS/MWPOT_KPC) - Vs/R0;
    return R0*W_LSR;
}

void SetSolarMotion(double x[], double v[], double R0, double z0, int SolarMotionID){

    double Us, Vs, Ws;
    SetSolarPeculiarMotion(&Us,&Vs,&Ws,SolarMotionID);
    
    // eq.(23) of Barros et al. (2016)
    double vLSR = RotaionVelocityLSR(R0,SolarMotionID);
    x[0] =  0.0;
    x[1] = -R0;
    x[2] =  z0; 
    v[0] = -vLSR - Vs;
    v[1] =  Us;
    v[2] =  Ws;
    
    fprintf(stderr," Pecular Motion: (u0,v0,w0) = (%f,%f,%f)\n",
            Us/MWPOT_KMS,Vs/MWPOT_KMS,Ws/MWPOT_KMS);
    fprintf(stderr," LSR Values    : R0 = %f V0 = %f Omega_0 = %f\n",
            R0/MWPOT_KPC,vLSR/MWPOT_KMS,
            (vLSR/MWPOT_KMS)/(R0/MWPOT_KPC));
    fprintf(stderr,"  => (Us,Vs,Ws) = (%f,%f,%f) Omega_s = %f\n",
             v[1]/MWPOT_KMS,-v[0]/MWPOT_KMS,v[2]/MWPOT_KMS,
            -v[0]/MWPOT_KMS/(R0/MWPOT_KPC));
    //exit(1);
    return ; 
}

