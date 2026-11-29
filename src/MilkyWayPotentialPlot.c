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

// Plotting utilities; built only with PLOT_WITH_PGPLOT (needs PGPLOT and the Obs*.h headers).
//#define PLOT_WITH_PGPLOT
#ifdef PLOT_WITH_PGPLOT
#include "palett.h"
#include "Orbits.h"
#include "ObsBasedMilkyWayMassModel.h"
#include "ObsBovyRix2013.h"
#include "ObsSofue2012.h"
#include "ObsReid2014.h"
static void PlotLSR(int MWModelID);
static void PlotRotationCurveFlynn1996Body(double R, double z);
static void PlotRotationCurveIrrgang2013ModelIBody(double R, double z);
static void PlotRotationCurveIrrgang2013ModelIIBody(double R, double z);
static void PlotRotationCurveIrrgang2013ModelIIIBody(double R, double z);
static void PlotRotationCurvePouliasis2017Body(double R, double z);
static void PlotRotationCurveBarros2016Body(double R, double z);
static void PlotRotationCurveWang2012Body(double R, double z);
#endif

static double GravConst = MWPOT_G;

#ifdef PLOT_WITH_PGPLOT
//////////
void PlotRotationCurve(int ModelID){

    if(ModelID==MWModelFlynn1996)
        PlotRotationCurveFlynn1996("out/RotationCurveFlynn1996.dat");
    if(ModelID==MWModelIrrgang2013ModelI)
        PlotRotationCurveIrrgang2013ModelI("out/RotationCurveIrrgang2013ModelI.dat");
    if(ModelID==MWModelIrrgang2013ModelII)
        PlotRotationCurveIrrgang2013ModelII("out/RotationCurveIrrgang2013ModelII.dat");
    if(ModelID==MWModelIrrgang2013ModelIII)
        PlotRotationCurveIrrgang2013ModelIII("out/RotationCurveIrrgang2013ModelIII.dat");
    if(ModelID==MWModelPouliasis2017ModelI)
        PlotRotationCurvePouliasis2017("out/RotationCurvePouliasis2017ModelI.dat");
    if(ModelID==MWModelPouliasis2017ModelII)
        PlotRotationCurvePouliasis2017("out/RotationCurvePouliasis2017ModelII.dat");
    if(ModelID==MWModelBarros2016)
        PlotRotationCurveBarros2016("out/RotationCurveBarros2016.dat");
    if(ModelID==MWModelWang2012)
        PlotRotationCurveWang2012("out/RotationCurveWang2012.dat");
    if(ModelID==MWModelBovy2015)
        PlotRotationCurveBovy2015("out/RotationCurveBovy2015.dat");

    return ;
}

void PlotRotationCurveFlynn1996(char *fname){
    ///// Flynn et al., MNRAS, 281, 1027, (1996)
    float RadiusMin = 0.05;
    float RadiusMax = 50.0;
    float dRadius = 0.05;
    int nR = 1+(RadiusMax-RadiusMin)/dRadius;
    //FILE *outFlynn1996 = fopen("out/RotationCurveFlynn1996.dat","w");
    FILE *outFlynn1996 = fopen(fname,"w");
    for(int ir=0; ir<nR; ir++){
        float R    = RadiusMin + ir*dRadius;
        float z    = 0.e0;
        R *= MWPOT_KPC;
        z *= MWPOT_KPC;
        double Vch  = -R*ForceRLogarithmic(R,z,MWParamFlynn1996.Vh,MWParamFlynn1996.Rh);
        double Vcb  = -R*ForceRPlummer(R,z,MWParamFlynn1996.Mb,MWParamFlynn1996.Rb);
        double Vcc  = -R*ForceRPlummer(R,z,MWParamFlynn1996.Mc,MWParamFlynn1996.Rc);
        double Vcd  = -R*ForceRMiyamotoNagaiFlynn1996(R,z,MWParamFlynn1996.Md,MWParamFlynn1996.ad,MWParamFlynn1996.bd);
        double Vc   = Vch + Vcb + Vcc + Vcd; 
        R /= MWPOT_KPC;
        z /= MWPOT_KPC;
        
        Vch = sqrt(Vch)/MWPOT_KMS;
        Vcb = sqrt(Vcb)/MWPOT_KMS;
        Vcc = sqrt(Vcc)/MWPOT_KMS;
        Vcd = sqrt(Vcd)/MWPOT_KMS;
        Vc  = sqrt(Vc )/MWPOT_KMS;
    
        fprintf(outFlynn1996,"%f %e %e %e %e %e\n",R,Vc,Vch,Vcb,Vcc,Vcd);
    }
    fclose(outFlynn1996);
}

void PlotRotationCurveIrrgang2013ModelI(char *fname){

}

void PlotRotationCurveIrrgang2013ModelII(char *fname){

}

void PlotRotationCurveIrrgang2013ModelIII(char *fname){

}

void PlotRotationCurvePouliasis2017(char *fname){
    ///// Pouliasis et al. A&A, 598, A66, (2017)
    float RadiusMin = 0.05;
    float RadiusMax = 50.0;
    float dRadius = 0.05;
    int nR = 1+(RadiusMax-RadiusMin)/dRadius;
    //FILE *outPouliasis2017 = fopen("out/RotationCurvePouliasis2017.dat","w");
    FILE *outPouliasis2017 = fopen(fname,"w");
    for(int ir=0; ir<nR; ir++){
        float R    = RadiusMin + ir*dRadius;
        float z    = 0.e0;
        R *= MWPOT_KPC;
        z *= MWPOT_KPC;
        float Vch  = -R*ForceRAM1986(R,z,MWParamPouliasis2017.Mh,MWParamPouliasis2017.Rh);
        float Vcb  = -R*ForceRPlummer(R,z,MWParamPouliasis2017.Mb,MWParamPouliasis2017.Rb);
        float Vcth = -R*ForceRMiyamotoNagai1(R,z,MWParamPouliasis2017.Md_th,MWParamPouliasis2017.ad_th,MWParamPouliasis2017.bd_th);
        float VcTH = -R*ForceRMiyamotoNagai1(R,z,MWParamPouliasis2017.Md_TH,MWParamPouliasis2017.ad_TH,MWParamPouliasis2017.bd_TH);
        float Vcd  = Vcth + VcTH;
        float Vc   = Vch + Vcb + Vcd; 
        R /= MWPOT_KPC;
        z /= MWPOT_KPC;
        
        Vch  = sqrt(Vch )/MWPOT_KMS;
        Vcb  = sqrt(Vcb )/MWPOT_KMS;
        Vcth = sqrt(Vcth)/MWPOT_KMS;
        VcTH = sqrt(VcTH)/MWPOT_KMS;
        Vcd  = sqrt(Vcd )/MWPOT_KMS;
        Vc   = sqrt(Vc  )/MWPOT_KMS;

        fprintf(outPouliasis2017,"%f %e %e %e %e %e %e\n",R,Vc,Vch,Vcb,Vcd,Vcth,VcTH);
    }
    fclose(outPouliasis2017);
} 

void PlotRotationCurveBarros2016(char *fname){
    ///// Barros et al., A&A, 593, A108, (2016)
    float RadiusMin = 0.05;
    float RadiusMax = 50.0;
    float dRadius = 0.05;
    int nR = 1+(RadiusMax-RadiusMin)/dRadius;
    //FILE *outBarros2016 = fopen("out/RotationCurveBarros2016.dat","w");
    FILE *outBarros2016 = fopen(fname,"w");
    for(int ir=0; ir<nR; ir++){
        float R    = RadiusMin + ir*dRadius;
        float z    = 0.e0;
        R *= MWPOT_KPC;
        z *= MWPOT_KPC;
        float Vcb  = -R*ForceRHernquist(R,z,MWParamBarros2016.Mb,MWParamBarros2016.Rb);
        float Vch  = -R*ForceRLogarithmic(R,z,MWParamBarros2016.Vh,MWParamBarros2016.Rh);
        float Vcth = -R*ForceRMiyamotoNagaiBarros2016(R,z,MWParamBarros2016.Md_thin ,MWParamBarros2016.ad_thin ,MWParamBarros2016.bd_thin );
        float VcTH = -R*ForceRMiyamotoNagaiBarros2016(R,z,MWParamBarros2016.Md_thick,MWParamBarros2016.ad_thick,MWParamBarros2016.bd_thick);
        float VcHI = -R*ForceRMiyamotoNagaiBarros2016(R,z,MWParamBarros2016.Md_HI   ,MWParamBarros2016.ad_HI   ,MWParamBarros2016.bd_HI   );
        float VcH2 = -R*ForceRMiyamotoNagaiBarros2016(R,z,MWParamBarros2016.Md_H2   ,MWParamBarros2016.ad_H2   ,MWParamBarros2016.bd_H2   );
        float Vcd  = Vcth + VcTH + VcHI + VcH2;
        float Vc   = Vch + Vcb + Vcd; 
        R /= MWPOT_KPC;
        z /= MWPOT_KPC;

        Vcb  = sqrt(Vcb )/MWPOT_KMS;
        Vch  = sqrt(Vch )/MWPOT_KMS;
        Vcth = sqrt(Vcth)/MWPOT_KMS;
        VcTH = sqrt(VcTH)/MWPOT_KMS;
        VcHI = sqrt(VcHI)/MWPOT_KMS;
        VcH2 = sqrt(VcH2)/MWPOT_KMS;
        Vcd  = sqrt(Vcd )/MWPOT_KMS;
        Vc   = sqrt(Vc  )/MWPOT_KMS;

        fprintf(outBarros2016,"%f %e %e %e %e %e %e %e %e\n",R,Vc,Vch,Vcb,Vcd,Vcth,VcTH,VcHI,VcH2);
    }
    fclose(outBarros2016);
   
    return ;
}

void PlotRotationCurveWang2012(char *fname){
    
    float RadiusMin = 0.01;
    float RadiusMax = 50.0;
    float dRadius = 0.02;
    int nR = 1+(RadiusMax-RadiusMin)/dRadius;
    double te  = 5.0*MWPOT_GYR;
    double phi = (90+20)*DegToRad, z = 0.e0;
    double Pot, a_r, a_phi, a_theta;
    FILE *out = fopen(fname,"w");
    for(int ir=0; ir<nR; ir++){
        float R    = RadiusMin + ir*dRadius;
        float z    = 0.e0;
        R *= MWPOT_KPC;
        z *= MWPOT_KPC;
        PotAccDwekWangBar(te,R,phi,z,&Pot,&a_r,&a_phi,&a_theta);
        float Vcb = -R*a_r;
        float Vcd = -R*ForceRMiyamotoNagai1(R,z,MWParamWang2012.Md,MWParamWang2012.ad,MWParamWang2012.bd);
        float Vch = -R*ForceRLogarithmic(R,z,MWParamWang2012.Vh,MWParamWang2012.Rh);
        float Vc  = Vcb + Vcd + Vch; 
        R /= MWPOT_KPC;
        z /= MWPOT_KPC;

        Vcb  = sqrt(Vcb )/MWPOT_KMS;
        Vcd  = sqrt(Vcd )/MWPOT_KMS;
        Vch  = sqrt(Vch )/MWPOT_KMS;
        Vc   = sqrt(Vc  )/MWPOT_KMS;

        fprintf(out,"%f %e %e %e %e \n",R,Vc,Vcb,Vcd,Vch);
    }
    fclose(out);

    return ;
}

void PlotRotationCurveBovy2015(char *fname){

    return ;
}

void PlotSolarOrbits(void){

    int MWModelID = MWModelFlynn1996;
    int SolarMotionID = SolarMotionDehnenBinney1998;
    InitializeMilkyWayPotential(MWModelID);
    OrbitIntegrationSun(MWModelID,SolarMotionID,0);
    
    return ;
}

void PlotSolarOrbitsAllModels(int PlotMode){

    //int MWModelID = MWModelFlynn1996;
    //int SolarMotionID = SolarMotionDehnenBinney1998;
    char MWModelName[100];
    char SMModelName[100];
    float RMin =  7.0, RMax = 10.0;
    float zMin = -0.5, zMax = +0.5;

    int nPlotX = NymberOfMWModel;
    int nPlotY = NumberOfSolarMotion;
    float CH = 2.0;
    float LW = 1.0;
    OpenPGPlot("out/SolarOrbits",PlotMode);
    cpgpap(18.0,0.5*(float)nPlotY/(float)nPlotX);
    cpgsubp(nPlotX,nPlotY);
    for(int i=0; i<nPlotX; i++){

        InitializeMilkyWayPotential(i);
        GetMilkyWayModelName(i,MWModelName);

        for(int j=0; j<NumberOfSolarMotion; j++){
            GetSolarMotionodelName(j,SMModelName);

            cpgpanl(1+i,1+j);
            cpgsvp(0.2,0.9,0.1,0.8);
            cpgswin(RMin,RMax,zMin,zMax);
            cpgsch(CH);
            cpgslw(LW);
            cpgsci(1);
            cpgbox("BCTSN",0.5,5.0,"BCTSN",0.5,5.0);
            cpglab("R [kpc]","z [kpc]","");
            cpgtext(RMin+0.05*(RMax-RMin),zMax-0.15*(zMax-zMin),MWModelName);
            cpgtext(RMin+0.05*(RMax-RMin),zMax-0.25*(zMax-zMin),SMModelName);
            OrbitIntegrationSun(i,j,3);
        }
    }
    ClosePGPlot();
    
    return ;
}

static void PlotObsRC(int MWModelID){
    
    float RMin = 0.01, RMax = 12.0;
    int i = MWModelID;
    int ism;
    double R0;
    if(i==MWModelFlynn1996){
        ism = MWParamFlynn1996.SolarMotionID;
        R0  = MWParamFlynn1996.R0/MWPOT_KPC;
    }
    if(i==MWModelIrrgang2013ModelI){
        ism = MWParamIrrgang2013.SolarMotionID;
        R0  = MWParamIrrgang2013.R0/MWPOT_KPC;
    }
    if(i==MWModelIrrgang2013ModelII){
        ism = MWParamIrrgang2013.SolarMotionID;
        R0  = MWParamIrrgang2013.R0/MWPOT_KPC;
    }
    if(i==MWModelIrrgang2013ModelIII){
        ism = MWParamIrrgang2013.SolarMotionID;
        R0  = MWParamIrrgang2013.R0/MWPOT_KPC;
    }
    if(i==MWModelPouliasis2017ModelI){
        ism = MWParamPouliasis2017.SolarMotionID;
        R0  = MWParamPouliasis2017.R0/MWPOT_KPC;
    }
    if(i==MWModelPouliasis2017ModelII){
        ism = MWParamPouliasis2017.SolarMotionID;
        R0  = MWParamPouliasis2017.R0/MWPOT_KPC;
    }
    if(i==MWModelBarros2016){
        ism = MWParamBarros2016.SolarMotionID;
        R0  = MWParamBarros2016.R0/MWPOT_KPC;
    }
    if(i==MWModelWang2012){
        ism = MWParamWang2012.SolarMotionID;
        R0  = MWParamWang2012.R0/MWPOT_KPC;
    }
    if(i==MWModelBovy2015){
        ism = MWParamBovy2015.SolarMotionID;
        R0  = MWParamBovy2015.R0/MWPOT_KPC;
    }
    //GetSolarMotionodelName(ism,SMModelName);
    double x_sun[3], V_sun[3];
    SetSolarMotion(x_sun,V_sun,R0*MWPOT_KPC,0.0,ism);
    double V0 = RotaionVelocityLSR(R0*MWPOT_KPC,ism)/MWPOT_KMS;
    //SetSolarPeculiarMotion(&Vsun[0],&Vsun[1],&Vsun[2],SolarMotionDehnenBinney1998);
    
#if 1 
    // Sofue (2012)
    cpgsci(14);
    cpgtext(RMin+0.50*(RMax-RMin),310.0,"Sofue 2012");
    PlotRotationCurveSofue2012(0,R0,V_sun);
#endif

#if 1
    // Reid et al (2014)
    cpgsci(13);
    cpgtext(RMin+0.75*(RMax-RMin),310.0,"Reid+2014");
#if 1
    double Us, Vs, Ws;
    SetSolarPeculiarMotion(&Us,&Vs,&Ws,ism);
    V_sun[0] = Us/MWPOT_KMS;
    V_sun[1] = Vs/MWPOT_KMS + V0;
    V_sun[2] = Ws/MWPOT_KMS;
#endif
#if 0   // for Model A5 of Table 4
    V_sun[0] = 10.7;
    V_sun[1] = 15.6 + V0;
    V_sun[2] =  8.9;
    R0 = 8.34;
    V0 = 240.0;
#endif
    PlotRotationCurveReid2014(0,R0,V0,V_sun);
#endif

    cpgsci(1);

    return ;
}

static void PlotLSR(int MWModelID){

    char SMModelName[100];
    double R0;
    int i = MWModelID;
    int ism = 0;

    if(i==MWModelFlynn1996){
        ism = MWParamFlynn1996.SolarMotionID;
        R0  = MWParamFlynn1996.R0/MWPOT_KPC;
    }
    if(i==MWModelIrrgang2013ModelI){
        ism = MWParamIrrgang2013.SolarMotionID;
        R0  = MWParamIrrgang2013.R0/MWPOT_KPC;
    }
    if(i==MWModelIrrgang2013ModelII){
        ism = MWParamIrrgang2013.SolarMotionID;
        R0  = MWParamIrrgang2013.R0/MWPOT_KPC;
    }
    if(i==MWModelIrrgang2013ModelIII){
        ism = MWParamIrrgang2013.SolarMotionID;
        R0  = MWParamIrrgang2013.R0/MWPOT_KPC;
    }
    if(i==MWModelPouliasis2017ModelI){
        ism = MWParamPouliasis2017.SolarMotionID;
        R0  = MWParamPouliasis2017.R0/MWPOT_KPC;
    }
    if(i==MWModelPouliasis2017ModelII){
        ism = MWParamPouliasis2017.SolarMotionID;
        R0  = MWParamPouliasis2017.R0/MWPOT_KPC;
    }
    if(i==MWModelBarros2016){
        ism = MWParamBarros2016.SolarMotionID;
        R0  = MWParamBarros2016.R0/MWPOT_KPC;
    }
    if(i==MWModelWang2012){
        ism = MWParamWang2012.SolarMotionID;
        R0  = MWParamWang2012.R0/MWPOT_KPC;
    }
    if(i==MWModelBovy2015){
        ism = MWParamBovy2015.SolarMotionID;
        R0  = MWParamBovy2015.R0/MWPOT_KPC;
    }
    GetSolarMotionodelName(ism,SMModelName);
    double x[3], v[3];
    SetSolarMotion(x,v,R0*MWPOT_KPC,0.0,ism);
    double vLSR = RotaionVelocityLSR(R0*MWPOT_KPC,ism)/MWPOT_KMS;
    //fprintf(stderr,"  LSR value: R0 = %f V0 = %f Omega0 = %f Ws = %f\n",
    //        R0,vLSR,vLSR/R0,-v[0]/MWPOT_KMS/R0);
    
    cpgsci(2);
    cpgpt1(R0,vLSR,9);
    cpgtext(4.0,270,"LSR w/ ");
    cpgtext(5.0,270,SMModelName);

    return ;
}

void PlotDensityDistributionAllModels(int PlotMode){
        
    //InitializeMilkyWayPotentialWang2012();

    char MWModelName[100];
    float RMin = 0.01, RMax = 12.0;
    float zMin = 0.00, zMax = 0.5*RMax;
    float dR = 0.01, dz = dR;
    int nR = 1+(RMax-RMin)/dR;
    int nZ = 1+(zMax-zMin)/dz;

    int nPlotX = NymberOfMWModel;
    int nPlotY = 5;
    float CH = 2.0;
    float LW = 1.0;
    float colorRhoMax = +2.5;   // log(rho(Msun/pc3))
    float colorRhoMin = -2.5;
    float colorPotMax = -1.5;   // 10^5 km^2/s^2 
    float colorPotMin = -5.5;
    float dcolorRho = 0.e0;
    float dcolorPot = 0.e0;
    int MinInd, MaxInd, CurrentColorNumber;

    OpenPGPlot("out/MilkyWayModelStructure",PlotMode);
    //cpgpap(18.0,0.5*(float)nPlotY/(float)nPlotX);
    //cpgpap(14.0,0.5*(float)nPlotY/(float)nPlotX);
    cpgpap(13.0+NymberOfMWModel,0.5*(float)nPlotY/(float)nPlotX);
    cpgsubp(nPlotX,nPlotY);
    cpgqcir(&MinInd,&MaxInd);
    CurrentColorNumber = (MaxInd-MinInd);
    dcolorRho = (float)(colorRhoMax-colorRhoMin)/(float)CurrentColorNumber;
    dcolorPot = (float)(colorPotMax-colorPotMin)/(float)CurrentColorNumber;
    palett(17,1.0,0.5);

    for(int i=0; i<nPlotX; i++){

        InitializeMilkyWayPotential(i);
        GetMilkyWayModelName(i,MWModelName);
        fprintf(stderr,"Milky Way Model: %s\n",MWModelName);

        //// density
        cpgpanl(1+i,1);
        cpgsvp(0.2,0.9,0.1,0.8);
        cpgswin(RMin,RMax,zMin,zMax);
        for(int ir=0; ir<nR; ir++){
            float R = RMin + ir*dR;
            for(int iz=0; iz<nZ; iz++){
                float z = zMin + iz*dz;
                float rho = DensityTotal(R*MWPOT_KPC,z*MWPOT_KPC,i);
                float val = log10(rho/(MWPOT_MSUN/CUBE(MWPOT_PC)));
                if(val < colorRhoMin)  val = colorRhoMin;
                if(val > colorRhoMax)  val = colorRhoMax;
                int color_table = (val-colorRhoMin)/dcolorRho;
                if(color_table == CurrentColorNumber)  color_table --;
                cpgsci(color_table+MinInd);
                cpgrect(R-0.5*dR,R+0.5*dR,z-0.5*dz,z+0.5*dz);

                //if(z==0.0)  fprintf(stderr,"R=%f z=%f rho=%f ic=%d\n",R,z,val,color_table);
            }
        }
        cpgsch(CH);
        cpgslw(LW);
        cpgsci(1);
        cpgbox("BCTSN",2.0,2.,"BCTSN",1.0,5.0);
        cpglab("R [kpc]","z [kpc]","");
        cpgsci(0);
        cpgtext(RMin+0.05*(RMax-RMin),zMax-0.15*(zMax-zMin),MWModelName);
       
        // color bar
        cpgsvp(0.20,0.75,0.81,0.84);
        cpgswin(colorRhoMin,colorRhoMax,0,1);
        for(int i=0;i<CurrentColorNumber;i++){
            cpgsci(i+MinInd);
            cpgrect(dcolorRho*i+colorRhoMin,dcolorRho*(i+1)+colorRhoMin,0,1);
        }
        cpgsch(0.7*CH);
        cpgsci(1);
        cpgbox("BCTMSL",0.0,5.0,"BC",1.0,2.0);
        cpgtext(colorRhoMax+0.05*(colorRhoMax-colorRhoMin),0.5,"[M\\dsun\\u pc\\u3\\d]");
       

        //// potential 
        cpgpanl(1+i,2);
        cpgsvp(0.2,0.9,0.1,0.8);
        cpgswin(RMin,RMax,zMin,zMax);
        for(int ir=0; ir<nR; ir++){
            float R = RMin + ir*dR;
            for(int iz=0; iz<nZ; iz++){
                float z = zMin + iz*dz;
                float rho = PotentialTotal(R*MWPOT_KPC,z*MWPOT_KPC,i);
                float val = rho/(1.e+5*SQ(MWPOT_KMS));
                if(val < colorPotMin)  val = colorPotMin;
                if(val > colorPotMax)  val = colorPotMax;
                int color_table = (val-colorPotMin)/dcolorPot;
                if(color_table == CurrentColorNumber)  color_table --;
                cpgsci(color_table+MinInd);
                cpgrect(R-0.5*dR,R+0.5*dR,z-0.5*dz,z+0.5*dz);
            }
        }
        cpgsch(CH);
        cpgslw(LW);
        cpgsci(1);
        cpgbox("BCTSN",2.0,2.,"BCTSN",1.0,5.0);
        cpglab("R [kpc]","z [kpc]","");
        //cpgsci(0);
        cpgtext(RMin+0.05*(RMax-RMin),zMax-0.15*(zMax-zMin),MWModelName);

        // color bar
        cpgsvp(0.20,0.75,0.81,0.84);
        cpgswin(colorPotMin,colorPotMax,0,1);
        for(int i=0;i<CurrentColorNumber;i++){
            cpgsci(i+MinInd);
            cpgrect(dcolorPot*i+colorPotMin,dcolorPot*(i+1)+colorPotMin,0,1);
        }
        cpgsch(0.7*CH);
        cpgsci(1);
        cpgbox("BCTMS",0.0,5.0,"BC",1.0,2.0);
        cpgtext(colorPotMax+0.05*(colorPotMax-colorPotMin),0.5,"[10\\u5\\d km\\u2\\d s\\u-2\\d]");

    
        //// Rotation Curves
        cpgpanl(1+i,3);
        cpgsvp(0.2,0.9,0.1,0.8);
        cpgswin(RMin,RMax,0.0,300.0);
        cpgsch(CH);
        cpgslw(LW);
        cpgsci(1);
        for(int ir=0; ir<nR; ir++){
            float R = RMin + ir*dR;
            if(i==MWModelFlynn1996)
                PlotRotationCurveFlynn1996Body(R*MWPOT_KPC,0.0);
            if(i==MWModelIrrgang2013ModelI)
                PlotRotationCurveIrrgang2013ModelIBody(R*MWPOT_KPC,0.0);
            if(i==MWModelIrrgang2013ModelII)
                PlotRotationCurveIrrgang2013ModelIIBody(R*MWPOT_KPC,0.0);
            if(i==MWModelIrrgang2013ModelIII)
                PlotRotationCurveIrrgang2013ModelIIIBody(R*MWPOT_KPC,0.0);
            if(i==MWModelPouliasis2017ModelI)
                PlotRotationCurvePouliasis2017Body(R*MWPOT_KPC,0.0);
            if(i==MWModelPouliasis2017ModelII)
                PlotRotationCurvePouliasis2017Body(R*MWPOT_KPC,0.0);
            if(i==MWModelBarros2016)
                PlotRotationCurveBarros2016Body(R*MWPOT_KPC,0.0);
            if(i==MWModelWang2012)
                PlotRotationCurveWang2012Body(R*MWPOT_KPC,0.0);
            if(i==MWModelBovy2015)
                PlotRotationCurveBovy2015Body(R*MWPOT_KPC,0.0);
        }
        cpgsch(CH);
        cpgslw(LW);
        cpgsci(1);
        cpgbox("BCTSN",2.0,2.,"BCTSN",50.0,5.0);
        cpglab("R [kpc]","Vc [km s\\u-1\\d]","");
        cpgtext(RMin+0.05*(RMax-RMin),310,MWModelName);
        // Obs RC
        PlotObsRC(i);
        // LSR
        cpgsch(CH);
        PlotLSR(i);


        //// Frequencies
        cpgpanl(1+i,4);
        cpgsvp(0.2,0.9,0.1,0.8);
        cpgswin(RMin,RMax,0.0,150.0);
        cpgsch(CH);
        cpgslw(LW);
        cpgsci(1);
        for(int ir=0; ir<nR; ir++){
            float R = RMin + ir*dR;
            float W = RotationalFrequency(R*MWPOT_KPC,i)*MWPOT_KPC/MWPOT_KMS;
            float k = EpicyclicFrequency(R*MWPOT_KPC,i)*MWPOT_KPC/MWPOT_KMS;
            cpgsci(1);
            cpgpt1(R,W,1);
            cpgpt1(R,W+0.5*k,1);
            cpgpt1(R,W-0.5*k,1);
            cpgsci(2);
            cpgpt1(R,k,1);
        }
        cpgsch(CH);
        cpgslw(LW);
        cpgsci(1);
        cpgbox("BCTSN",2.0,2.,"BCTSN",50.0,5.0);
        cpglab("R [kpc]","Frequencies [km s\\u-1\\d]","");


        //// vertical force
        cpgpanl(1+i,5);
        cpgsvp(0.2,0.9,0.1,0.8);
        cpgswin(RMin,RMax,1.0,4.0);
        cpgsch(CH);
        cpgslw(LW);
        cpgsci(1);
        for(int ir=0; ir<nR; ir++){
            double R = RMin + ir*dR;
            double z = 1.1;
            double Kz = ForceZTotal(R*MWPOT_KPC,z*MWPOT_KPC,i);
            if(i==MWModelWang2012){
                double te  = 5.0*MWPOT_GYR;
                double phi = (90+20)*DegToRad;
                double az  = ForceZDwekWangBar(te,R*MWPOT_KPC,phi,z*MWPOT_KPC);
                //fprintf(stderr,"R = %f Kz = %e az = %e\n",R,Kz,az);
                Kz += az;
            }
            Kz /= 2.0*PI*MWPOT_G*MWPOT_MSUN/SQ(MWPOT_PC);
            float val = log10(fabs(Kz));
            cpgpt1(R,val,1);
            //fprintf(stderr,"R = %f Kz = %e\n",R,Kz);
        }
        cpgsch(CH);
        cpgslw(LW);
        cpgsci(1);
        cpgbox("BCTSN",2.0,2.,"BCTSNL2",0.0,5.0);
        cpglab("R [kpc]","\\gS\\d1.1kpc\\u [Msun pc\\u-2\\d]","");
        cpgtext(RMin+0.05*(RMax-RMin),4.05,MWModelName);
        // Bovy & Rix 2013
        cpgsci(14);
        cpgtext(RMin+0.7*(RMax-RMin),4.1,"Bovy & Rix 2013");
        PlotDynamicalSurfaceDensityBovyRix2013(1);
    }

    ClosePGPlot();

    return ;
}
    
void PlotVelocityFieldGalacticCoordinateAllModels(void){

    //CheckGalacticCoordinate(0);

    char MWModelName[100];
    for(int i=0; i<NymberOfMWModel; i++){
        InitializeMilkyWayPotential(i);
        GetMilkyWayModelName(i,MWModelName);
        fprintf(stderr,"Milky Way Model: %s\n",MWModelName);

        PlotVelocityFieldGalacticCoordinate(i);
    }

    return ;
}
    
void PlotVelocityFieldGalacticCoordinate(int MWModelID){

    //int ism   = MWParamFlynn1996.SolarMotionID;
    //float R0  = MWParamFlynn1996.R0/MWPOT_KPC;

    double R0 =  8.0;
    double V0 = -220.0;
    //double Wsun = Vcir/Rsun;    // km/s/kpc
    //double A = 14.5, B = -11.5; // km/s/kpc
    double LSRPos[] = {0.0, -R0, 0.0};  // kpc;
    double LSRVel[] = { V0, 0.0, 0.0};  // km/s

#ifdef IN_HELIOCENTRIC_VELOCITY
    double U, V, W;
    int SolarMotionID = SolarMotionSchonrich2009;
    SetSolarPeculiarMotion(&U,&V,&W,SolarMotionID);
    LSRVel[0] += -V; //-SolarMotionUVW_SBD10[1];  // V 
    LSRVel[1] +=  U; // SolarMotionUVW_SBD10[0];  // U
    LSRVel[2] +=  W; // SolarMotionUVW_SBD10[2];  // W
#endif

    float Xmin = -30.0, Xmax = 30.0, dX = 0.1;  // kpc
    float Ymin = -30.0, Ymax = 30.0, dY = 0.1;
    int nX = 1+(Xmax-Xmin)/dX;
    int nY = 1+(Ymax-Ymin)/dY;
    float Dmax = 10.0;

    int PlotMode = 0;
    int nPlotX = 3, nPlotY = 2;
    int MinInd, MaxInd, CurrentColorNumber;
    float colorMax[] = { 200,  50, 25};
    float colorMin[] = {-200,-450,-25};
    float dcolor[3];
    float lw = 1.5, ch = 1.5; 

    OpenPGPlot("out/test_GalCoordinate",PlotMode);
    cpgpap(12.0,(float)nPlotY/nPlotX);
    cpgsubp(nPlotX,nPlotY);
    cpgqcir(&MinInd,&MaxInd);
    CurrentColorNumber = (MaxInd-MinInd);
    palett(5,1.0,0.5);

    /// color bar
    for(int ip=0; ip<nPlotY; ip++){
        dcolor[ip] = (float)(colorMax[ip]-colorMin[ip])/(float)CurrentColorNumber;

        cpgpanl(2,1+ip);
        cpgsvp(0.2,0.7,0.91,0.94);
        cpgswin(colorMin[ip],colorMax[ip],0,1);
        for(int i=0;i<CurrentColorNumber;i++){
            cpgsci(i+MinInd);
            cpgrect(dcolor[ip]*i+colorMin[ip],dcolor[ip]*(i+1)+colorMin[ip],0,1);
        }
        cpgsch(0.8*ch);
        cpgslw(0.8*lw);
        cpgsci(1);
        if(ip==0){
            cpgbox("BCTMS",60.0,2.0,"BC",1.0,2.0);
            cpgsch(ch);
#ifdef IN_HELIOCENTRIC_VELOCITY
            cpgtext(colorMax[ip]+0.05*(colorMax[ip]-colorMin[ip]),0.5,"V\\dr,SUN\\u [km/s]");
#else
            cpgtext(colorMax[ip]+0.05*(colorMax[ip]-colorMin[ip]),0.5,"V\\dr,LSR\\u [km/s]");
#endif
        }
        if(ip==1){
            cpgbox("BCTMS",100.0,2.0,"BC",1.0,2.0);
            cpgsch(ch);
#ifdef IN_HELIOCENTRIC_VELOCITY
            cpgtext(colorMax[ip]+0.05*(colorMax[ip]-colorMin[ip]),0.5,"V\\dl,SUN\\u [km/s]");
#else
            cpgtext(colorMax[ip]+0.05*(colorMax[ip]-colorMin[ip]),0.5,"V\\dl,LSR\\u [km/s]");
#endif
        }
    }        

    for(int ix=0; ix<nX; ix++){
        for(int iy=0; iy<nY; iy++){
            float x = Xmin + ix*dX;
            float y = Ymin + iy*dY;
            float z = 0.0;
            float R = sqrt(SQ(x)+SQ(y)), r = sqrt(SQ(R)+SQ(z));
            float Vcir = -CircularVelocity(R*MWPOT_KPC,MWModelID)/MWPOT_KMS;
            float vx = -Vcir*y/R;
            float vy =  Vcir*x/R;
            float vz =  0.e0;
            double Pos[] = { x, y, z}, Pos2[] = {-x,  y, z};
            double Vel[] = {vx,vy,vz}, Vel2[] = {vx,-vy,vz};
            double l, b, d, vl, vb, vr;
            double l2, b2, d2, vl2, vb2, vr2;
            double par, mu_l, mu_b;

            CalcGalacticCoordinatePosition(Pos,LSRPos,&l,&b,&d);
            CalcGalacticCoordinateVelocity(Pos,Vel,LSRPos,LSRVel,&vl,&vb,&vr);
            
            CalcGalacticCoordinatePosition(Pos2,LSRPos,&l2,&b2,&d2);
            CalcGalacticCoordinateVelocity(Pos2,Vel2,LSRPos,LSRVel,&vl2,&vb2,&vr2);
           
            //double GalPos[] = {l,b,d*1.e+3};    // rad, rad, pc
            //double GalVel[] = {vl,vb,vr};       // km/s
            //CalaAstrometricValuesFromGalacticCoodinateValues(GalPos,GalVel,&par,&mu_l,&mu_b);

            //fprintf(stderr,"Pos=(%f,%f,%f) -> GalPos=(%f,%f,%f)\n",Pos[0],Pos[1],Pos[2], l, b, d);
            //fprintf(stderr,"Vel=(%f,%f,%f) -> GalVel=(%f,%f,%f)\n",Vel[0],Vel[1],Vel[2],vl,vb,vr);
           
            l  *= 180.0/PI;
            b  *= 180.0/PI;
           
            l2 *= 180.0/PI;
            b2 *= 180.0/PI;
                
            //if(l==0.e0&&d==R0){
            //if(R==0.0){
            //if(R<0.05){
            if(isnan(fabs(vr))==1||isnan(fabs(vl))==1){
                fprintf(stderr,"x = %f y = %f\n",x,y);
                fprintf(stderr,"l = %f d = %f vr = %f vl = %f\n",l,d,vr,vl);
                continue;
            }

            /// map plot
            cpgslw(lw);
            cpgsch(ch);
            float val = 0.0, dvr, dvl;
            for(int ip=0; ip<2; ip++){
                if(ip==0)   val = vr;
                if(ip==1)   val = vl;

                if(val < colorMin[ip])  val = colorMin[ip];
                if(val > colorMax[ip])  val = colorMax[ip];
                int color_table = (val-colorMin[ip])/dcolor[ip];
                if(color_table == CurrentColorNumber)  color_table --;

                //// x-y
                cpgpanl(1,1+ip);
                cpgsvp(0.15,0.90,0.15,0.90);
                //cpgswin(Xmin,Xmax,Ymin,Ymax);
                cpgswin(-15,+15,-23, +7);
                cpgsci(color_table+MinInd);
                cpgpt1(x,y,3);
                
                //// l-d
                cpgpanl(2,1+ip);
                cpgsvp(0.15,1.85,0.15,0.90);
                cpgswin(+180.0,-180.0,0.0,Dmax);
                cpgsci(color_table+MinInd);
                cpgpt1(l,d,3);
                
                ////// l-v
                //cpgpanl(2,1+ip);
                //cpgsvp(0.1,1.9,0.1,0.9);
                //cpgswin(+180.0,-180.0,colorMin[ip],colorMax[ip]);
                //cpgsci(color_table+MinInd);
                //cpgpt1(l,val,3);
            }
        }
    }
    for(int ip=0; ip<nPlotY; ip++){
        cpgsci(1);

        cpgpanl(1,1+ip);
        cpgsvp(0.15,0.90,0.15,0.90);
        cpgswin(-20,+20,-27,+13);
        cpgbox("BCTNS",.0,.0,"BCTNS",.0,.0);
        cpgsch(1.5*ch);
        cpgpt1(LSRPos[0],LSRPos[1],9);
        cpgsch(ch);
        
        /// l-d
        cpgpanl(2,1+ip);
        cpgsvp(0.15,1.85,0.15,0.90);
        cpgswin(+180.0,-180.0,0.0,Dmax);
        cpgbox("BCTNS",.0,.0,"BCTNS",.0,.0);
        cpglab("l [deg]","D [kpc]","");
        
        /////// l-v
        //cpgpanl(2,1+ip);
        //cpgsvp(0.1,1.9,0.1,0.9);
        //cpgswin(+180.0,-180.0,colorMin[ip],colorMax[ip]);
        //cpgbox("BCTNS",.0,.0,"BCTNS",100.0,5.0);
        //if(ip==0)   cpglab("l [deg]","V\\dr\\u [km/s]","");
        //if(ip==1)   cpglab("l [deg]","V\\dl\\u [km/s]","");
    }
    ClosePGPlot();

    return ;
}

static void PlotRotationCurveFlynn1996Body(double R, double z){
    float Vch  = -R*ForceRLogarithmic(R,z,MWParamFlynn1996.Vh,MWParamFlynn1996.Rh);
    float Vcb  = -R*ForceRPlummer(R,z,MWParamFlynn1996.Mb,MWParamFlynn1996.Rb);
    float Vcc  = -R*ForceRPlummer(R,z,MWParamFlynn1996.Mc,MWParamFlynn1996.Rc);
    float Vcd  = -R*ForceRMiyamotoNagaiFlynn1996(R,z,MWParamFlynn1996.Md,MWParamFlynn1996.ad,MWParamFlynn1996.bd);
    float Vc   = Vch + Vcb + Vcc + Vcd; 

    R  /= MWPOT_KPC;
    Vch = sqrt(Vch    )/MWPOT_KMS;
    Vcb = sqrt(Vcb+Vcc)/MWPOT_KMS;
    Vcd = sqrt(Vcd)/MWPOT_KMS;
    Vc  = sqrt(Vc )/MWPOT_KMS;

    cpgsci(1);
    cpgpt1(R,Vc ,1);
    cpgsci(2);
    cpgpt1(R,Vch,1);
    cpgsci(3);
    cpgpt1(R,Vcb,1);
    cpgsci(4);
    cpgpt1(R,Vcd,1);

    return ;
}

static void PlotRotationCurveIrrgang2013ModelIBody(double R, double z){
    float Vch = -R*ForceRAM1986(R,z,MWParamIrrgang2013.Mh,MWParamIrrgang2013.Rh);
    float Vcb = -R*ForceRPlummer(R,z,MWParamIrrgang2013.Mb,MWParamIrrgang2013.Rb);
    float Vcd = -R*ForceRMiyamotoNagai1(R,z,MWParamIrrgang2013.Md,MWParamIrrgang2013.ad,MWParamIrrgang2013.bd);
    float Vc  = Vch + Vcb + Vcd; 

    R   /= MWPOT_KPC;
    Vch  = sqrt(Vch )/MWPOT_KMS;
    Vcb  = sqrt(Vcb )/MWPOT_KMS;
    Vcd  = sqrt(Vcd )/MWPOT_KMS;
    Vc   = sqrt(Vc  )/MWPOT_KMS;

    cpgsci(1);
    cpgpt1(R,Vc ,1);
    cpgsci(2);
    cpgpt1(R,Vch,1);
    cpgsci(3);
    cpgpt1(R,Vcb,1);
    cpgsci(4);
    cpgpt1(R,Vcd,1);

    return ;
}

static void PlotRotationCurveIrrgang2013ModelIIBody(double R, double z){
    float Vch = -R*ForceRWE1999(R,z,MWParamIrrgang2013.Mh,MWParamIrrgang2013.Rh);
    float Vcb = -R*ForceRPlummer(R,z,MWParamIrrgang2013.Mb,MWParamIrrgang2013.Rb);
    float Vcd = -R*ForceRMiyamotoNagai1(R,z,MWParamIrrgang2013.Md,MWParamIrrgang2013.ad,MWParamIrrgang2013.bd);
    float Vc  = Vch + Vcb + Vcd; 

    R   /= MWPOT_KPC;
    Vch  = sqrt(Vch )/MWPOT_KMS;
    Vcb  = sqrt(Vcb )/MWPOT_KMS;
    Vcd  = sqrt(Vcd )/MWPOT_KMS;
    Vc   = sqrt(Vc  )/MWPOT_KMS;

    cpgsci(1);
    cpgpt1(R,Vc ,1);
    cpgsci(2);
    cpgpt1(R,Vch,1);
    cpgsci(3);
    cpgpt1(R,Vcb,1);
    cpgsci(4);
    cpgpt1(R,Vcd,1);

    return ;
}

static void PlotRotationCurveIrrgang2013ModelIIIBody(double R, double z){
    float Vch = -R*ForceRNFW_Rs(R,z,MWParamIrrgang2013.Mh,MWParamIrrgang2013.Rh);
    float Vcb = -R*ForceRPlummer(R,z,MWParamIrrgang2013.Mb,MWParamIrrgang2013.Rb);
    float Vcd = -R*ForceRMiyamotoNagai1(R,z,MWParamIrrgang2013.Md,MWParamIrrgang2013.ad,MWParamIrrgang2013.bd);
    float Vc  = Vch + Vcb + Vcd; 

    R   /= MWPOT_KPC;
    Vch  = sqrt(Vch )/MWPOT_KMS;
    Vcb  = sqrt(Vcb )/MWPOT_KMS;
    Vcd  = sqrt(Vcd )/MWPOT_KMS;
    Vc   = sqrt(Vc  )/MWPOT_KMS;

    cpgsci(1);
    cpgpt1(R,Vc ,1);
    cpgsci(2);
    cpgpt1(R,Vch,1);
    cpgsci(3);
    cpgpt1(R,Vcb,1);
    cpgsci(4);
    cpgpt1(R,Vcd,1);

    return ;
}

static void PlotRotationCurvePouliasis2017Body(double R, double z){
    float Vch  = -R*ForceRAM1986(R,z,MWParamPouliasis2017.Mh,MWParamPouliasis2017.Rh);
    float Vcb  = -R*ForceRPlummer(R,z,MWParamPouliasis2017.Mb,MWParamPouliasis2017.Rb);
    float Vcth = -R*ForceRMiyamotoNagai1(R,z,MWParamPouliasis2017.Md_th,MWParamPouliasis2017.ad_th,MWParamPouliasis2017.bd_th);
    float VcTH = -R*ForceRMiyamotoNagai1(R,z,MWParamPouliasis2017.Md_TH,MWParamPouliasis2017.ad_TH,MWParamPouliasis2017.bd_TH);
    float Vcd  = Vcth + VcTH;
    float Vc   = Vch + Vcb + Vcd; 

    R   /= MWPOT_KPC;
    Vch  = sqrt(Vch )/MWPOT_KMS;
    Vcb  = sqrt(Vcb )/MWPOT_KMS;
    Vcd  = sqrt(Vcd )/MWPOT_KMS;
    Vcth = sqrt(Vcth)/MWPOT_KMS;
    VcTH = sqrt(VcTH)/MWPOT_KMS;
    Vc   = sqrt(Vc  )/MWPOT_KMS;

    cpgsci(1);
    cpgpt1(R,Vc ,1);
    cpgsci(2);
    cpgpt1(R,Vch,1);
    cpgsci(3);
    cpgpt1(R,Vcb,1);
    //cpgsci(4);
    //cpgpt1(R,Vcd,1);
    cpgsci(4);
    cpgpt1(R,Vcth,1);
    cpgsci(5);
    cpgpt1(R,VcTH,1);

    return ;
}

static void PlotRotationCurveBarros2016Body(double R, double z){
    float Vcb  = -R*ForceRHernquist(R,z,MWParamBarros2016.Mb,MWParamBarros2016.Rb);
    float Vch  = -R*ForceRLogarithmic(R,z,MWParamBarros2016.Vh,MWParamBarros2016.Rh);
    float Vcth = -R*ForceRMiyamotoNagaiBarros2016(R,z,MWParamBarros2016.Md_thin ,MWParamBarros2016.ad_thin ,MWParamBarros2016.bd_thin );
    float VcTH = -R*ForceRMiyamotoNagaiBarros2016(R,z,MWParamBarros2016.Md_thick,MWParamBarros2016.ad_thick,MWParamBarros2016.bd_thick);
    float VcHI = -R*ForceRMiyamotoNagaiBarros2016(R,z,MWParamBarros2016.Md_HI   ,MWParamBarros2016.ad_HI   ,MWParamBarros2016.bd_HI   );
    float VcH2 = -R*ForceRMiyamotoNagaiBarros2016(R,z,MWParamBarros2016.Md_H2   ,MWParamBarros2016.ad_H2   ,MWParamBarros2016.bd_H2   );
    float Vcd  = MAX(0.0,Vcth + VcTH + VcHI + VcH2);
    float Vc   = Vch + Vcb + Vcd; 

    R   /= MWPOT_KPC;
    Vcb  = sqrt(Vcb )/MWPOT_KMS;
    Vch  = sqrt(Vch )/MWPOT_KMS;
    Vcth = sqrt(Vcth)/MWPOT_KMS;
    VcTH = sqrt(VcTH)/MWPOT_KMS;
    VcHI = sqrt(VcHI)/MWPOT_KMS;
    VcH2 = sqrt(VcH2)/MWPOT_KMS;
    Vcd  = sqrt(Vcd )/MWPOT_KMS;
    Vc   = sqrt(Vc  )/MWPOT_KMS;
    
    cpgsci(1);
    cpgpt1(R,Vc ,1);
    cpgsci(2);
    cpgpt1(R,Vch,1);
    cpgsci(3);
    cpgpt1(R,Vcb,1);
    cpgsci(4);
    cpgpt1(R,Vcd,1);

    return ;
}

static void PlotRotationCurveWang2012Body(double R, double z){
    //PlotRotationCurveWang2012("out/RotationCurveWang2012.dat");
    
    double te  = 5.0*MWPOT_GYR;
    double phi = (90+20)*DegToRad;
    double Pot, a_r, a_phi, a_theta;
    PotAccDwekWangBar(te,R,phi,z,&Pot,&a_r,&a_phi,&a_theta);
    float Vcb = -R*a_r;
    float Vch = -R*ForceRLogarithmic(R,z,MWParamWang2012.Vh,MWParamWang2012.Rh);
    float Vcd = -R*ForceRMiyamotoNagai1(R,z,MWParamWang2012.Md,MWParamWang2012.ad,MWParamWang2012.bd);
    float Vc  = Vch + Vcb + Vcd; 

    R   /= MWPOT_KPC;
    Vcb  = sqrt(Vcb )/MWPOT_KMS;
    Vch  = sqrt(Vch )/MWPOT_KMS;
    Vcd  = sqrt(Vcd )/MWPOT_KMS;
    Vc   = sqrt(Vc  )/MWPOT_KMS;
    
    cpgsci(1);
    cpgpt1(R,Vc ,1);
    cpgsci(2);
    cpgpt1(R,Vch,1);
    cpgsci(3);
    cpgpt1(R,Vcb,1);
    cpgsci(4);
    cpgpt1(R,Vcd,1);

    return ;
}

static void PlotRotationCurveBovy2015Body(double R, double z){
    return ;
}
#endif
