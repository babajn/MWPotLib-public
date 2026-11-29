// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef __MILKY_WAY_POTENTIAL_H_INCLUDED__
#define __MILKY_WAY_POTENTIAL_H_INCLUDED__

#define USE_MULTIPLE_BAR_MODE

enum {
    /* 0*/ MWModelFlynn1996,
    /* 1*/ MWModelPouliasis2017ModelI,
    /* 2*/ MWModelPouliasis2017ModelII,
    /* 3*/ MWModelIrrgang2013ModelIII,
    /* 4*/ MWModelBovy2015,    // galpy MWPotential2014
    /* 5*/ MWModelWatkins2018,
    /* 6*/ MWModelDierickxLoeb2017,
    /* 7*/ MWModelBaba2018,                    // rigid thin + thick disks
    /* 8*/ MWModelBaba2018LiveDisk,            // live thin disk + rigid thick disks
    /* 9*/ MWModelBaba2018PureDisk,            // rigid thin disk 
    /*10*/ MWModelBaba2018LiveThinThickDisks,  // halo+bulge only (i.e. for live thin + thick disks)
    /*11*/ MWModelBaba2018LiveThinThickDisksBulge,  // halo only (i.e. for live thin + thick disks)
    /*12*/ MWModelBaba2018UserInput,           // user input 
    /*13*/ MWModelBarros2016,
    /*14*/ MWModelWang2012,
    /*15*/ MWModelJilkova2012,
    /*16*/ MWModelJohnston1995,
    /*17*/ MWModelBatsleer1994, // Batsleer & Dejonghe (1994)'s 2 comp. Stackel
    /*18*/ MWModelFamaey2003,   // Famaey & Dejonghe (2003)'s 3 comp. Stackel
    /*19*/ MWModelAthanassoula1992,
    /*20*/ MWModelMaciejewski2000ModelII,
    /*21*/ MWModelBinneyLogarithmic,            // logarithmic potential (BT08)
     NumberOfMWModel,
    //
    MWModelIrrgang2013ModelI,
    MWModelIrrgang2013ModelII
};

typedef struct StructMilkyWayPotenailParametersFlynn1996_tag            StructFlynn1996; 
typedef struct StructMilkyWayPotenailParametersIrrgang2013_tag          StructIrrgang2013;
typedef struct StructMilkyWayPotenailParametersPouliasis2017_tag        StructPouliasis2017;
typedef struct StructMilkyWayPotenailParametersBarros2016_tag           StructBarros2016;
typedef struct StructMilkyWayPotenailParametersWang2012_tag             StructWang2012;
typedef struct StructMilkyWayPotenailParametersBovy2015_tag             StructBovy2015;
typedef struct StructMilkyWayPotenailParametersWatkins2018_tag          StructWatkins2018;
typedef struct StructMilkyWayPotenailParametersDierickxLoeb2017_tag     StructDierickxLoeb2017;
typedef struct StructMilkyWayPotenailParametersJohnston1995_tag         StructJohnston1995;
typedef struct StructMilkyWayPotenailParametersBaba2018_tag             StructBaba2018;
typedef struct StructMilkyWayPotenailParametersBatsleer1994_tag         StructBatsleer1994;
typedef struct StructMilkyWayPotenailParametersFamaey2003_tag           StructFamaey2003;
typedef struct StructMilkyWayPotenailParametersAthanassoula1992_tag     StructAthanassoula1992;
typedef struct StructMilkyWayPotenailParametersBinneyLogarithmic_tag    StructBinneyLogarithmic;


struct StructMilkyWayPotenailParametersFlynn1996_tag{
    double R0;
    int SolarMotionID;
    // 3 component Miyamoto-Nagai potential
    double Md[3];
    double ad[3];
    double bd[3];
    // logarithmic halo
    double Vh;
    double Rh;
    // Plummer bulge
    double Mb;
    double Rb;
    // Plummer cental component
    double Mc;
    double Rc;
}; // MWParamFlynn1996; 

struct StructMilkyWayPotenailParametersIrrgang2013_tag{
    double R0;
    int SolarMotionID;
    // Migamoto-Nagai disk
    double Md;
    double ad;
    double bd;
    // Plummer bulge
    double Mb;
    double Rb;
    // Allen & Martos halo
    double Mh;
    double Rh;
};

struct StructMilkyWayPotenailParametersPouliasis2017_tag{
    double R0;
    int SolarMotionID;
    // thin disk: Miyamoto-Nagai potential
    double Md_th;
    double ad_th;
    double bd_th;
    // thick disk: Miyamoto-Nagai potential
    double Md_TH;
    double ad_TH;
    double bd_TH;
    // halo
    double Mh;
    double Rh;
    // Plummer bulge
    double Mb;
    double Rb;
}; // MWParamPouliasis2017; 

struct StructMilkyWayPotenailParametersBarros2016_tag{
    double R0;
    int SolarMotionID;
    //double GravConst;
    // 3 component Miyamoto-Nagai potential
    int MNid_th;
    int MNid_TH;
    int MNid_HI;
    int MNid_H2;
    double Md_thin[3];
    double ad_thin[3];
    double bd_thin[3];
    double Md_thick[3];
    double ad_thick[3];
    double bd_thick[3];
    double Md_HI[3];
    double ad_HI[3];
    double bd_HI[3];
    double Md_H2[3];
    double ad_H2[3];
    double bd_H2[3];
    // Hernquist bulge
    double Mb;
    double Rb;
    // logarithmic halo 
    double Vh;
    double Rh;
    double qp;
}; // MWParamBarros2016; 

struct StructMilkyWayPotenailParametersWang2012_tag{
    double R0;
    int SolarMotionID;
    //double qp;
    // thin disk: Miyamoto-Nagai potential
    double Md;
    double ad;
    double bd;
    // Dwek bar
    int mode;
    double Mb;
    double rs;
    double rho0;
    double x0;
    double y0;
    double z0;
    double q2;
    double phib;
    double Wb;
    double dWb;
    double Wbf;
    double tdown;
    double te;
    // logarithmic halo 
    double Vh;
    double Rh;
};

struct StructMilkyWayPotenailParametersBovy2015_tag{
    double R0;
    int SolarMotionID;
    // Miyamoto-Nagai potential
    double Md;
    double ad;
    double bd;
    // NFW halo
    double Mh;
    double Rh;
    double Cnfw;
    // power-law bulge
    double Mb;
    double Rb;  // cut-off radius
    double s_b; // power-law slope
}; // MWParamBovy2015; 

struct StructMilkyWayPotenailParametersWatkins2018_tag{
    double R0;
    int SolarMotionID;
    // Miyamoto-Nagai potential
    double Md;
    double ad;
    double bd;
    // NFW halo
    double Mh;
    double Rh;
    double Cnfw;
    // Hernquist bulge
    double Mb;
    double Rb;
    // Hernquist nucleus
    double Mc;
    double Rc;
};

struct StructMilkyWayPotenailParametersDierickxLoeb2017_tag{
    double R0;
    int SolarMotionID;
    // Disk
    double Md;
    double b0;
    double c0;
    // Hernquist halo
    double Mh;
    double Rh;
    // Hernquist bulge
    double Mb;
    double Rb;
};

struct StructMilkyWayPotenailParametersJohnston1995_tag{
    double R0;
    int SolarMotionID;
    // Miyamoto-Nagai Disk
    double Md;
    double ad;
    double bd;
    // logarithmic halo 
    double Vh;
    double Rh;
    double qp;
    // Hernquist bulge
    double Mb;
    double Rb;
};

struct StructMilkyWayPotenailParametersBaba2018_tag{
    double R0;
    int SolarMotionID;
    // (thin disk) 3-component Miyamoto-Nagai potential
    double Mthin;
    double Rthin;
    double zthin;
    double Md[3];
    double ad[3];
    double bd[3];
    double Mthick;
    double Rthick;
    double zthick;
    double Md_TH[3];
    double ad_TH[3];
    double bd_TH[3];
    // (gas disk) 3-component Miyamoto-Nagai potential
    double Mgas;
    double Rgas;
    double zgas;
    double Mg[3];
    double ag[3];
    double bg[3];
    // NFW halo
    double Mh;
    double Rh;
    double Cnfw;
    // power-law bulge
    double Mb;
    double Rb;  // cut-off radius
    double s_b; // power-law slope
};

struct StructMilkyWayPotenailParametersBatsleer1994_tag{
    double R0;
    int SolarMotionID;
    double Mt;      // total mass
    double fdisk;   // disk mass fraction
    double aD;      // disk scale-length
    double cD;      // disk scale-height
    double aH;      // halo
    double cH;      // halo
};

#include "StackelAxisymmetric.h"
struct StructMilkyWayPotenailParametersFamaey2003_tag{
    double R0;
    int SolarMotionID;
    double Mt;      // total mass
    ParamStackel thin ;
    ParamStackel thick;
    ParamStackel halo ;
    //double fthin;   // thin disk mass fraction
    //double fthick;  // thick disk mass fraction
    //double at;      // thin disk scale-length
    //double ct;      // thin disk scale-height
    //double aT;      // thick disk scale-length
    //double cT;      // thick disk scale-height
    //double aH;      // halo
    //double cH;      // halo
};

struct StructMilkyWayPotenailParametersAthanassoula1992_tag{
    double R0;
    int SolarMotionID;
    // modofiled Hubble bulge
    double rhob;
    double Rb;
    // Kuzmin/Toomre disk
    double Md;
    double Rd;
    double Zd;  // for thick disk method
};

struct StructMilkyWayPotenailParametersBinneyLogarithmic_tag{
    double R0;
    int SolarMotionID;
    double V0;  // asymptotic circular velocity
    double Rc;  // core radius
    double qz;  // axial ratio of the equipotential surface 
};

#endif // __MILKY_WAY_POTENTIAL_H_INCLUDED__

int GetMWModelID(void);
void GetMilkyWayModelName(int ModelID, char *fname);
void PrintAllMWPotLibModels(void);
/* R0 is returned in kpc in all builds. */
void GetMilkyWayModelParameters(int ModelID, double *R0, int *ism);

/* The mass and radius use the library's native units. */
void InitializeSMBH(int flag);
void SetSMBHMass(double mass);
double GetSMBHMass(void);
void SetSMBHRadius(double radius);
double GetSMBHRadius(void);

void InitializeMilkyWayPotential(int ModelID);
void InitializeMilkyWayPotentialFlynn1996(void);
void InitializeMilkyWayPotentialIrrgang2013ModelI(void);
void InitializeMilkyWayPotentialIrrgang2013ModelII(void);
void InitializeMilkyWayPotentialIrrgang2013ModelIII(void);
void InitializeMilkyWayPotentialPouliasis2017ModelI(void);
void InitializeMilkyWayPotentialPouliasis2017ModelII(void);
void InitializeMilkyWayPotentialBarros2016(void);
void InitializeMilkyWayPotentialWang2012(void);
void InitializeMilkyWayPotentialBovy2015(void);
void InitializeMilkyWayPotentialWatkins2018(void);
void InitializeMilkyWayPotentialDierickxLoeb2017(void);
void InitializeMilkyWayPotentialJilkova2012(void);
void InitializeMilkyWayPotentialJohnston1995(void);
void InitializeMilkyWayPotentialBatsleer1994(void);
void InitializeMilkyWayPotentialFamaey2003(void);
void InitializeMilkyWayPotentialAthanassoula1992(void);
void InitializeMilkyWayPotentialMaciejewskiSparke2000ModelII(void);void InitializeMilkyWayPotentialBaba2018(void); // rigid thin + thick disks
void InitializeMilkyWayPotentialBinneyLogarithmic(double V0, double Rc, double q);
void InitializeMilkyWayPotentialBaba2018(void);
void InitializeMilkyWayPotentialBaba2018LiveDisk(void); // live thin disk + rigid thick disks
void InitializeMilkyWayPotentialBaba2018PureDisk(void); // rigid thin disk 
void InitializeMilkyWayPotentialBaba2018LiveThinThickDisks(void);   // live thin + thick disks
void InitializeMilkyWayPotentialBaba2018LiveThinThickDisksBulge(void);   // live thin + thick disks + bulge (i.e. rigid halo only)
/* The input masses and lengths use the library's native units. */
void InitializeMilkyWayPotentialBaba2018UserInput(StructBaba2018 MWParam2018); 


double GetDiskMass(int ModelID);
double GetBulgeMass(int ModelID);
void SetBulgeMass(double factor, int ModelID);
void SetBulgeRadius(double factor, int ModelID);

//void InitializeBarSpiralPotentials(int SpiralID, int BarID);
//void InitializeSpiralPotentialCoxGomez2002(void);
//void InitializeBarSpiralPotentialMonari2016(void);

double DensityTotal(double R, double z, int ModelID);
double Density2DTotal(double t, double R, double phi, double z, int ModelID, int *SpiralID, int *BarID);
double Density2DBaryon(double t, double R, double phi, double z, int ModelID, int *SpiralID, int *BarID);
double Density2DBarSpiral(double t, double R, double phi, double z, int *SpiralID, int *BarID);
double DensityHalo(double R, double z, int ModelID);
double DiskDensityMidPlane(double R, int ModelID);
double DiskSurfaceDensity(double R, int ModelID);
double DensityFlynn1996(double R, double z);
double DensityIrrgang2013ModelI(double R, double z);
double DensityIrrgang2013ModelII(double R, double z);
double DensityIrrgang2013ModelIII(double R, double z);
double DensityPouliasis2017(double R, double z);
double DensityBarros2016(double R, double z);
double DensityWang2012(double R, double z);
double Density2DWang2012(double t, double R, double phi, double z);
double DensityBovy2015(double R, double z);
double DensityWatkins2018(double R, double z);
double DensityDierickxLoeb2017(double R, double z);
double DensityJilkova2012(double R, double z);
double DensityJohnston1995(double R, double z);
double DensityBatsleer1994(double R, double z);
double DensityFamaey2003(double R, double z);
double DensityAthanassoula1992(double R, double z);
double DensityBinneyLogarithmic(double R, double z);
double DensityBaba2018(double R, double z);

double SigvHalo(double r, int ModelID);

void GravitationalForcePotentialTotal(double t, double pos[], double acc[], double *pot, int MWModelID);
void GravitationalForcePotentialTotalBarSpiral(double t, double pos[], double acc[], double *pot, int MWModelID, int *SpiralID, int *BarID);

double PotentialTotal(double R, double z, int MWModelID);
double Potential2DTotal(double t, double R, double phi, double z, int ModelID, int *SpiralID, int *BarID);
double Potential2DBaryon(double t, double R, double phi, double z, int ModelID, int *SpiralID, int *BarID);
double PotentialHalo(double R, double z, int MWModelID);
double PotFlynn1996(double R, double z);
double PotIrrgang2013ModelI(double R, double z);
double PotIrrgang2013ModelII(double R, double z);
double PotIrrgang2013ModelIII(double R, double z);
double PotPouliasis2017(double R, double z);
double PotBarros2016(double R, double z);
double PotWang2012(double R, double z);
double Pot2DWang2012(double t, double R, double phi, double z);
double PotBovy2015(double R, double z);
double PotWatkins2018(double R, double z);
double PotDierickxLoeb2017(double R, double z);
double PotJilkova2012(double R, double z);
double PotJohnston1995(double R, double z);
double PotBatsleer1994(double R, double z);
double PotFamaey2003(double R, double z);
double PotAthanassoula1992(double R, double z);
double PotBinneyLogarithmic(double R, double z);
double PotBaba2018(double R, double z);

double ForceRTotal(double R, double z, int MWModelID);
double ForceATotal(double R, double z, int MWModelID);
double ForceZTotal(double R, double z, int MWModelID);
double ForceR2DBaryon(double t, double R, double phi, double z, int ModelID, int *SpiralID, int *BarID);
double ForceA2DBaryon(double t, double R, double phi, double z, int ModelID, int *SpiralID, int *BarID);
double ForceZ2DBaryon(double t, double R, double phi, double z, int ModelID, int *SpiralID, int *BarID);
double ForceRHalo(double R, double z, int MWModelID);
double ForceAHalo(double R, double z, int MWModelID);
double ForceZHalo(double R, double z, int MWModelID);


void TidalTensorTotalSpiralBar(double t, double R, double phi, double z, int MWModelID, int *SpiralID, int *BarID, double tidal[3][3], double h);

void ForcesTotalSpiralBar(double t, double R, double phi, double z, int *SpiralID, int *BarID, double *pot, double *fR, double *fA, double *fZ);
double ForceRTotalSpiralBar(double t, double R, double phi, double z, int MWModelID, int *SpiralID, int *BarID);
double ForceATotalSpiralBar(double t, double R, double phi, double z, int MWModelID, int *SpiralID, int *BarID);
double ForceZTotalSpiralBar(double t, double R, double phi, double z, int MWModelID, int *SpiralID, int *BarID);
double ForceRSpiralBar(double t, double R, double phi, double z, int *SpiralID, int *BarID);
double ForceASpiralBar(double t, double R, double phi, double z, int *SpiralID, int *BarID);
double ForceZSpiralBar(double t, double R, double phi, double z, int *SpiralID, int *BarID);

double ForceRFlynn1996(double R, double z);
double ForceZFlynn1996(double R, double z);
double ForceRIrrgang2013ModelI(double R, double z);
double ForceZIrrgang2013ModelI(double R, double z);
double ForceRIrrgang2013ModelII(double R, double z);
double ForceZIrrgang2013ModelII(double R, double z);
double ForceRIrrgang2013ModelIII(double R, double z);
double ForceZIrrgang2013ModelIII(double R, double z);
double ForceRPouliasis2017(double R, double z);
double ForceZPouliasis2017(double R, double z);
double ForceRBarros2016(double R, double z);
double ForceZBarros2016(double R, double z);
double ForceRWang2012(double R, double z);
double ForceZWang2012(double R, double z);
double ForceRBovy2015(double R, double z);
double ForceZBovy2015(double R, double z);
double ForceRWatkins2018(double R, double z);
double ForceZWatkins2018(double R, double z);
double ForceRDierickxLoeb2017(double R, double z);
double ForceZDierickxLoeb2017(double R, double z);
double ForceRJilkova2012(double R, double z);
double ForceZJilkova2012(double R, double z);
double ForceRJohnston1995(double R, double z);
double ForceZJohnston1995(double R, double z);
double ForceRBatsleer1994(double R, double z);
double ForceZBatsleer1994(double R, double z);
double ForceRFamaey2003(double R, double z);
double ForceZFamaey2003(double R, double z);
double ForceRAthanassoula1992(double R, double z);
double ForceZAthanassoula1992(double R, double z);
double ForceRBinneyLogarithmic(double R, double z);
double ForceZBinneyLogarithmic(double R, double z);
double ForceRBaba2018(double R, double z);
double ForceZBaba2018(double R, double z);

void GetLindbladResonanceRadii(double Wp, double Rres[], double Lres[], int MWModelID);
void GetLindbladResonanceRadiiHigherOrder(double Wp, double Rres[], double Lres[], int len, int MWModelID);
//void GetLindbladResonanceRadiiHigherOrder(double Wp, double Rres[], double Lres[], int MWModelID);

double RotationalFrequency(double R, int ModelID);
double EpicyclicFrequency(double R, int ModelID);
double VerticalFrequency(double R, int ModelID);
double MeanDynamicalMass(double R, int ModelID);
double CircularEnergy(double Rc, int ModelID);
double VerticalEnergy(double vz, double R, double z, int ModelID);
double EffectivePototential(double R, double Lz, int  ModelID);
double EffectivePototential2D(double t, double R, double phi, double z, double Lz, int  ModelID, int *SpiralID, int *BarID);
double GuidingRadiusFromLz(double Lz, double Rmin, double Rmax, int ModelID);
double GuidingRadiusFromEnergy(double E, double Rmin, double Rmax, int ModelID);
double MWPotCircularVelocity(double R, int ModelID);
double CircularVelocity(double R, int ModelID);
double CircularVelocityDarkHalo(double R, int ModelID);
double CircularVelocityBulge(double R, int ModelID);
double CircularVelocityDisk(double R, int ModelID);
double CircularVelocityDiskThin(double R, int ModelID);
double CircularVelocityDiskThick(double R, int ModelID);
double CircularVelocityFlynn1996(double R);
double CircularVelocityPouliasis2017(double R);
double CircularVelocityBarros2016(double R);
double CircularVelocityIrrgang2013ModelI(double R);
double CircularVelocityIrrgang2013ModelII(double R);
double CircularVelocityIrrgang2013ModelIII(double R);
double CircularVelocityWang2012(double R);
double CircularVelocityBovy2015(double R);
double CircularVelocityWatkins2018(double R);
double CircularVelocityDierickxLoeb2017(double R);
double CircularVelocityJilkova2012(double R);
double CircularVelocityJohnston1995(double R);
double CircularVelocityBatsleer1994(double R);
double CircularVelocityFamaey2003(double R);
double CircularVelocityAthanassoula1992(double R);
double CircularVelocityBinneyLogarithmic(double R);
double CircularVelocityBaba2018(double R);

void ActionEpicycle(double pos[], double vel[], double Action[], double Angle[], double Freq[], int ModelID);


//void InitializeMilkyWayBarSpiralPotential(void);
//void ExternalForcesMilkyWayBarSpiral(void);
//int SetUpInitialConditionsMilkyWayBarSpiralPotential(const int Number);

#ifdef PLOT_WITH_PGPLOT
void PlotRotationCurve(int ModelID);
void PlotRotationCurveFlynn1996(char *fname);
void PlotRotationCurveIrrgang2013ModelI(char *fname);
void PlotRotationCurveIrrgang2013ModelII(char *fname);
void PlotRotationCurveIrrgang2013ModelIII(char *fname);
void PlotRotationCurvePouliasis2017(char *fname);
void PlotRotationCurveBarros2016(char *fname);
void PlotRotationCurveWang2012(char *fname);
void PlotRotationCurveBovy2015(char *fname);

void PlotSolarOrbits(void);
void PlotSolarOrbitsAllModels(int PlotMode);
void PlotDensityDistributionAllModels(int PlotMode);
//void PlotSolarOrbitsAllModels(void);
//void PlotDensityDistributionAllModels(void);
void PlotVelocityFieldGalacticCoordinate(int MWModelID);
void PlotVelocityFieldGalacticCoordinateAllModels(void);
#endif
