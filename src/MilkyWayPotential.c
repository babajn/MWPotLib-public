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
// Model-independent part: model dispatch, totals with bars and spirals, SMBH and
// rotation-curve utilities. Each Milky Way model lives in models/<Model>.c.

//static char MWModelName[100];
//static char SpiralModelName[100];
//static char BarModelName[100];
//static int MWModelID;
//static int SpiralModelID;
//static int BarModelID;
//static double UnitTime;
//static double UnitPos;
//static double UnitAcc;
//static double UnitPot;

static double GravConst = MWPOT_G;

double Msmbh  = 0.e0;
double GMsmbh = 0.e0;
static double Rsmbh  = MWPOT_PC;
void InitializeSMBH(int flag){
    if(flag==ON){
        Msmbh  = 4.2e+6*MWPOT_MSUN;
        GMsmbh = MWPOT_G*Msmbh;
        RefreshSpiralCircularVelocityTables(MWPotAllModels);
        if(MPIGetMyID() == MPI_ROOT_RANK){
            fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
            fprintf(stderr," Msmbh = %e \n",Msmbh/MWPOT_MSUN);   // Msun
        }
        return ;
    }else
        return ;
}
void SetSMBHMass(double mass){
    Msmbh = mass;
    RefreshSpiralCircularVelocityTables(MWPotAllModels);
    return ;
}
double GetSMBHMass(void){
    return Msmbh;    
}
void SetSMBHRadius(double radius){
    Rsmbh = radius;
    RefreshSpiralCircularVelocityTables(MWPotAllModels);
    return ;
}
double GetSMBHRadius(void){
    return Rsmbh;
}
double MrSMBH(double r, double GM){
    return MrPlummer(r,Msmbh,Rsmbh);
    //return Msmbh;
}
double RhoSMBH(double r, double GM){
    return RhoPlummer(r,Msmbh,Rsmbh);
    //return 1.e0/TINY;
}
double PotSMBH(double r, double GM){
    return PotPlummer(r,Msmbh,Rsmbh);
    //if(r<Rsmbh) return GM/Rsmbh;
    //else        return GM/r;
}
double ForceSMBH(double r, double GM){
    return ForcePlummer(r,Msmbh,Rsmbh);
    //if(r<Rsmbh) return -GM/SQ(Rsmbh);
    //else        return -GM/SQ(r);
}

static int MWModelID;
StructFlynn1996          MWParamFlynn1996; 
StructIrrgang2013        MWParamIrrgang2013; 
StructPouliasis2017      MWParamPouliasis2017; 
StructBarros2016         MWParamBarros2016; 
StructWang2012           MWParamWang2012; 
StructBovy2015           MWParamBovy2015; 
StructWatkins2018        MWParamWatkins2018; 
StructDierickxLoeb2017   MWParamDierickxLoeb2017; 
StructBaba2018           MWParamBaba2018; 
StructFlynn1996          MWParamJilkova2012; 
StructJohnston1995       MWParamJohnston1995; 
StructBatsleer1994       MWParamBatsleer1994;
StructFamaey2003         MWParamFamaey2003;
StructAthanassoula1992   MWParamAthanassoula1992;
StructBinneyLogarithmic  MWParamBinneyLogarithmic;
//StructCoxGomes2002      SpiralParamCoxGomez; 
//StructDehnen2000        BarParamDehnen;

//extern void DebugPrintBodyHydroDataIndex(const int i);

int GetMWModelID(void){
    return MWModelID;
}

/////////////
void GetMilkyWayModelName(int ModelID, char *fname){
    if(ModelID==MWModelFlynn1996)
        sprintf(fname,"Flynn+1996");
    else if(ModelID==MWModelIrrgang2013ModelI)
        sprintf(fname,"Irrgang+2013-I");
    else if(ModelID==MWModelIrrgang2013ModelII)
        sprintf(fname,"Irrgang+2013-II");
    else if(ModelID==MWModelIrrgang2013ModelIII)
        sprintf(fname,"Irrgang+2013-III");
    else if(ModelID==MWModelPouliasis2017ModelI)
        sprintf(fname,"Pouliasis+2017-I");
    else if(ModelID==MWModelPouliasis2017ModelII)
        sprintf(fname,"Pouliasis+2017-II");
    else if(ModelID==MWModelBarros2016)
        sprintf(fname,"Barros+2016");
    else if(ModelID==MWModelWang2012)
        sprintf(fname,"Wang+2012");
    else if(ModelID==MWModelBovy2015)
        sprintf(fname,"Bovy2015-galpy");
    else if(ModelID==MWModelWatkins2018)
        sprintf(fname,"Watkins+2018");
    else if(ModelID==MWModelDierickxLoeb2017)
        sprintf(fname,"DierickxLoeb2017");
    else if(ModelID==MWModelJilkova2012)
        sprintf(fname,"Jilkova+2012");
    else if(ModelID==MWModelJohnston1995)
        sprintf(fname,"Johnston+1995");
    else if(ModelID==MWModelBaba2018){
#ifdef BABA2025_MW
        sprintf(fname,"Baba2025");
#else
        sprintf(fname,"Baba2018");
#endif
    }
    else if(ModelID==MWModelBaba2018PureDisk)
        sprintf(fname,"Baba2018-PureDisk");
    else if(ModelID==MWModelBaba2018LiveDisk)
        sprintf(fname,"Baba2018-LiveDisk");
    else if(ModelID==MWModelBaba2018LiveThinThickDisks)
        sprintf(fname,"Baba2018-LiveThickThinDisk");
    else if(ModelID==MWModelBaba2018LiveThinThickDisksBulge)
        sprintf(fname,"Baba2018-LiveThickThinDiskBulge");
    else if(ModelID==MWModelBaba2018UserInput)
        sprintf(fname,"Baba2018-UserInput");
    else if(ModelID==MWModelBatsleer1994)
        sprintf(fname,"BatsleerDehonghe1994");
    else if(ModelID==MWModelFamaey2003)
        sprintf(fname,"FamaeyDehonghe2003");
    else if(ModelID==MWModelAthanassoula1992)
        sprintf(fname,"Athanassoula1992");
    else if(ModelID==MWModelMaciejewski2000ModelII)
        sprintf(fname,"MaciejewskiSparke2000-II");
    else if(ModelID==MWModelBinneyLogarithmic)
        sprintf(fname,"BinneyTremaine-Logarithmic");
    else{
        fprintf(stderr,"Milky Way Model Error\n");
        exit(1);
    }
    return ; 
}

void PrintAllMWPotLibModels(void){
    fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
    char name[100];
    for(int i=0;i<NumberOfMWModel;i++){
        GetMilkyWayModelName(i,name);
        fprintf(stderr," ModelID = %d: ModelName = %s\n",i,name);
    }
    fprintf(stderr,"\n");
    return ;
}

void GetMilkyWayModelParameters(int ModelID, double *R0, int *ism){

    const int i = ModelID;
    if(i==MWModelFlynn1996){
        *ism = MWParamFlynn1996.SolarMotionID;
        *R0  = MWParamFlynn1996.R0/MWPOT_KPC;
    }
    else if(i==MWModelIrrgang2013ModelI){
        *ism = MWParamIrrgang2013.SolarMotionID;
        *R0  = MWParamIrrgang2013.R0/MWPOT_KPC;
    }
    else if(i==MWModelIrrgang2013ModelII){
        *ism = MWParamIrrgang2013.SolarMotionID;
        *R0  = MWParamIrrgang2013.R0/MWPOT_KPC;
    }
    else if(i==MWModelIrrgang2013ModelIII){
        *ism = MWParamIrrgang2013.SolarMotionID;
        *R0  = MWParamIrrgang2013.R0/MWPOT_KPC;
    }
    else if(i==MWModelPouliasis2017ModelI){
        *ism = MWParamPouliasis2017.SolarMotionID;
        *R0  = MWParamPouliasis2017.R0/MWPOT_KPC;
    }
    else if(i==MWModelPouliasis2017ModelII){
        *ism = MWParamPouliasis2017.SolarMotionID;
        *R0  = MWParamPouliasis2017.R0/MWPOT_KPC;
    }
    else if(i==MWModelBarros2016){
        *ism = MWParamBarros2016.SolarMotionID;
        *R0  = MWParamBarros2016.R0/MWPOT_KPC;
    }
    else if(i==MWModelWang2012){
        *ism = MWParamWang2012.SolarMotionID;
        *R0  = MWParamWang2012.R0/MWPOT_KPC;
    }
    else if(i==MWModelBovy2015){
        *ism = MWParamBovy2015.SolarMotionID;
        *R0  = MWParamBovy2015.R0/MWPOT_KPC;
    }
    else if(i==MWModelWatkins2018){
        *ism = MWParamWatkins2018.SolarMotionID;
        *R0  = MWParamWatkins2018.R0/MWPOT_KPC;
    }
    else if(i==MWModelDierickxLoeb2017){
        *ism = MWParamDierickxLoeb2017.SolarMotionID;
        *R0  = MWParamDierickxLoeb2017.R0/MWPOT_KPC;
    }
    else if(i==MWModelJilkova2012){
        *ism = MWParamJilkova2012.SolarMotionID;
        *R0  = MWParamJilkova2012.R0/MWPOT_KPC;
    }
    else if(i==MWModelJohnston1995){
        *ism = MWParamJohnston1995.SolarMotionID;
        *R0  = MWParamJohnston1995.R0/MWPOT_KPC;
    }
    else if(i==MWModelBatsleer1994){
        *ism = MWParamBatsleer1994.SolarMotionID;
        *R0  = MWParamBatsleer1994.R0/MWPOT_KPC;
    }
    else if(i==MWModelFamaey2003){
        *ism = MWParamFamaey2003.SolarMotionID;
        *R0  = MWParamFamaey2003.R0/MWPOT_KPC;
    }
    else if(i==MWModelAthanassoula1992||i==MWModelMaciejewski2000ModelII){
        *ism = MWParamAthanassoula1992.SolarMotionID;
        *R0  = MWParamAthanassoula1992.R0/MWPOT_KPC;
    }
    else if(ModelID==MWModelBinneyLogarithmic){
        *ism = MWParamBinneyLogarithmic.SolarMotionID;
        *R0  = MWParamBinneyLogarithmic.R0/MWPOT_KPC;
    }
    else if(ModelID==MWModelBaba2018
       ||ModelID==MWModelBaba2018UserInput
       ||ModelID==MWModelBaba2018PureDisk
       ||ModelID==MWModelBaba2018LiveDisk
       ||ModelID==MWModelBaba2018LiveThinThickDisks
       ||ModelID==MWModelBaba2018LiveThinThickDisksBulge){
        *ism = MWParamBaba2018.SolarMotionID;
        *R0  = MWParamBaba2018.R0/MWPOT_KPC;
    }
    else{
        fprintf(stderr,"MW model Error\n");
        exit(1);
    }
    //fprintf(stderr,"CHECK: R0 = %f ism = %d\n",*R0,*ism);
    return ;
}

//////////////
void InitializeMilkyWayPotential(int ModelID){

    MWModelID = ModelID;
    
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        char MWModelName[100];
        GetMilkyWayModelName(ModelID,MWModelName);
        fprintf(stderr," MWPotentialModel: %s\n",MWModelName);
        //eprintlmpi(UnitTime);
        //eprintlmpi(UnitPos);
        //eprintlmpi(UnitAcc);
        //eprintlmpi(UnitPot);
    }
    
    //if(ModelID==MWModelBaba2018||
    //   ModelID==MWModelBaba2018PureDisk||
    //   ModelID==MWModelBaba2018LiveDisk||
    //   ModelID==MWModelBaba2018LiveThinThickDisks){
    //    InitializeSMBH(ON);
    //}else{
    //    Msmbh  = 0.e0;
    //    GMsmbh = 0.e0;
    //}

    if(ModelID==MWModelFlynn1996)
        InitializeMilkyWayPotentialFlynn1996();
    else if(ModelID==MWModelPouliasis2017ModelI)
        InitializeMilkyWayPotentialPouliasis2017ModelI();
    else if(ModelID==MWModelPouliasis2017ModelII)
        InitializeMilkyWayPotentialPouliasis2017ModelII();
    else if(ModelID==MWModelIrrgang2013ModelI)
        InitializeMilkyWayPotentialIrrgang2013ModelI();
    else if(ModelID==MWModelIrrgang2013ModelII)
        InitializeMilkyWayPotentialIrrgang2013ModelII();
    else if(ModelID==MWModelIrrgang2013ModelIII)
        InitializeMilkyWayPotentialIrrgang2013ModelIII();
    else if(ModelID==MWModelBarros2016)
        InitializeMilkyWayPotentialBarros2016();
    else if(ModelID==MWModelWang2012)
        InitializeMilkyWayPotentialWang2012();
    else if(ModelID==MWModelBovy2015)
        InitializeMilkyWayPotentialBovy2015();
    else if(ModelID==MWModelWatkins2018)
        InitializeMilkyWayPotentialWatkins2018();
    else if(ModelID==MWModelDierickxLoeb2017)
        InitializeMilkyWayPotentialDierickxLoeb2017();
    else if(ModelID==MWModelJilkova2012)
        InitializeMilkyWayPotentialJilkova2012();
    else if(ModelID==MWModelJohnston1995)
        InitializeMilkyWayPotentialJohnston1995();
    else if(ModelID==MWModelBatsleer1994)
        InitializeMilkyWayPotentialBatsleer1994();
    else if(ModelID==MWModelFamaey2003)
        InitializeMilkyWayPotentialFamaey2003();
    else if(ModelID==MWModelAthanassoula1992)
        InitializeMilkyWayPotentialAthanassoula1992();
    else if(ModelID==MWModelMaciejewski2000ModelII)
        InitializeMilkyWayPotentialMaciejewskiSparke2000ModelII();
    else if(ModelID==MWModelBinneyLogarithmic){
        fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr," Call InitializeMilkyWayPotentialBinneyLogarithmic(V0,Rc,qz) directly\n");
        exit(1);
        //InitializeMilkyWayPotentialBinneyLogarithmic();
    }
    else if(ModelID==MWModelBaba2018)
        InitializeMilkyWayPotentialBaba2018();
    else if(ModelID==MWModelBaba2018PureDisk)
        InitializeMilkyWayPotentialBaba2018PureDisk();
    else if(ModelID==MWModelBaba2018LiveDisk)
        InitializeMilkyWayPotentialBaba2018LiveDisk();
    else if(ModelID==MWModelBaba2018LiveThinThickDisks)
        InitializeMilkyWayPotentialBaba2018LiveThinThickDisks();
    else if(ModelID==MWModelBaba2018LiveThinThickDisksBulge)
        InitializeMilkyWayPotentialBaba2018LiveThinThickDisksBulge();
    else if(ModelID==MWModelBaba2018UserInput){
        //InitializeMilkyWayPotentialBaba2018UserInput(MWParamInput);
        fprintf(stderr,"!!! Call InitializeMilkyWayPotentialBaba2018UserInput(MWParamInput)\n");
        exit(1);
    }
    else{
        fprintf(stderr,"Milky Way Model Error\n");
        exit(1);
    }
    
    return ; 
}


//// Density Distributions
static void UnsupportedMWModel(const char *function, int ModelID){
    fprintf(stderr,"#%s(): ERROR: Milky Way model %d is not supported here\n",function,ModelID);
    exit(1);
}

//// Baryonic components (bulges and disks) of each model
enum {
    CompBulge,
    CompThinDisk,
    CompThickDisk,
    CompGasDisk,
};
enum {
    ProfPlummer,                // M, a
    ProfHernquist,              // M, a
    ProfTruncatedPowerLaw,      // M, a, c = slope
    ProfModifiedHubble,         // M = central density, a
    ProfDwekWangBulge,          // Wang+2012 bar seen along phi = 110 deg at t = 5 Gyr
    ProfMiyamotoNagai,          // M, a, b
    ProfMiyamotoNagaiFlynn1996, // Mv, av, bv
    ProfMiyamotoNagaiBaba2018,  // Mv, av, bv
    ProfMiyamotoNagaiBarros2016,// Mv, av, bv, id
    ProfExpDiskSpherical,       // M, a = b0, b = c0
    ProfKuzminToomre,           // M, a, b = thickness (0: razor-thin)
    ProfBinneyLogarithmicDisk,  // M = V0, a = Rc, b = qz
    ProfBatsleer1994Disk,       // MWParamBatsleer1994
    ProfFamaey2003Thin,         // MWParamFamaey2003
    ProfFamaey2003Thick,        // MWParamFamaey2003
};
typedef struct {
    int kind;
    int profile;
    double M, a, b, c;
    double *Mv, *av, *bv;       // three-term Miyamoto-Nagai expansions
    int id;
} StructComponent;

#define MW_MAX_COMPONENTS (6)
#define COMP(kind,prof,M,a,b,c)  (StructComponent){kind,prof,M,a,b,c,NULL,NULL,NULL,0}
#define COMP3(kind,prof,P,sfx,id) (StructComponent){kind,prof,0.e0,0.e0,0.e0,0.e0,P.Md##sfx,P.ad##sfx,P.bd##sfx,id}

// Fills comp[] and returns the number of components, or -1 for an unknown ModelID.
static int GetBaryonicComponents(int ModelID, StructComponent comp[MW_MAX_COMPONENTS]){
    int n = 0;
    switch(ModelID){
    case MWModelFlynn1996:
        comp[n++] = COMP(CompBulge,ProfPlummer,MWParamFlynn1996.Mb,MWParamFlynn1996.Rb,0.e0,0.e0);
        comp[n++] = COMP(CompBulge,ProfPlummer,MWParamFlynn1996.Mc,MWParamFlynn1996.Rc,0.e0,0.e0);
        comp[n++] = COMP3(CompThinDisk,ProfMiyamotoNagaiFlynn1996,MWParamFlynn1996,,0);
        break;
    case MWModelPouliasis2017ModelI:
    case MWModelPouliasis2017ModelII:
        comp[n++] = COMP(CompBulge,ProfPlummer,MWParamPouliasis2017.Mb,MWParamPouliasis2017.Rb,0.e0,0.e0);
        comp[n++] = COMP(CompThinDisk,ProfMiyamotoNagai,MWParamPouliasis2017.Md_th,MWParamPouliasis2017.ad_th,MWParamPouliasis2017.bd_th,0.e0);
        comp[n++] = COMP(CompThickDisk,ProfMiyamotoNagai,MWParamPouliasis2017.Md_TH,MWParamPouliasis2017.ad_TH,MWParamPouliasis2017.bd_TH,0.e0);
        break;
    case MWModelIrrgang2013ModelI:
    case MWModelIrrgang2013ModelII:
    case MWModelIrrgang2013ModelIII:
        comp[n++] = COMP(CompBulge,ProfPlummer,MWParamIrrgang2013.Mb,MWParamIrrgang2013.Rb,0.e0,0.e0);
        comp[n++] = COMP(CompThinDisk,ProfMiyamotoNagai,MWParamIrrgang2013.Md,MWParamIrrgang2013.ad,MWParamIrrgang2013.bd,0.e0);
        break;
    case MWModelWang2012:
        comp[n++] = COMP(CompBulge,ProfDwekWangBulge,0.e0,0.e0,0.e0,0.e0);
        comp[n++] = COMP(CompThinDisk,ProfMiyamotoNagai,MWParamWang2012.Md,MWParamWang2012.ad,MWParamWang2012.bd,0.e0);
        break;
    case MWModelBovy2015:
        comp[n++] = COMP(CompBulge,ProfTruncatedPowerLaw,MWParamBovy2015.Mb,MWParamBovy2015.Rb,0.e0,MWParamBovy2015.s_b);
        comp[n++] = COMP(CompThinDisk,ProfMiyamotoNagai,MWParamBovy2015.Md,MWParamBovy2015.ad,MWParamBovy2015.bd,0.e0);
        break;
    case MWModelWatkins2018:
        comp[n++] = COMP(CompBulge,ProfHernquist,MWParamWatkins2018.Mb,MWParamWatkins2018.Rb,0.e0,0.e0);
        comp[n++] = COMP(CompBulge,ProfHernquist,MWParamWatkins2018.Mc,MWParamWatkins2018.Rc,0.e0,0.e0);
        comp[n++] = COMP(CompThinDisk,ProfMiyamotoNagai,MWParamWatkins2018.Md,MWParamWatkins2018.ad,MWParamWatkins2018.bd,0.e0);
        break;
    case MWModelDierickxLoeb2017:
        comp[n++] = COMP(CompBulge,ProfHernquist,MWParamDierickxLoeb2017.Mb,MWParamDierickxLoeb2017.Rb,0.e0,0.e0);
        comp[n++] = COMP(CompThinDisk,ProfExpDiskSpherical,MWParamDierickxLoeb2017.Md,MWParamDierickxLoeb2017.b0,MWParamDierickxLoeb2017.c0,0.e0);
        break;
    case MWModelJilkova2012:
        comp[n++] = COMP(CompBulge,ProfPlummer,MWParamJilkova2012.Mb,MWParamJilkova2012.Rb,0.e0,0.e0);
        comp[n++] = COMP(CompBulge,ProfPlummer,MWParamJilkova2012.Mc,MWParamJilkova2012.Rc,0.e0,0.e0);
        comp[n++] = COMP3(CompThinDisk,ProfMiyamotoNagaiFlynn1996,MWParamJilkova2012,,0);
        break;
    case MWModelJohnston1995:
        comp[n++] = COMP(CompBulge,ProfHernquist,MWParamJohnston1995.Mb,MWParamJohnston1995.Rb,0.e0,0.e0);
        comp[n++] = COMP(CompThinDisk,ProfMiyamotoNagai,MWParamJohnston1995.Md,MWParamJohnston1995.ad,MWParamJohnston1995.bd,0.e0);
        break;
    case MWModelBatsleer1994:   // two-component Stackel model: disk + halo
        comp[n++] = COMP(CompThinDisk,ProfBatsleer1994Disk,0.e0,0.e0,0.e0,0.e0);
        break;
    case MWModelFamaey2003:     // three-component Stackel model: thin + thick disks + halo
        comp[n++] = COMP(CompThinDisk,ProfFamaey2003Thin,0.e0,0.e0,0.e0,0.e0);
        comp[n++] = COMP(CompThickDisk,ProfFamaey2003Thick,0.e0,0.e0,0.e0,0.e0);
        break;
    case MWModelAthanassoula1992:
    case MWModelMaciejewski2000ModelII:
        comp[n++] = COMP(CompBulge,ProfModifiedHubble,MWParamAthanassoula1992.rhob,MWParamAthanassoula1992.Rb,0.e0,0.e0);
        comp[n++] = COMP(CompThinDisk,ProfKuzminToomre,MWParamAthanassoula1992.Md,MWParamAthanassoula1992.Rd,MWParamAthanassoula1992.Zd,0.e0);
        break;
    case MWModelBinneyLogarithmic:
        comp[n++] = COMP(CompThinDisk,ProfBinneyLogarithmicDisk,MWParamBinneyLogarithmic.V0,MWParamBinneyLogarithmic.Rc,MWParamBinneyLogarithmic.qz,0.e0);
        break;
    case MWModelBaba2018:
    case MWModelBaba2018UserInput:
    case MWModelBaba2018PureDisk:
    case MWModelBaba2018LiveDisk:
    case MWModelBaba2018LiveThinThickDisks:
    case MWModelBaba2018LiveThinThickDisksBulge:
        comp[n++] = COMP(CompBulge,ProfHernquist,MWParamBaba2018.Mb,MWParamBaba2018.Rb,0.e0,0.e0);
        comp[n++] = COMP3(CompThinDisk,ProfMiyamotoNagaiBaba2018,MWParamBaba2018,,0);
        comp[n++] = COMP3(CompThickDisk,ProfMiyamotoNagaiBaba2018,MWParamBaba2018,_TH,0);
        comp[n++] = (StructComponent){CompGasDisk,ProfMiyamotoNagaiBaba2018,0.e0,0.e0,0.e0,0.e0,
                                      MWParamBaba2018.Mg,MWParamBaba2018.ag,MWParamBaba2018.bg,0};
        break;
    case MWModelBarros2016:
        comp[n++] = COMP(CompBulge,ProfHernquist,MWParamBarros2016.Mb,MWParamBarros2016.Rb,0.e0,0.e0);
        comp[n++] = COMP3(CompThinDisk,ProfMiyamotoNagaiBarros2016,MWParamBarros2016,_thin,MWParamBarros2016.MNid_th);
        comp[n++] = COMP3(CompThickDisk,ProfMiyamotoNagaiBarros2016,MWParamBarros2016,_thick,MWParamBarros2016.MNid_TH);
        comp[n++] = COMP3(CompGasDisk,ProfMiyamotoNagaiBarros2016,MWParamBarros2016,_HI,MWParamBarros2016.MNid_HI);
        comp[n++] = COMP3(CompGasDisk,ProfMiyamotoNagaiBarros2016,MWParamBarros2016,_H2,MWParamBarros2016.MNid_H2);
        break;
    default:
        return -1;
    }
    return n;
}
#undef COMP
#undef COMP3

static double ComponentForceR(const StructComponent *c, double R, double z){
    switch(c->profile){
    case ProfPlummer:                   return ForceRPlummer(R,z,c->M,c->a);
    case ProfHernquist:                 return ForceRHernquist(R,z,c->M,c->a);
    case ProfTruncatedPowerLaw:         return ForceRTruncatedPowerLaw(R,z,c->M,c->a,c->c);
    case ProfModifiedHubble:            return ForceRModifiedHubble(R,z,c->M,c->a);
    case ProfDwekWangBulge:{
        double Pot, a_r, a_phi, a_theta;
        PotAccDwekWangBar(5.0*MWPOT_GYR,R,(90+20)*DegToRad,z,&Pot,&a_r,&a_phi,&a_theta);
        return a_r;
    }
    case ProfMiyamotoNagai:             return ForceRMiyamotoNagai1(R,z,c->M,c->a,c->b);
    case ProfMiyamotoNagaiFlynn1996:    return ForceRMiyamotoNagaiFlynn1996(R,z,c->Mv,c->av,c->bv);
    case ProfMiyamotoNagaiBaba2018:     return ForceRMiyamotoNagaiBaba2018(R,z,c->Mv,c->av,c->bv);
    case ProfMiyamotoNagaiBarros2016:   return ForceRMiyamotoNagaiBarros2016(R,z,c->Mv,c->av,c->bv,c->id);
    case ProfExpDiskSpherical:          return ForceRExpDiskSpherical(R,z,c->M,c->a,c->b);
    case ProfKuzminToomre:              // as ForceRAthanassoula1992()
        return (c->b==0.e0) ? ForceRKuzminToomreDisk(R,z,c->M,c->a) : ForceRKuzminToomreDisk3D(R,z,c->M,c->a,c->b);
    case ProfBinneyLogarithmicDisk:     return ForceRBinneyLogarithmicDisk(R,z,c->M,c->a,c->b);
    case ProfBatsleer1994Disk:
        return ForceRBatsleerDejonghe1994Disk(R,z,MWParamBatsleer1994.aD,MWParamBatsleer1994.cD,
                                              MWParamBatsleer1994.aH,MWParamBatsleer1994.cH,
                                              MWParamBatsleer1994.fdisk,MWParamBatsleer1994.Mt);
    case ProfFamaey2003Thin:
        return ForceRFamaeyDejonghe2003Thin(R,z,MWParamFamaey2003.Mt,MWParamFamaey2003.thin,MWParamFamaey2003.thick,MWParamFamaey2003.halo);
    case ProfFamaey2003Thick:
        return ForceRFamaeyDejonghe2003Thick(R,z,MWParamFamaey2003.Mt,MWParamFamaey2003.thin,MWParamFamaey2003.thick,MWParamFamaey2003.halo);
    }
    return NAN;
}

// Density of a disk component; NAN when the profile has no density implemented here.
static double ComponentDensity(const StructComponent *c, double R, double z){
    switch(c->profile){
    case ProfMiyamotoNagai:             return RhoMiyamotoNagai1(R,z,c->M,c->a,c->b);
    case ProfMiyamotoNagaiFlynn1996:    return RhoMiyamotoNagaiFlynn1996(R,z,c->Mv,c->av,c->bv);
    case ProfMiyamotoNagaiBaba2018:     return RhoMiyamotoNagaiBaba2018(R,z,c->Mv,c->av,c->bv);
    case ProfMiyamotoNagaiBarros2016:   return RhoMiyamotoNagaiBarros2016(R,z,c->Mv,c->av,c->bv,c->id);
    }
    return NAN;
}

static bool IsDisk(const StructComponent *c){
    return c->kind==CompThinDisk||c->kind==CompThickDisk||c->kind==CompGasDisk;
}

// Circular velocity at z = 0 of the components accepted by select(); NaN for an unknown model.
static double CircularVelocityComponents(double R, int ModelID, bool (*select)(const StructComponent *c)){
    StructComponent comp[MW_MAX_COMPONENTS] = {{0}};
    int n = GetBaryonicComponents(ModelID,comp);
    if(n<0) return sqrt(-1.0);
    double Vc2 = 0.e0;
    for(int i=0;i<n;i++)
        if(select(&comp[i]))
            Vc2 += -R*ComponentForceR(&comp[i],R,0.e0);
    return sqrt(Vc2);
}
static bool IsBulge(const StructComponent *c){     return c->kind==CompBulge; }
static bool IsThinDisk(const StructComponent *c){  return c->kind==CompThinDisk; }
static bool IsThickDisk(const StructComponent *c){ return c->kind==CompThickDisk; }

double DiskDensityMidPlane(double R, int ModelID){
    // all disk components (stars and gas)
    StructComponent comp[MW_MAX_COMPONENTS] = {{0}};
    int n = GetBaryonicComponents(ModelID,comp);
    if(n<0) UnsupportedMWModel(__func__,ModelID);
    double rho = 0.e0;
    for(int i=0;i<n;i++){
        if(!IsDisk(&comp[i])) continue;
        double rho_i = ComponentDensity(&comp[i],R,0.e0);
        if(isnan(rho_i)) UnsupportedMWModel(__func__,ModelID);
        rho += rho_i;
    }
    return rho;
}

double DiskSurfaceDensity(double R, int ModelID){
    // approximate formula: Sigma ~ 2 b rho(R, z=0) for each Miyamoto-Nagai disk
    StructComponent comp[MW_MAX_COMPONENTS] = {{0}};
    int n = GetBaryonicComponents(ModelID,comp);
    if(n<0) UnsupportedMWModel(__func__,ModelID);
    double sig = 0.e0;
    for(int i=0;i<n;i++){
        if(!IsDisk(&comp[i])) continue;
        if(comp[i].profile==ProfMiyamotoNagai)
            sig += comp[i].b*ComponentDensity(&comp[i],R,0.e0);
        else if(comp[i].profile==ProfMiyamotoNagaiBaba2018)
            sig += comp[i].bv[0]*ComponentDensity(&comp[i],R,0.e0);
        else
            UnsupportedMWModel(__func__,ModelID);
    }
    return 2.0*MAX(0.0,sig);
}

double GetDiskMass(int ModelID){
    if(ModelID==MWModelIrrgang2013ModelIII){
        return MWParamIrrgang2013.Md;
    }else if(ModelID==MWModelBaba2018){
        return MWParamBaba2018.Md[0]+MWParamBaba2018.Md[1]+MWParamBaba2018.Md[2];
    }else if(ModelID==MWModelBovy2015){
        return MWParamBovy2015.Md;
    }else{
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        exit(1);
    }
}

double GetBulgeMass(int ModelID){
    if(ModelID==MWModelIrrgang2013ModelIII){
        return MWParamIrrgang2013.Mb;
    }else if(ModelID==MWModelBaba2018){
        return MWParamBaba2018.Mb;
    }else if(ModelID==MWModelBovy2015){
        return MWParamBovy2015.Mb;
    }else{
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        exit(1);
    }
}

void SetBulgeMass(double factor, int ModelID){
    if(ModelID==MWModelIrrgang2013ModelIII){
        MWParamIrrgang2013.Mb *= factor;
        if(MPIGetMyID() == MPI_ROOT_RANK)
            fprintf(stderr,"MWParamIrrgang2013.Mb = %eMsun\n",MWParamIrrgang2013.Mb/MWPOT_MSUN);
    }else if(ModelID==MWModelBaba2018){
        MWParamBaba2018.Mb  *= factor;
        if(MPIGetMyID() == MPI_ROOT_RANK)
            fprintf(stderr,"MWParamBaba2018.Mb = %eMsun\n",MWParamBaba2018.Mb/MWPOT_MSUN);
    }else if(ModelID==MWModelBovy2015){
        MWParamBovy2015.Mb  *= factor;
    }else{
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        exit(1);
    }
    RefreshSpiralCircularVelocityTables(ModelID);
}
void SetBulgeRadius(double factor, int ModelID){
    if(ModelID==MWModelIrrgang2013ModelIII){
        MWParamIrrgang2013.Rb *= factor;
    }else if(ModelID==MWModelBaba2018){
        MWParamBaba2018.Rb  *= factor;
        if(MPIGetMyID() == MPI_ROOT_RANK)
            fprintf(stderr,"MWParamBaba2018.Rb = %fkpc\n",MWParamBaba2018.Rb/MWPOT_KPC);
    }else if(ModelID==MWModelBovy2015){
        MWParamBovy2015.Rb  *= factor;
    }else{
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        exit(1);
    }
    RefreshSpiralCircularVelocityTables(ModelID);
}


//// Model dispatch
// Axisymmetric (R, z) functions of each Milky Way model; NULL for an unknown ModelID.
typedef struct {
    double (*Density)(double R, double z);
    double (*Pot)(double R, double z);
    double (*ForceR)(double R, double z);
    double (*ForceZ)(double R, double z);
    void (*PotForce)(double R, double z, double *pot, double *fR, double *fZ);
} StructMWModelFunctions;

#define MW_MODEL_FUNCTIONS(name) {Density##name, Pot##name, ForceR##name, ForceZ##name, NULL}

static const StructMWModelFunctions *GetMWModelFunctions(int ModelID){
    static const StructMWModelFunctions Flynn1996          = MW_MODEL_FUNCTIONS(Flynn1996);
    static const StructMWModelFunctions Irrgang2013ModelI  = MW_MODEL_FUNCTIONS(Irrgang2013ModelI);
    static const StructMWModelFunctions Irrgang2013ModelII = MW_MODEL_FUNCTIONS(Irrgang2013ModelII);
    static const StructMWModelFunctions Irrgang2013ModelIII= MW_MODEL_FUNCTIONS(Irrgang2013ModelIII);
    static const StructMWModelFunctions Pouliasis2017      = MW_MODEL_FUNCTIONS(Pouliasis2017);
    static const StructMWModelFunctions Barros2016         = MW_MODEL_FUNCTIONS(Barros2016);
    static const StructMWModelFunctions Wang2012           = MW_MODEL_FUNCTIONS(Wang2012);
    static const StructMWModelFunctions Bovy2015           = {
        DensityBovy2015, PotBovy2015, ForceRBovy2015, ForceZBovy2015, PotForceBovy2015
    };
    static const StructMWModelFunctions Watkins2018        = MW_MODEL_FUNCTIONS(Watkins2018);
    static const StructMWModelFunctions DierickxLoeb2017   = MW_MODEL_FUNCTIONS(DierickxLoeb2017);
    static const StructMWModelFunctions Jilkova2012        = MW_MODEL_FUNCTIONS(Jilkova2012);
    static const StructMWModelFunctions Johnston1995       = MW_MODEL_FUNCTIONS(Johnston1995);
    static const StructMWModelFunctions Batsleer1994       = {
        DensityBatsleer1994, PotBatsleer1994, ForceRBatsleer1994, ForceZBatsleer1994, PotForceBatsleer1994
    };
    static const StructMWModelFunctions Famaey2003         = MW_MODEL_FUNCTIONS(Famaey2003);
    static const StructMWModelFunctions Athanassoula1992   = MW_MODEL_FUNCTIONS(Athanassoula1992);
    static const StructMWModelFunctions BinneyLogarithmic  = MW_MODEL_FUNCTIONS(BinneyLogarithmic);
    static const StructMWModelFunctions Baba2018           = MW_MODEL_FUNCTIONS(Baba2018);

    switch(ModelID){
    case MWModelFlynn1996:              return &Flynn1996;
    case MWModelIrrgang2013ModelI:      return &Irrgang2013ModelI;
    case MWModelIrrgang2013ModelII:     return &Irrgang2013ModelII;
    case MWModelIrrgang2013ModelIII:    return &Irrgang2013ModelIII;
    case MWModelPouliasis2017ModelI:
    case MWModelPouliasis2017ModelII:   return &Pouliasis2017;
    case MWModelBarros2016:             return &Barros2016;
    case MWModelWang2012:               return &Wang2012;
    case MWModelBovy2015:               return &Bovy2015;
    case MWModelWatkins2018:            return &Watkins2018;
    case MWModelDierickxLoeb2017:       return &DierickxLoeb2017;
    case MWModelJilkova2012:            return &Jilkova2012;
    case MWModelJohnston1995:           return &Johnston1995;
    case MWModelBatsleer1994:           return &Batsleer1994;
    case MWModelFamaey2003:             return &Famaey2003;
    case MWModelAthanassoula1992:
    case MWModelMaciejewski2000ModelII: return &Athanassoula1992;
    case MWModelBinneyLogarithmic:      return &BinneyLogarithmic;
    case MWModelBaba2018:
    case MWModelBaba2018UserInput:
    case MWModelBaba2018PureDisk:
    case MWModelBaba2018LiveDisk:
    case MWModelBaba2018LiveThinThickDisks:
    case MWModelBaba2018LiveThinThickDisksBulge:
                                        return &Baba2018;
    default:                            return NULL;
    }
}
#undef MW_MODEL_FUNCTIONS

static const StructMWModelFunctions *RequireMWModelFunctions(const char *function, int ModelID){
    const StructMWModelFunctions *model = GetMWModelFunctions(ModelID);
    if(model==NULL) UnsupportedMWModel(function,ModelID);
    return model;
}

// Spherical dark halo of each model.
enum {
    HaloNone,
    HaloLogarithmic,    // amp = Vh, rs = Rh
    HaloAM1986,         // amp = Mh, rs = Rh
    HaloWE1999,         // amp = Mh, rs = Rh
    HaloNFW_Rs,         // amp = Mh, rs = Rh
    HaloNFW,            // amp = Mvir, rs = Rvir, c = concentration
    HaloHernquist,      // amp = Mh, rs = Rh
};

typedef struct {
    int profile;
    double amp;
    double rs;
    double c;
} StructHaloProfile;

static StructHaloProfile GetHaloProfile(int ModelID){
    switch(ModelID){
    case MWModelFlynn1996:
        return (StructHaloProfile){HaloLogarithmic,MWParamFlynn1996.Vh,MWParamFlynn1996.Rh,0.e0};
    case MWModelIrrgang2013ModelI:
        return (StructHaloProfile){HaloAM1986,MWParamIrrgang2013.Mh,MWParamIrrgang2013.Rh,0.e0};
    case MWModelIrrgang2013ModelII:
        return (StructHaloProfile){HaloWE1999,MWParamIrrgang2013.Mh,MWParamIrrgang2013.Rh,0.e0};
    case MWModelIrrgang2013ModelIII:
        return (StructHaloProfile){HaloNFW_Rs,MWParamIrrgang2013.Mh,MWParamIrrgang2013.Rh,0.e0};
    case MWModelPouliasis2017ModelI:
    case MWModelPouliasis2017ModelII:
        return (StructHaloProfile){HaloAM1986,MWParamPouliasis2017.Mh,MWParamPouliasis2017.Rh,0.e0};
    case MWModelBarros2016:
        return (StructHaloProfile){HaloLogarithmic,MWParamBarros2016.Vh,MWParamBarros2016.Rh,0.e0};
    case MWModelWang2012:
        return (StructHaloProfile){HaloLogarithmic,MWParamWang2012.Vh,MWParamWang2012.Rh,0.e0};
    case MWModelBovy2015:   // Rh is the scale radius
        return (StructHaloProfile){HaloNFW,MWParamBovy2015.Mh,MWParamBovy2015.Rh*MWParamBovy2015.Cnfw,MWParamBovy2015.Cnfw};
    case MWModelWatkins2018:
        return (StructHaloProfile){HaloNFW,MWParamWatkins2018.Mh,MWParamWatkins2018.Rh*MWParamWatkins2018.Cnfw,MWParamWatkins2018.Cnfw};
    case MWModelDierickxLoeb2017:
        return (StructHaloProfile){HaloHernquist,MWParamDierickxLoeb2017.Mh,MWParamDierickxLoeb2017.Rh,0.e0};
    case MWModelJilkova2012:
        return (StructHaloProfile){HaloLogarithmic,MWParamJilkova2012.Vh,MWParamJilkova2012.Rh,0.e0};
    case MWModelJohnston1995:
        return (StructHaloProfile){HaloLogarithmic,MWParamJohnston1995.Vh,MWParamJohnston1995.Rh,0.e0};
    case MWModelBaba2018:   // Rh is the virial radius
    case MWModelBaba2018UserInput:
    case MWModelBaba2018PureDisk:
    case MWModelBaba2018LiveDisk:
    case MWModelBaba2018LiveThinThickDisks:
    case MWModelBaba2018LiveThinThickDisksBulge:
        return (StructHaloProfile){HaloNFW,MWParamBaba2018.Mh,MWParamBaba2018.Rh,MWParamBaba2018.Cnfw};
    default:
        return (StructHaloProfile){HaloNone,0.e0,0.e0,0.e0};
    }
}

static double HaloDensity(StructHaloProfile h, double r){
    switch(h.profile){
    case HaloLogarithmic: return RhoLogarithmic(r,h.amp,h.rs);
    case HaloAM1986:      return RhoAM1986(r,h.amp,h.rs);
    case HaloWE1999:      return RhoWE1999(r,h.amp,h.rs);
    case HaloNFW_Rs:      return RhoNFW_Rs(r,h.amp,h.rs);
    case HaloNFW:         return RhoNFW(r,h.amp,h.rs,h.c);
    case HaloHernquist:   return RhoHernquist(r,h.amp,h.rs);
    default:              return 0.e0;
    }
}
static double HaloPotential(StructHaloProfile h, double r){
    switch(h.profile){
    case HaloLogarithmic: return PotLogarithmic(r,h.amp,h.rs);
    case HaloAM1986:      return PotAM1986(r,h.amp,h.rs);
    case HaloWE1999:      return PotWE1999(r,h.amp,h.rs);
    case HaloNFW_Rs:      return PotNFW_Rs(r,h.amp,h.rs);
    case HaloNFW:         return PotNFW(r,h.amp,h.rs,h.c);
    case HaloHernquist:   return PotHernquist(r,h.amp,h.rs);
    default:              return NAN;
    }
}
static double HaloForceR(StructHaloProfile h, double R, double z){
    switch(h.profile){
    case HaloLogarithmic: return ForceRLogarithmic(R,z,h.amp,h.rs);
    case HaloAM1986:      return ForceRAM1986(R,z,h.amp,h.rs);
    case HaloWE1999:      return ForceRWE1999(R,z,h.amp,h.rs);
    case HaloNFW_Rs:      return ForceRNFW_Rs(R,z,h.amp,h.rs);
    case HaloNFW:         return ForceRNFW(R,z,h.amp,h.rs,h.c);
    case HaloHernquist:   return ForceRHernquist(R,z,h.amp,h.rs);
    default:              return NAN;
    }
}
static double HaloForceZ(StructHaloProfile h, double R, double z){
    switch(h.profile){
    case HaloLogarithmic: return ForceZLogarithmic(R,z,h.amp,h.rs);
    case HaloAM1986:      return ForceZAM1986(R,z,h.amp,h.rs);
    case HaloWE1999:      return ForceZWE1999(R,z,h.amp,h.rs);
    case HaloNFW_Rs:      return ForceZNFW_Rs(R,z,h.amp,h.rs);
    case HaloNFW:         return ForceZNFW(R,z,h.amp,h.rs,h.c);
    case HaloHernquist:   return ForceZHernquist(R,z,h.amp,h.rs);
    default:              return NAN;
    }
}
static StructHaloProfile RequireHaloProfile(const char *function, int ModelID){
    StructHaloProfile h = GetHaloProfile(ModelID);
    if(h.profile==HaloNone) UnsupportedMWModel(function,ModelID);
    return h;
}

double DensityTotal(double R, double z, int ModelID){
    return RequireMWModelFunctions(__func__,ModelID)->Density(R,z);
}

double Density2DTotal(double t, double R, double phi, double z, int ModelID, int *SpiralID, int *BarID){
    //double t = 3.0*MWPOT_GYR;
    if(R==0.e0) phi = 0.e0;
    if(ModelID==MWModelWang2012){
        double rho_tot = Density2DWang2012(t,R,phi,z);
        double rho_sp  = DensitySpiralTotal(t,R,phi,z,SpiralID);
        return rho_tot + rho_sp;
    }else{
        double rho_sym = DensityTotal(R,z,ModelID);
        double rho_sp  = DensitySpiralTotal(t,R,phi,z,SpiralID);
        double rho_bar = DensityBarTotal(t,R,phi,z,BarID);
        return rho_sym + rho_bar + rho_sp;
    }
}

double Density2DBaryon(double t, double R, double phi, double z, int ModelID, int *SpiralID, int *BarID){
    if(R==0.e0) phi = 0.e0;
    double rho_dm = DensityHalo(R,z,ModelID); 
    if(ModelID==MWModelWang2012){
        double rho_tot = Density2DWang2012(t,R,phi,z);
        double rho_sp  = DensitySpiralTotal(t,R,phi,z,SpiralID);
        return MAX(0.e0,rho_tot + rho_sp - rho_dm);
    }else{
        double rho_sym = DensityTotal(R,z,ModelID);
        double rho_sp  = DensitySpiralTotal(t,R,phi,z,SpiralID);
        double rho_bar = DensityBarTotal(t,R,phi,z,BarID);
        return MAX(0.e0,rho_sym + rho_bar + rho_sp - rho_dm);
    }

}

double Density2DBarSpiral(double t, double R, double phi, double z, int *SpiralID, int *BarID){
    if(R==0.e0) phi = 0.e0;
    double rho_sp  = DensitySpiralTotal(t,R,phi,z,SpiralID);
    double rho_bar = DensityBarTotal(t,R,phi,z,BarID);
    return rho_bar + rho_sp;
}


double DensityHalo(double R, double z, int ModelID){
    // models without a separate halo component have zero halo density
    return HaloDensity(GetHaloProfile(ModelID),sqrt(SQ(R)+SQ(z)));
}

//// Halo 1D Velocity Dispersion
double SigvPowerLaw(double r, double Mh, double Rs){
    // eq.(2) Dehnen et al. 2006 for a power-law rho & Vcir case
    // alpha = 0 (flat CR), beta = 0 (isotropic) 
    // FIXME: Vcir is not computed from (r, Mh, Rs) yet; returns NaN.
    double Vcir = NAN;
    return 0.53*Vcir; // for gamma = 3.5
}
double SigvHalo(double r, int ModelID){
    switch(ModelID){
    case MWModelBaba2018:
    case MWModelBaba2018UserInput:
    case MWModelBaba2018PureDisk:
    case MWModelBaba2018LiveDisk:
    case MWModelBaba2018LiveThinThickDisks:
    case MWModelBaba2018LiveThinThickDisksBulge:{
        // FIXME: uses its own NFW parameters instead of MWParamBaba2018
        //// Baba 2018
        //double Mvir = MWParamBaba2018.Mh;
        ////double Cnfw = 12.5;
        //double Cnfw = 11.5;
        //double Rvir = MWParamBaba2018.Rh*MWParamBaba2018.Cnfw/Cnfw;
        ////double Cnfw = 11.7;
        ////double Rvir = MWParamBaba2018.Rh;
        //return SigvNFW(r,Mvir,Rvir,Cnfw);
        double Mvir = 1.2e+12*MWPOT_MSUN;
        double Rs   = 15.62*MWPOT_KPC;    // Rs
        double Cnfw = 13.7;
        double Rvir = Rs*Cnfw;
        return SigvNFW(r,Mvir,Rvir,Cnfw);
    }
    case MWModelBovy2015:
    case MWModelWatkins2018:
    case MWModelDierickxLoeb2017:{
        StructHaloProfile h = GetHaloProfile(ModelID);
        if(h.profile==HaloNFW)       return SigvNFW(r,h.amp,h.rs,h.c);
        if(h.profile==HaloHernquist) return SigvHernquist(r,h.amp,h.rs);
        break;
    }
    }
    UnsupportedMWModel(__func__,ModelID);
    return 0.e0;
}

static void CartesianForcePotential(double t, double pos[], double acc[], double *pot, int model,
                                    int *SpiralID, int *BarID){
    double x = pos[0], y = pos[1], z = pos[2];
    double R = hypot(x,y);
    double phi = 0.e0;
    if(R!=0.e0 && (model==MWModelWang2012 || (SpiralID && BarID))){
        phi = atan2(y,x);
        if(phi<0.e0) phi += 2.*PI;
    }

    double a_R, a_phi, a_z;
    if(model==MWModelWang2012){
        // Wang et al. (2012) carries its own bar; only spiral arms are added,
        // consistently with Potential2DTotal().
        PotAccDwekWangBar(t,R,phi,z,pot,&a_R,&a_phi,&a_z);
        if(R!=0.e0) a_R += ForceRWang2012(R,z);
        if(z!=0.e0) a_z += ForceZWang2012(R,z);
        *pot += PotAxisymmetricWang2012(R,z);
        if(SpiralID){
            int no_bars[GetNumberOfBars()];
            for(int ib=0; ib<GetNumberOfBars(); ib++)
                no_bars[ib] = NoBarModel;
            double p, fR, fA, fZ;
            ForcesTotalSpiralBar(t,R,phi,z,SpiralID,no_bars,&p,&fR,&fA,&fZ);
            a_R += fR;
            a_phi += fA;
            a_z += fZ;
            *pot += p;
        }
    }else{
        const StructMWModelFunctions *functions = RequireMWModelFunctions(__func__,model);
        bool on_axis = R==0.e0;
        bool zero_vertical_force = z==0.e0 || SQ(R)+SQ(z)==0.e0;
        if(functions->PotForce){
            functions->PotForce(R,z,pot,&a_R,&a_z);
        }else{
            a_R = on_axis ? 0.e0 : functions->ForceR(R,z);
            a_z = zero_vertical_force ? 0.e0 : functions->ForceZ(R,z);
            *pot = functions->Pot(R,z);
        }
        a_R = on_axis ? 0.e0 : MIN(0.e0,a_R);
        if(zero_vertical_force) a_z = 0.e0;
        a_phi = 0.e0;
        if(SpiralID && BarID){
            // On the rotation axis only the vertical component is defined; the
            // in-plane components of the even-m perturbations vanish there.
            double p, fR, fA, fZ;
            ForcesTotalSpiralBar(t,R,phi,z,SpiralID,BarID,&p,&fR,&fA,&fZ);
            if(R!=0.e0){
                a_R += fR;
                a_phi += fA;
            }
            a_z += fZ;
            *pot += p;
        }
    }

    acc[0] = 0.e0;
    acc[1] = 0.e0;
    acc[2] = a_z;
    if(R!=0.e0){
        double cos_phi = x/R, sin_phi = y/R;
        acc[0] = a_R*cos_phi - a_phi*sin_phi;
        acc[1] = a_R*sin_phi + a_phi*cos_phi;
    }
}

void GravitationalForcePotentialTotal(double t, double pos[], double acc[], double *pot, int MWModelID){
    CartesianForcePotential(t,pos,acc,pot,MWModelID,NULL,NULL);
}

void GravitationalForcePotentialTotalBarSpiral(double t, double pos[], double acc[], double *pot, int MWModelID, int *SpiralID, int *BarID){
    CartesianForcePotential(t,pos,acc,pot,MWModelID,SpiralID,BarID);
}

//// Gravitational Potential 
double PotentialTotal(double R, double z, int MWModelID){
    return RequireMWModelFunctions(__func__,MWModelID)->Pot(R,z);
}

double Potential2DTotal(double t, double R, double phi, double z, int ModelID, int *SpiralID, int *BarID){
    if(R==0.e0) phi = 0.e0;
    if(ModelID==MWModelWang2012){
        double pot_tot = Pot2DWang2012(t,R,phi,z);
        double pot_sp  = PotSpiralTotal(t,R,phi,z,SpiralID);
        return pot_tot + pot_sp;
    }else{
        double pot_sym = PotentialTotal(R,z,ModelID);
        double pot_sp  = PotSpiralTotal(t,R,phi,z,SpiralID);
        double pot_bar = PotBarTotal(t,R,phi,z,BarID);
        return pot_sym + pot_bar + pot_sp;
    }
}

double Potential2DBaryon(double t, double R, double phi, double z, int ModelID, int *SpiralID, int *BarID){
    if(R==0.e0) phi = 0.e0;
    double pot_dm = PotentialHalo(R,z,ModelID); 
    if(ModelID==MWModelWang2012){
        double pot_tot = Pot2DWang2012(t,R,phi,z);
        double pot_sp  = PotSpiralTotal(t,R,phi,z,SpiralID);
        return pot_tot + pot_sp - pot_dm;
    }else{
        double pot_sym = PotentialTotal(R,z,ModelID);
        double pot_sp  = PotSpiralTotal(t,R,phi,z,SpiralID);
        double pot_bar = PotBarTotal(t,R,phi,z,BarID);
        return pot_sym + pot_bar + pot_sp - pot_dm;
    }
}

double PotentialHalo(double R, double z, int MWModelID){
    return HaloPotential(RequireHaloProfile(__func__,MWModelID),sqrt(SQ(R)+SQ(z)));
}

//// Gravitational Forces
double ForceRTotal(double R, double z, int MWModelID){
    const StructMWModelFunctions *model = RequireMWModelFunctions(__func__,MWModelID);
    if(R==0.e0)                         return 0.e0;
    return MIN(0.e0,model->ForceR(R,z));
}
double ForceATotal(double R, double z, int MWModelID){
    return 0.e0;
    //int i = MWModelID;
    //double fA_0 = 0.e0;
    //return fA_0;
}
double ForceZTotal(double R, double z, int MWModelID){
    const StructMWModelFunctions *model = RequireMWModelFunctions(__func__,MWModelID);
    if(z==0.e0||SQ(R)+SQ(z)==0.e0)      return 0.e0;
    return model->ForceZ(R,z);
}

double ForceR2DBaryon(double t, double R, double phi, double z, int ModelID, int *SpiralID, int *BarID){
    if(R==0.e0) phi = 0.e0;
    double aR_dm = ForceRHalo(R,z,ModelID);
    if(ModelID==MWModelWang2012){
        double a_R = 0.e0, a_phi = 0.e0, a_z = 0.e0, pot_g = 0.e0;
        PotAccDwekWangBar(t,R,phi,z,&pot_g,&a_R,&a_phi,&a_z);
        double aR_tot = a_R;
        double aR_sp  = 0; //PotSpiral(t,R,phi,z,SpiralID);
        return aR_tot + aR_sp - aR_dm;
    }else{
        double aR_sym = ForceRTotal(R,z,ModelID);
        double aR_sp  = 0; //PotSpiral(t,R,phi,z,SpiralID);
        double aR_bar = 0; //PotBar(t,R,phi,z,BarID);
        return aR_sym + aR_bar + aR_sp - aR_dm;
    }
}
double ForceA2DBaryon(double t, double R, double phi, double z, int ModelID, int *SpiralID, int *BarID){
    return 0.e0;
}
double ForceZ2DBaryon(double t, double R, double phi, double z, int ModelID, int *SpiralID, int *BarID){
    if(R==0.e0) phi = 0.e0;
    double aZ_dm = ForceZHalo(R,z,ModelID);
    if(ModelID==MWModelWang2012){
        double a_R = 0.e0, a_phi = 0.e0, a_z = 0.e0, pot_g = 0.e0;
        PotAccDwekWangBar(t,R,phi,z,&pot_g,&a_R,&a_phi,&a_z);
        double aZ_tot = a_z;
        double aZ_sp  = 0; //PotSpiral(t,R,phi,z,SpiralID);
        return aZ_tot + aZ_sp - aZ_dm;
    }else{
        double aZ_sym = ForceZTotal(R,z,ModelID);
        double aZ_sp  = 0; //PotSpiral(t,R,phi,z,SpiralID);
        double aZ_bar = 0; //PotBar(t,R,phi,z,BarID);
        return aZ_sym + aZ_bar + aZ_sp - aZ_dm;
    }
}

double ForceRHalo(double R, double z, int MWModelID){
    return HaloForceR(RequireHaloProfile(__func__,MWModelID),R,z);
}
double ForceAHalo(double R, double z, int MWModelID){
    return 0.e0;
}
double ForceZHalo(double R, double z, int MWModelID){
    return HaloForceZ(RequireHaloProfile(__func__,MWModelID),R,z);
}


///////
void GetLindbladResonanceRadii(double Wp, double Rres[], double Lres[], int MWModelID){

//#define OUTPUT_RESONACE
    //fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);

    Wp = fabs(Wp);
#ifdef OUTPUT_RESONACE
    fprintf(stderr,"  --> Wp = %f\n",Wp*MWPOT_KPC/MWPOT_KMS);
#endif
    Rres[0] = Rres[1] = Rres[2] = 0.e0;
    Lres[0] = Lres[1] = Lres[2] = 0.e0;
    if(Wp==0.e0)    return ;

    double Rmin = 0.01*MWPOT_KPC;
    double Rmax = 30.*MWPOT_KPC;
    double dRad = Rmin;
    double Riuhr = 0., Liuhr = 0.;
    double Rouhr = 0., Louhr = 0.;
    double r_res = 0., l_res = 0.;
    int nR = 1+(Rmax-Rmin)/dRad;
    for(int ir=0;ir<nR;ir++){
        double R     = Rmin + ir*dRad;
        double Omg_l = fabs(RotationalFrequency(R-0.5*dRad,MWModelID));
        double Omg_u = fabs(RotationalFrequency(R+0.5*dRad,MWModelID));
        double kap_l = fabs(EpicyclicFrequency(R-0.5*dRad,MWModelID));
        double kap_u = fabs(EpicyclicFrequency(R+0.5*dRad,MWModelID));
        if(Wp<=Omg_l-kap_l/2.&&Wp>Omg_u-kap_u/2.){
            Rres[0] = R;
            Lres[0] = R*R*0.5*(Omg_l+Omg_u);
#ifdef OUTPUT_RESONACE
            fprintf(stderr,"   ILR: Rres = %f Lres = %f\n",Rres[0]/MWPOT_KPC,Lres[0]/MWPOT_KMS/MWPOT_KPC);
#endif
        }
        if(Wp<=Omg_l-kap_l/4.&&Wp>Omg_u-kap_u/4.){
            Riuhr = R;
            Liuhr = R*R*0.5*(Omg_l+Omg_u);
#ifdef OUTPUT_RESONACE
            fprintf(stderr,"   i 1/4: Rres = %f Lres = %f\n",Riuhr/MWPOT_KPC,Liuhr/MWPOT_KMS/MWPOT_KPC);
#endif
        }
        if(Wp<=Omg_l-kap_l/6.&&Wp>Omg_u-kap_u/6.){
            Riuhr = R;
            Liuhr = R*R*0.5*(Omg_l+Omg_u);
#ifdef OUTPUT_RESONACE
            fprintf(stderr,"   i 1/6: Rres = %f Lres = %f\n",Riuhr/MWPOT_KPC,Liuhr/MWPOT_KMS/MWPOT_KPC);
#endif
        }
        if(Wp<=Omg_l-kap_l/8.&&Wp>Omg_u-kap_u/8.){
            Riuhr = R;
            Liuhr = R*R*0.5*(Omg_l+Omg_u);
#ifdef OUTPUT_RESONACE
            fprintf(stderr,"   i 1/8: Rres = %f Lres = %f\n",Riuhr/MWPOT_KPC,Liuhr/MWPOT_KMS/MWPOT_KPC);
#endif
        }
        if(Wp<=Omg_l&&Wp>Omg_u){
            Rres[1] = R;
            Lres[1] = R*R*0.5*(Omg_l+Omg_u);
#ifdef OUTPUT_RESONACE
            fprintf(stderr,"   CR: Rres = %f Lres = %f\n",Rres[1]/MWPOT_KPC,Lres[1]/MWPOT_KMS/MWPOT_KPC);
#endif
        }
        if(Wp<=Omg_l+kap_l/8.&&Wp>Omg_u+kap_u/8.){
            r_res = R;
            l_res = R*R*0.5*(Omg_l+Omg_u);
#ifdef OUTPUT_RESONACE
            fprintf(stderr,"   o 1/8: Rres = %f Lres = %f\n",r_res/MWPOT_KPC,l_res/MWPOT_KMS/MWPOT_KPC);
#endif
        }
        if(Wp<=Omg_l+kap_l/6.&&Wp>Omg_u+kap_u/6.){
            r_res = R;
            l_res = R*R*0.5*(Omg_l+Omg_u);
#ifdef OUTPUT_RESONACE
            fprintf(stderr,"   o 1/6: Rres = %f Lres = %f\n",r_res/MWPOT_KPC,l_res/MWPOT_KMS/MWPOT_KPC);
#endif
        }
        if(Wp<=Omg_l+kap_l/4.&&Wp>Omg_u+kap_u/4.){
            Rouhr = R;
            Louhr = R*R*0.5*(Omg_l+Omg_u);
#ifdef OUTPUT_RESONACE
            fprintf(stderr,"   o 1/4: Rres = %f Lres = %f\n",Rouhr/MWPOT_KPC,Louhr/MWPOT_KMS/MWPOT_KPC);
#endif
        }
        if(Wp<=Omg_l+kap_l/2.&&Wp>Omg_u+kap_u/2.){
            Rres[2] = R;
            Lres[2] = R*R*0.5*(Omg_l+Omg_u);
#ifdef OUTPUT_RESONACE
            fprintf(stderr,"   OLR: Rres = %f Lres = %f\n",Rres[2]/MWPOT_KPC,Lres[2]/MWPOT_KMS/MWPOT_KPC);
#endif
            break;
        }
    }
    //fprintf(stderr," --> Rres = (%f,%f,%f) Ruhr = (%f,%f) Luhr = (%f,%f)\n",
    //        Rres[0]/MWPOT_KPC,Rres[1]/MWPOT_KPC,Rres[2]/MWPOT_KPC,
    //        Riuhr/MWPOT_KPC,Rouhr/MWPOT_KPC,Liuhr/MWPOT_KMS/MWPOT_KPC,Louhr/MWPOT_KMS/MWPOT_KPC
    //        );

    return ;
}

void GetLindbladResonanceRadiiHigherOrder(double Wp, double Rres[], double Lres[], int len, int MWModelID){
    Wp = fabs(Wp);
#ifdef OUTPUT_RESONACE
    fprintf(stderr,"  --> Wp = %f\n",Wp*MWPOT_KPC/MWPOT_KMS);
#endif
    Rres[0] = Rres[1] = Rres[2] = 0.e0;
    Lres[0] = Lres[1] = Lres[2] = 0.e0;
    if(Wp==0.e0)    return ;

    double Rmin = 0.01*MWPOT_KPC;
    double Rmax = 30.*MWPOT_KPC;
    double dRad = Rmin;
    double Riuhr = 0., Liuhr = 0.;
    double Rouhr = 0., Louhr = 0.;
    double r_res = 0., l_res = 0.;
    int nR = 1+(Rmax-Rmin)/dRad;
    for(int ir=0;ir<nR;ir++){
        double R     = Rmin + ir*dRad;
        double Omg_l = fabs(RotationalFrequency(R-0.5*dRad,MWModelID));
        double Omg_u = fabs(RotationalFrequency(R+0.5*dRad,MWModelID));
        double kap_l = fabs(EpicyclicFrequency(R-0.5*dRad,MWModelID));
        double kap_u = fabs(EpicyclicFrequency(R+0.5*dRad,MWModelID));
        if(Wp<=Omg_l-kap_l/2.&&Wp>Omg_u-kap_u/2.){
            Rres[0] = R;
            Lres[0] = R*R*0.5*(Omg_l+Omg_u);
            fprintf(stderr,"   ILR: Rres = %f Lres = %f\n",Rres[0]/MWPOT_KPC,Lres[0]/MWPOT_KMS/MWPOT_KPC);
        }
        if(Wp<=Omg_l-kap_l/4.&&Wp>Omg_u-kap_u/4.){
            Riuhr = R;
            Liuhr = R*R*0.5*(Omg_l+Omg_u);
            if(len>=4){
                Rres[3] = Riuhr;
                Lres[3] = Liuhr;
            }
            fprintf(stderr,"   i 1/4: Rres = %f Lres = %f\n",Riuhr/MWPOT_KPC,Liuhr/MWPOT_KMS/MWPOT_KPC);
        }
        if(Wp<=Omg_l-kap_l/6.&&Wp>Omg_u-kap_u/6.){
            Riuhr = R;
            Liuhr = R*R*0.5*(Omg_l+Omg_u);
            if(len>=6){
                Rres[5] = Riuhr;
                Lres[5] = Liuhr;
            }
            fprintf(stderr,"   i 1/6: Rres = %f Lres = %f\n",Riuhr/MWPOT_KPC,Liuhr/MWPOT_KMS/MWPOT_KPC);
        }
        if(Wp<=Omg_l-kap_l/8.&&Wp>Omg_u-kap_u/8.){
            Riuhr = R;
            Liuhr = R*R*0.5*(Omg_l+Omg_u);
            if(len>=8){
                Rres[7] = Riuhr;
                Lres[7] = Liuhr;
            }
            fprintf(stderr,"   i 1/8: Rres = %f Lres = %f\n",Riuhr/MWPOT_KPC,Liuhr/MWPOT_KMS/MWPOT_KPC);
        }
        if(Wp<=Omg_l&&Wp>Omg_u){
            Rres[1] = R;
            Lres[1] = R*R*0.5*(Omg_l+Omg_u);
            fprintf(stderr,"   CR: Rres = %f Lres = %f\n",Rres[1]/MWPOT_KPC,Lres[1]/MWPOT_KMS/MWPOT_KPC);
        }
        if(Wp<=Omg_l+kap_l/8.&&Wp>Omg_u+kap_u/8.){
            r_res = R;
            l_res = R*R*0.5*(Omg_l+Omg_u);
            if(len>=9){
                Rres[8] = r_res;
                Lres[8] = l_res;
            }
            fprintf(stderr,"   o 1/8: Rres = %f Lres = %f\n",r_res/MWPOT_KPC,l_res/MWPOT_KMS/MWPOT_KPC);
        }
        if(Wp<=Omg_l+kap_l/6.&&Wp>Omg_u+kap_u/6.){
            r_res = R;
            l_res = R*R*0.5*(Omg_l+Omg_u);
            if(len>=7){
                Rres[6] = r_res;
                Lres[6] = l_res;
            }
            fprintf(stderr,"   o 1/6: Rres = %f Lres = %f\n",r_res/MWPOT_KPC,l_res/MWPOT_KMS/MWPOT_KPC);
        }
        if(Wp<=Omg_l+kap_l/4.&&Wp>Omg_u+kap_u/4.){
            Rouhr = R;
            Louhr = R*R*0.5*(Omg_l+Omg_u);
            if(len>=5){
                Rres[4] = Rouhr;
                Lres[4] = Louhr;
            }
            fprintf(stderr,"   o 1/4: Rres = %f Lres = %f\n",Rouhr/MWPOT_KPC,Louhr/MWPOT_KMS/MWPOT_KPC);
        }
        if(Wp<=Omg_l+kap_l/2.&&Wp>Omg_u+kap_u/2.){
            Rres[2] = R;
            Lres[2] = R*R*0.5*(Omg_l+Omg_u);
            fprintf(stderr,"   OLR: Rres = %f Lres = %f\n",Rres[2]/MWPOT_KPC,Lres[2]/MWPOT_KMS/MWPOT_KPC);
            break;
        }
    }

    //fprintf(stderr," --> Rres = (%f,%f,%f) Ruhr = (%f,%f) Luhr = (%f,%f)\n",
    //        Rres[0]/MWPOT_KPC,Rres[1]/MWPOT_KPC,Rres[2]/MWPOT_KPC,
    //        Riuhr/MWPOT_KPC,Rouhr/MWPOT_KPC,Liuhr/MWPOT_KMS/MWPOT_KPC,Louhr/MWPOT_KMS/MWPOT_KPC
    //        );

    return ;
}

double RotationalFrequency(double R, int ModelID){ 
    return CircularVelocity(R,ModelID)/R; // (km/s)/kpc
}

double EpicyclicFrequency(double R, int ModelID){ 
    double dR  = 0.01*MWPOT_KPC;
    double Rm  = MAX(dR,R-0.5*dR);
    double Rp  = R+0.5*dR;
    double W2c = SQ(RotationalFrequency(R ,ModelID)); 
    double W2m = SQ(RotationalFrequency(Rm,ModelID)); 
    double W2p = SQ(RotationalFrequency(Rp,ModelID)); 
    return sqrt(MAX(0.e0,R*(W2p-W2m)/(Rp-Rm) + 4.0*W2c));
}

double VerticalFrequency(double R, int ModelID){ 
    // approximate formula
    //return sqrt(4.0*PI*MWPOT_G*DensityTotal(R,0.0,ModelID));
    // exact formaula: nyu^2 = d^2Phi/dz^2
    double dz = 1.*MWPOT_PC;
    double nu2 = -ForceZTotal(R,dz,ModelID)/dz;
    return sqrt(MAX(0.e0,nu2));
}

double MeanDynamicalMass(double R, int ModelID){
    // eq.(3.899 of BT08
    double rho = DensityTotal(R,0.e0,ModelID); 
    double kap = EpicyclicFrequency(R,ModelID);
    double nyu = VerticalFrequency(R,ModelID); 
    return 1.5*rho*SQ(kap/nyu);
}

double CircularEnergy(double Rc, int ModelID){ 
    double Vc  = CircularVelocity(Rc,ModelID);
    return 0.5*SQ(Vc) + PotentialTotal(Rc,0.0,ModelID);
}

double VerticalEnergy(double vz, double R, double z, int ModelID){ 
    return 0.5*SQ(vz) + PotentialTotal(R,z,ModelID) - PotentialTotal(R,0.,ModelID);
}

double EffectivePototential(double R, double Lz, int  ModelID){
    return PotentialTotal(R,0.e0,ModelID) + 0.5*SQ(Lz/R);
}

double EffectivePototential2D(double t, double R, double phi, double z, double Lz, int  ModelID, int *SpiralID, int *BarID){
    //return Potential2DTotal(t,R,phi,z,ModelID,SpiralID,BarID) + 0.5*SQ(R*Wp);
    return Potential2DTotal(t,R,phi,z,ModelID,SpiralID,BarID) + 0.5*SQ(Lz/R);
}

double GuidingRadius(double Lz, double Rmin, double Rmax, int ModelID){
    return GuidingRadiusFromLz(Lz,Rmin,Rmax,ModelID);
}
double GuidingRadiusFromLz(double Lz, double Rmin, double Rmax, int ModelID){
#if 1 
    double Rgc;
    GoldenSection(Rmin,0.5*Rmin+0.5*Rmax,Rmax,EffectivePototential,1.e-13,&Rgc,Lz,ModelID);
    return Rgc;
#else
    Lz = fabs(Lz);
    //double dR = 1.e-3*(Rmax-Rmin);
    double dR = 2*MWPOT_PC;
    for(int ir=0;ir<2*Rmax/dR;ir++){
#if 0 
        double R_l  = Rmin + ir*dR;
        double R_u  = R_l + dR;
        double Lc_l = R_l*CircularVelocity(R_l,ModelID); 
        double Lc_u = R_u*CircularVelocity(R_u,ModelID); 
        if(Lz>Lc_l&&Lz<=Lc_u){
            return R_l + (Lz-Lc_l)*(R_u-R_l)/(Lc_u-Lc_l);
        }
#else
        double R  = Rmin + ir*dR;
        double Lc = R*CircularVelocity(R,ModelID);
        if(fabs(Lz-Lc)<1.e-3*fabs(Lc)){
            return R;
            //break;
        }
#endif
    }
    return 10*Rmax;
#endif
}

double GuidingRadiusFromEnergy(double E, double Rmin, double Rmax, int ModelID){
    double dR = 1.e-3*(Rmax-Rmin);
    //double dR = 1.e-4*(Rmax-Rmin);
    for(int ir=0;ir<2*Rmax/dR;ir++){
#if 0 
        double R_l  = Rmin + ir*dR;
        double R_u  = R_l + dR;
        double Ec_l = CircularEnergy(R_l,ModelID); 
        double Ec_u = CircularEnergy(R_u,ModelID); 
        if(Ec_u>Ec_l&&E>Ec_l&&E<Ec_u){
            return R_l + (E-Ec_l)*(R_u-R_l)/(Ec_u-Ec_l);
        }
        if(Ec_u<Ec_l&&E<Ec_l&&E>=Ec_u){
            return R_l + (E-Ec_l)*(R_u-R_l)/(Ec_u-Ec_l);
        }
#else
        double R  = Rmin + ir*dR;
        double Ec = 0.5*SQ(CircularVelocity(R,ModelID)) + PotentialTotal(R,0.e0,ModelID);
        if(fabs(E-Ec)<1.e-3*fabs(Ec)){
            return R;
            //break;
        }
#endif
    }
    return 10*Rmax;
}

double MWPotCircularVelocity(double R, int ModelID){ 
    return CircularVelocity(R,ModelID);
}
double CircularVelocity(double R, int ModelID){ 
    if(ModelID==MWModelWang2012)
        return CircularVelocityWang2012(R);
    else
        return sqrt(-R*ForceRTotal(R,0.e0,ModelID));
    /*
    if(ModelID==MWModelFlynn1996)
        Vcir = CircularVelocityFlynn1996(R);
    else if(ModelID==MWModelPouliasis2017ModelI||ModelID==MWModelPouliasis2017ModelII)
        Vcir = CircularVelocityPouliasis2017(R);
    else if(ModelID==MWModelIrrgang2013ModelI)
        Vcir = CircularVelocityIrrgang2013ModelI(R);
    else if(ModelID==MWModelIrrgang2013ModelII)
        Vcir = CircularVelocityIrrgang2013ModelII(R);
    else if(ModelID==MWModelIrrgang2013ModelIII)
        Vcir = CircularVelocityIrrgang2013ModelIII(R);
    else if(ModelID==MWModelWang2012)
        Vcir = CircularVelocityWang2012(R);
    else if(ModelID==MWModelBovy2015)
        Vcir = CircularVelocityBovy2015(R);
    else if(ModelID==MWModelWatkins2018)
        Vcir = CircularVelocityWatkins2018(R);
    else if(ModelID==MWModelDierickxLoeb2017)
        Vcir = CircularVelocityDierickxLoeb2017(R);
    else if(ModelID==MWModelJilkova2012)
        Vcir = CircularVelocityJilkova2012(R);
    else if(ModelID==MWModelJohnston1995)
        Vcir = CircularVelocityJohnston1995(R);
    else if(ModelID==MWModelBatsleer1994)
        Vcir = CircularVelocityBatsleer1994(R);
    else if(ModelID==MWModelFamaey2003)
        Vcir = CircularVelocityFamaey2003(R);
    else if(ModelID==MWModelBaba2018
       ||ModelID==MWModelBaba2018UserInput
       ||ModelID==MWModelBaba2018PureDisk
       ||ModelID==MWModelBaba2018LiveDisk
       ||ModelID==MWModelBaba2018LiveThinThickDisks
       ||ModelID==MWModelBaba2018LiveThinThickDisksBulge)
        Vcir = CircularVelocityBaba2018(R);
    else if(ModelID==MWModelBarros2016)
        Vcir = CircularVelocityBarros2016(R);
    else
        Vcir = -1.0;
    return Vcir;
    */
}

double CircularVelocityDarkHalo(double R, int ModelID){
    double z = 0.e0;
    double Vch = 0.e0;
    StructHaloProfile h = GetHaloProfile(ModelID);
    if(h.profile!=HaloNone)
        Vch = -R*HaloForceR(h,R,z);
    else if(ModelID==MWModelBatsleer1994)
        Vch = -R*ForceRBatsleerDejonghe1994Halo(R,z,MWParamBatsleer1994.aD,MWParamBatsleer1994.cD,
                                                    MWParamBatsleer1994.aH,MWParamBatsleer1994.cH,
                                                    MWParamBatsleer1994.fdisk,MWParamBatsleer1994.Mt);
    else if(ModelID==MWModelFamaey2003)
        Vch = -R*ForceRFamaeyDejonghe2003Halo(R,z,MWParamFamaey2003.Mt,MWParamFamaey2003.thin,MWParamFamaey2003.thick,MWParamFamaey2003.halo);
    else if(ModelID==MWModelAthanassoula1992||ModelID==MWModelMaciejewski2000ModelII
          ||ModelID==MWModelBinneyLogarithmic)
        Vch = 0.e0;     // no separate halo component
    else
        Vch = -1.0;
    return sqrt(Vch);
}

double CircularVelocityBulge(double R, int ModelID){
    return CircularVelocityComponents(R,ModelID,IsBulge);
}

double CircularVelocityDisk(double R, int ModelID){
    return CircularVelocityComponents(R,ModelID,IsDisk);
}

double CircularVelocityDiskThin(double R, int ModelID){
    return CircularVelocityComponents(R,ModelID,IsThinDisk);
}

double CircularVelocityDiskThick(double R, int ModelID){
    return CircularVelocityComponents(R,ModelID,IsThickDisk);
}


void ActionEpicycle(double pos[], double vel[], double Action[], double Angle[], double Freq[], int ModelID){
    // eq.(3.257)(3.260) of BT08

    double R     = sqrt(SQ(pos[0])+SQ(pos[1]));
    double z     = pos[2];
    double Lz    = pos[0]*vel[1] - pos[1]*vel[0];
    double Rg    = GuidingRadiusFromLz(fabs(Lz),0.1*MWPOT_KPC,30.0*MWPOT_KPC,ModelID);
    double Omega = RotationalFrequency(Rg,ModelID);
    double kappa = EpicyclicFrequency(Rg,ModelID);
    double nu    = VerticalFrequency(Rg,ModelID);
    double E     = 0.5*NORM2(vel) + PotentialTotal(R,z,ModelID);
    double Ec    = 0.5*SQ(CircularVelocity(Rg,ModelID)) + PotentialTotal(Rg,0.,ModelID);
    double Ez    = 0.5*SQ(vel[2]) + PotentialTotal(R,z,ModelID) - PotentialTotal(R,0.,ModelID);
    double ER    = E - Ez - Ec;

    Action[0] = ER/kappa;   // J_R
    Action[1] = Lz;         // J_phi
    Action[2] = Ez/nu;      // J_z
    
    Freq[0]   = kappa;    // kappa
    Freq[1]   = Omega;    // Omega
    Freq[2]   = nu;       // nyu

    return ;
}



/////////////////
void ForcesTotalSpiralBar(double t, double R, double phi, double z, int *SpiralID, int *BarID, double *pot, double *fR, double *fA, double *fZ){

    double pot_s, fR_s, fA_s, fZ_s;
    pot_s = fR_s = fA_s = fZ_s = 0.e0;
    for(int is=0;is<GetNumberOfSpirals();is++){
        if(SpiralID[is]==CoxGomezSpiral || SpiralID[is]==CosineSpiral || SpiralID[is]==JunqueiraSpiral){
            double p = 0.0, aR = 0.0, aA = 0.0, aZ = 0.0;
            if(SpiralID[is]==JunqueiraSpiral)
                PotAccJunqueiraSpiral(is,t,R,phi,z,&p,&aR,&aA,&aZ);
            else
                PotAccCoxGomezSpiral(is,t,R,phi,z,&p,&aR,&aA,&aZ);
            pot_s += p;
            fR_s  += aR;
            fA_s  += aA;
            fZ_s  += aZ;
        }else if(SpiralID[is]!=NoSpiralModel){
            pot_s += PotSpiral(is,t,R,phi,z,SpiralID[is]);
            fR_s  += ForceSpiralR(is,t,R,phi,z,SpiralID[is]);
            fA_s  += ForceSpiralA(is,t,R,phi,z,SpiralID[is]);
            fZ_s  += ForceSpiralZ(is,t,R,phi,z,SpiralID[is]);
        }
    }
    
    double rho_b, pot_b, fR_b, fA_b, fZ_b;
    rho_b = pot_b = fR_b = fA_b = fZ_b = 0.e0;
    for(int ib=0;ib<GetNumberOfBars();ib++){
        if(BarID[ib]==FerrersBarModel){
            double p = 0.0, aR = 0.0, aA = 0.0, aZ = 0.0;
            PotAccFerrersBar(ib,t,R,phi,z,&p,&aR,&aA,&aZ);
            pot_b += p;
            fR_b  += aR;
            fA_b  += aA;
            fZ_b  += aZ;
        }else if(BarID[ib]==WeggGerhardBarModel){
            double rho = 0.0, p = 0.0, aR = 0.0, aA = 0.0, aZ = 0.0;
            RhoPotAccWeggGerhardBar(ib,t,R,phi,z,&rho,&p,&aR,&aA,&aZ);
            pot_b += p;
            fR_b  += aR;
            fA_b  += aA;
            fZ_b  += aZ;
        }else if(BarID[ib]==LongMuraliBarModel || BarID[ib]==McGoughBarModel){
            double p, aR, aA, aZ;
            if(BarID[ib]==McGoughBarModel)
                PotAccMcGoughBar(ib,t,R,phi,z,&p,&aR,&aA,&aZ);
            else
                PotAccLongMuraliBar(ib,t,R,phi,z,&p,&aR,&aA,&aZ);
            pot_b += p;
            fR_b  += aR;
            fA_b  += aA;
            fZ_b  += aZ;
        }else{
            pot_b += PotBar(ib,t,R,phi,z,BarID[ib]);
            fR_b  += ForceBarR(ib,t,R,phi,z,BarID[ib]);
            fA_b  += ForceBarA(ib,t,R,phi,z,BarID[ib]);
            fZ_b  += ForceBarZ(ib,t,R,phi,z,BarID[ib]);
        }
    }

    *pot = pot_s + pot_b;
    *fR  = fR_s  + fR_b ;
    *fA  = fA_s  + fA_b ;
    *fZ  = fZ_s  + fZ_b ;

    return ;
}

// Like Potential2DTotal(), the Wang2012 totals combine its built-in bar with the requested spirals.
double ForceRTotalSpiralBar(double t, double R, double phi, double z, int MWModelID, int *SpiralID, int *BarID){
    if(MWModelID==MWModelWang2012){
        if(R==0.) return 0.;
        return ForceRDwekWangBar(t,R,phi,z) + ForceRWang2012(R,z) + ForceSpiralTotalR(t,R,phi,z,SpiralID);
    }
    double fR_0 = ForceRTotal(R,z,MWModelID);
    double fR_s = ForceSpiralTotalR(t,R,phi,z,SpiralID);
    double fR_b = ForceBarTotalR(t,R,phi,z,BarID);
    return fR_0 + fR_s + fR_b;
}
double ForceATotalSpiralBar(double t, double R, double phi, double z, int MWModelID, int *SpiralID, int *BarID){
    if(MWModelID==MWModelWang2012){
        if(R==0.) return 0.;
        return ForceADwekWangBar(t,R,phi,z) + ForceSpiralTotalA(t,R,phi,z,SpiralID);
    }
    double fA_0 = ForceATotal(R,z,MWModelID);
    double fA_s = ForceSpiralTotalA(t,R,phi,z,SpiralID);
    double fA_b = ForceBarTotalA(t,R,phi,z,BarID);
    return fA_0 + fA_s + fA_b;
}
double ForceZTotalSpiralBar(double t, double R, double phi, double z, int MWModelID, int *SpiralID, int *BarID){
    if(MWModelID==MWModelWang2012){
        if(R==0.) phi = 0.;
        double background = z==0. ? 0. : ForceZWang2012(R,z);
        return ForceZDwekWangBar(t,R,phi,z) + background + ForceSpiralTotalZ(t,R,phi,z,SpiralID);
    }
    double fZ_0 = ForceZTotal(R,z,MWModelID);
    double fZ_s = ForceSpiralTotalZ(t,R,phi,z,SpiralID);
    double fZ_b = ForceBarTotalZ(t,R,phi,z,BarID);
    return fZ_0 + fZ_s + fZ_b;
}

double ForceRSpiralBar(double t, double R, double phi, double z, int *SpiralID, int *BarID){
    if(R==0.e0) return 0.e0;
    double fR_s = ForceSpiralTotalR(t,R,phi,z,SpiralID);
    double fR_b = ForceBarTotalR(t,R,phi,z,BarID);
    return fR_s + fR_b;
}
double ForceASpiralBar(double t, double R, double phi, double z, int *SpiralID, int *BarID){
    if(R==0.e0) return 0.e0;
    double fA_s = ForceSpiralTotalA(t,R,phi,z,SpiralID);
    double fA_b = ForceBarTotalA(t,R,phi,z,BarID);
    return fA_s + fA_b;
}
double ForceZSpiralBar(double t, double R, double phi, double z, int *SpiralID, int *BarID){
    if(R==0.e0) return 0.e0;
    double fZ_s = ForceSpiralTotalZ(t,R,phi,z,SpiralID);
    double fZ_b = ForceBarTotalZ(t,R,phi,z,BarID);
    return fZ_s + fZ_b;
}
