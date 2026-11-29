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



static double Smith2015Fitting(double x, double k[]){
    // eq.(7) of Smith et al. MNRAS, 448, 2934, (2015)
    double val = 0.e0;
    for(int i=0;i<=4;i++)
        val += k[i]*pow(x,4-i);
    return val;
}
static double bRd_exp(double x){
    // Fig.5 of Smith et al. (2015)
    return -0.269*CUBE(x) + 1.080*SQ(x) + 1.092*x;
}
static double bRd_sech2(double x){
    // Fig.5 of Smith et al. (2015)
    return -0.033*CUBE(x) + 0.262*SQ(x) + 0.659*x;
}

void InitializeMilkyWayPotentialBaba2018(void){

    MWParamBaba2018.R0  = 8.2*MWPOT_KPC;
    MWParamBaba2018.SolarMotionID = SolarMotionSchonrich2009;

    // disk: Miyamoto-Nagai potential
    // ref. Smith et al. (2015)
    /// Table 1
    //double km1[] = {-0.0090, 0.0640,-0.1653, 0.1164, 1.9487};
    //double km2[] = { 0.0173,-0.0903, 0.0877, 0.2029,-1.3077};
    //double km3[] = {-0.0051, 0.0287,-0.0361,-0.0544, 0.2242};
    //double ka1[] = {-0.0358, 0.2610,-0.6987,-0.1193, 2.0074};
    //double ka2[] = {-0.0830, 0.4992,-0.7967,-1.2966, 4.4441};
    //double ka3[] = {-0.0247, 0.1718,-0.4124,-0.5944, 0.7333};
    /// Table 2
    double km1[] = { 0.0036,-0.0330, 0.1117,-0.1335, 0.1749};
    double km2[] = {-0.0131, 0.1090,-0.3035, 0.2921,-5.7976};
    double km3[] = {-0.0048, 0.0454,-0.1425, 0.1012, 6.7120};
    double ka1[] = {-0.0158, 0.0993,-0.2070,-0.7089, 0.6445};
    double ka2[] = {-0.0319, 0.1514,-0.1279,-0.9325, 2.6836};
    double ka3[] = {-0.0326, 0.1816,-0.2943,-0.6329, 2.3193};
#if 1 
    //double Md = 4.5e+10*MWPOT_MSUN;   // BHG16
    double Md = 3.5e+10*MWPOT_MSUN;   // BHG16
    double Rd = 2.6*MWPOT_KPC;        // BHG16
    //double Md_TH = 8.0e+9*MWPOT_MSUN; // BHG16
    double Md_TH = 6.0e+9*MWPOT_MSUN; // BHG16
    double Rd_TH = 2.0*MWPOT_KPC;     // BHG16
#endif
#if 0 
    double Md = (1.00)*4.5e+10*MWPOT_MSUN;   // modified BHG16
    double Rd = (0.95)*2.6*MWPOT_KPC;        // modified BHG16
    double Md_TH = (1.15)*8.0e+9*MWPOT_MSUN; // modified BHG16
    double Rd_TH = (0.83)*2.0*MWPOT_KPC;     // modified BHG16
#endif
    double hz = 0.3*MWPOT_KPC;        // exp(-z/hz); BHG16
    double hz_TH = 0.9*MWPOT_KPC;     // exp(-z/hz); BGH16
    //double zd = 0.9*MWPOT_KPC;       // sech2(-z/zd)
    //double zd_TH = 2.7*MWPOT_KPC;    // sech2(-z/zd)
    double x  = bRd_exp(hz/Rd);
    double x_TH  = bRd_exp(hz_TH/Rd_TH);
    MWParamBaba2018.Md[0]  = Md*Smith2015Fitting(x,km1);
    MWParamBaba2018.Md[1]  = Md*Smith2015Fitting(x,km2);
    MWParamBaba2018.Md[2]  = Md*Smith2015Fitting(x,km3);
    MWParamBaba2018.ad[0]  = Rd*Smith2015Fitting(x,ka1);
    MWParamBaba2018.ad[1]  = Rd*Smith2015Fitting(x,ka2);
    MWParamBaba2018.ad[2]  = Rd*Smith2015Fitting(x,ka3);
    MWParamBaba2018.bd[0]  = x*Rd;
    MWParamBaba2018.bd[1]  = x*Rd;
    MWParamBaba2018.bd[2]  = x*Rd;
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Md_th = %e Rd_th = %f hd_th = %f b_th/Rd_th = %f Sig_th0 = %e\n",
                Md/MWPOT_MSUN,Rd/MWPOT_KPC,hz/MWPOT_KPC,x,Md/MWPOT_MSUN/(2.0*PI*SQ(Rd/MWPOT_KPC)));
        fprintf(stderr," Vc_th = %f (Rd), %f (2.2Rd)\n",
                CircularVelocityExpDisk(Rd,Md,Rd)/MWPOT_KMS,
                CircularVelocityExpDisk(2.2*Rd,Md,Rd)/MWPOT_KMS);
        for(int ic=0;ic<3;ic++)
            fprintf(stderr,"  MN%d: Md_th= %e ad_th = %f bd = %f\n",
                    ic,MWParamBaba2018.Md[ic]/MWPOT_MSUN,MWParamBaba2018.ad[ic]/MWPOT_KPC,MWParamBaba2018.bd[ic]/MWPOT_KPC);
    }
    
    MWParamBaba2018.Md_TH[0]  = Md_TH*Smith2015Fitting(x_TH,km1);
    MWParamBaba2018.Md_TH[1]  = Md_TH*Smith2015Fitting(x_TH,km2);
    MWParamBaba2018.Md_TH[2]  = Md_TH*Smith2015Fitting(x_TH,km3);
    MWParamBaba2018.ad_TH[0]  = Rd_TH*Smith2015Fitting(x_TH,ka1);
    MWParamBaba2018.ad_TH[1]  = Rd_TH*Smith2015Fitting(x_TH,ka2);
    MWParamBaba2018.ad_TH[2]  = Rd_TH*Smith2015Fitting(x_TH,ka3);
    MWParamBaba2018.bd_TH[0]  = x_TH*Rd_TH;
    MWParamBaba2018.bd_TH[1]  = x_TH*Rd_TH;
    MWParamBaba2018.bd_TH[2]  = x_TH*Rd_TH;
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Md_TH = %e Rd_TH = %f hz_TH = %f b_TH/Rd_TH = %f Sig_TH0 = %e\n",
            Md_TH/MWPOT_MSUN,Rd_TH/MWPOT_KPC,hz_TH/MWPOT_KPC,x_TH,Md_TH/MWPOT_MSUN/(2.0*PI*SQ(Rd_TH/MWPOT_KPC)));
        fprintf(stderr," Vc_TH = %f (Rd), %f (2.2Rd) \n",
                CircularVelocityExpDisk(Rd_TH,Md_TH,Rd_TH)/MWPOT_KMS,
                CircularVelocityExpDisk(2.2*Rd_TH,Md_TH,Rd_TH)/MWPOT_KMS);
        for(int ic=0;ic<3;ic++)
            fprintf(stderr,"  MN%d: Md_TH = %e ad_TH = %f bd_TH = %f\n",
                    ic,MWParamBaba2018.Md_TH[ic]/MWPOT_MSUN,MWParamBaba2018.ad_TH[ic]/MWPOT_KPC,MWParamBaba2018.bd_TH[ic]/MWPOT_KPC);
    }

    ///// gas disk (ref. Bigiel & Blitz, ApJ, 756, 183, (2012))
    //double Mg = 1.4e+10*MWPOT_MSUN;
    double Mg = 0.e0*MWPOT_MSUN;
    double Rg = 3.5*Rd;  // 9.1*MWPOT_KPC;
    //double hg = 0.1*MWPOT_KPC;
    double zg = 0.1*MWPOT_KPC;   // sech2(-z/zd)
    double xg = bRd_sech2(zg/Rg);
    MWParamBaba2018.Mg[0]  = Mg*Smith2015Fitting(xg,km1);
    MWParamBaba2018.Mg[1]  = Mg*Smith2015Fitting(xg,km2);
    MWParamBaba2018.Mg[2]  = Mg*Smith2015Fitting(xg,km3);
    MWParamBaba2018.ag[0]  = Rg*Smith2015Fitting(xg,ka1);
    MWParamBaba2018.ag[1]  = Rg*Smith2015Fitting(xg,ka2);
    MWParamBaba2018.ag[2]  = Rg*Smith2015Fitting(xg,ka3);
    MWParamBaba2018.bg[0]  = xg*Rg;
    MWParamBaba2018.bg[1]  = xg*Rg;
    MWParamBaba2018.bg[2]  = xg*Rg;
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Mg = %e Rg = %f zg = %f bg/Rg = %f\n",Mg/MWPOT_MSUN,Rg/MWPOT_KPC,zg/MWPOT_KPC,xg);
        for(int ic=0;ic<3;ic++)
            fprintf(stderr,"  MN%d: Mg = %e ag = %f bg = %f\n",
                    ic,MWParamBaba2018.Mg[ic]/MWPOT_MSUN,MWParamBaba2018.ag[ic]/MWPOT_KPC,MWParamBaba2018.bg[ic]/MWPOT_KPC);
        
        fprintf(stderr," Vc_d = %f (Rd), %f (2.2Rd)\n",
                CircularVelocityDisk(Rd,MWModelBaba2018)/MWPOT_KMS,
                CircularVelocityDisk(2.2*Rd,MWModelBaba2018)/MWPOT_KMS);
    }
   
    // bulge: Hernquist
#ifdef BABA2025_MW
    //MWParamBaba2018.Mb  = 5.0e+9*MWPOT_MSUN;
    //MWParamBaba2018.Rb  = 0.35*MWPOT_KPC;
    MWParamBaba2018.Mb  = 1.8e+10*MWPOT_MSUN;
    MWParamBaba2018.Rb  = 0.7*MWPOT_KPC;
    MWParamBaba2018.s_b = 0.21; // qb in eq.(10) of Widrow & Dubinski 2005
#else
    //MWParamBaba2018.Mb  = 1.e+10*MWPOT_MSUN;
    //MWParamBaba2018.Rb  = 0.5*MWPOT_KPC;
    MWParamBaba2018.Mb  = 4.3e+9*MWPOT_MSUN;
    MWParamBaba2018.Rb  = 0.35*MWPOT_KPC;
    MWParamBaba2018.s_b = 0.21; // qb in eq.(10) of Widrow & Dubinski 2005
#endif
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Mb = %e Rb = %f Rho0 = %e Rhos = %e\n",
                MWParamBaba2018.Mb/MWPOT_MSUN,MWParamBaba2018.Rb/MWPOT_KPC,
                RhoHernquist(MWParamBaba2018.Rb,MWParamBaba2018.Mb,MWParamBaba2018.Rb)*CUBE(MWPOT_KPC)/MWPOT_MSUN,
                RhoHernquist_0(MWParamBaba2018.Mb,MWParamBaba2018.Rb)*CUBE(MWPOT_KPC)/MWPOT_MSUN);
    }
    
    // halo: NFW
#ifdef BABA2025_MW
    double Rs = 15.62*MWPOT_KPC;
    MWParamBaba2018.Cnfw = 13.7;
    MWParamBaba2018.Rh   = Rs*MWParamBaba2018.Cnfw;
    MWParamBaba2018.Mh   = 9.481e+11*MWPOT_MSUN;
    //// NFW (Binney & Vasiliev 2024)
    ////MWParamBaba2018.Cnfw = 20;
    //MWParamBaba2018.Cnfw = 20;
    //MWParamBaba2018.Rh   = 192.*MWPOT_KPC;
    ////MWParamBaba2018.Mh   = 8.05e+11*MWPOT_MSUN;
    ////MWParamBaba2018.Mh   = 7.3e+11*MWPOT_MSUN;
    //MWParamBaba2018.Mh   = 6.5e+11*MWPOT_MSUN;
    //double Rs = MWParamBaba2018.Rh/MWParamBaba2018.Cnfw;
#else
    // NFW (Watkins+2018)
    double Rs = 15.62*MWPOT_KPC;
    MWParamBaba2018.Cnfw = 13.7;
    MWParamBaba2018.Rh   = Rs*MWParamBaba2018.Cnfw;
    MWParamBaba2018.Mh   = 9.481e+11*MWPOT_MSUN;
    //MWParamBaba2018.Mh   = 1.26e+12*MWPOT_MSUN;
    //MWParamBaba2018.Cnfw = 11.184;
    //MWParamBaba2018.Rh   = 279.6*MWPOT_KPC; // Rvir   /MWParamBaba2018.Cnfw;    // Rs
#endif
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Mh = %e Rh = %f Cnfw = %f Rs = %f Rho0 = %e Rhos = %e\n",
                MWParamBaba2018.Mh/MWPOT_MSUN,MWParamBaba2018.Rh/MWPOT_KPC,MWParamBaba2018.Cnfw,Rs/MWPOT_KPC,
                RhoNFW_0(MWParamBaba2018.Mh,MWParamBaba2018.Rh,MWParamBaba2018.Cnfw)*CUBE(MWPOT_KPC)/MWPOT_MSUN,
                RhoNFW(Rs,MWParamBaba2018.Mh,MWParamBaba2018.Rh,MWParamBaba2018.Cnfw)*CUBE(MWPOT_KPC)/MWPOT_MSUN
                );
        double R_her = HernquistScaleLengthFromNFW(Rs,MWParamBaba2018.Cnfw);
        fprintf(stderr," R_Hernquist = %e \n",R_her/MWPOT_KPC);
        
        fprintf(stderr," Msmbh = %e \n",Msmbh/MWPOT_MSUN);   // Msun

        fprintf(stderr," Vc_t = %f (Rd), %f (2.2Rd)\n",
                CircularVelocity(Rd,MWModelBaba2018)/MWPOT_KMS,
                CircularVelocity(2.2*Rd,MWModelBaba2018)/MWPOT_KMS);
    }
    //exit(1);

    RefreshSpiralCircularVelocityTables(MWModelBaba2018);
    return ;
}

void InitializeMilkyWayPotentialBaba2018PureDisk(void){ // rigid pure disk 

    MWParamBaba2018.R0  = 8.2*MWPOT_KPC;
    MWParamBaba2018.SolarMotionID = SolarMotionSchonrich2009;

    // disk: Miyamoto-Nagai potential
    // ref. Smith et al. (2015)
    /// Table 1
    //double km1[] = {-0.0090, 0.0640,-0.1653, 0.1164, 1.9487};
    //double km2[] = { 0.0173,-0.0903, 0.0877, 0.2029,-1.3077};
    //double km3[] = {-0.0051, 0.0287,-0.0361,-0.0544, 0.2242};
    //double ka1[] = {-0.0358, 0.2610,-0.6987,-0.1193, 2.0074};
    //double ka2[] = {-0.0830, 0.4992,-0.7967,-1.2966, 4.4441};
    //double ka3[] = {-0.0247, 0.1718,-0.4124,-0.5944, 0.7333};
    /// Table 2
    double km1[] = { 0.0036,-0.0330, 0.1117,-0.1335, 0.1749};
    double km2[] = {-0.0131, 0.1090,-0.3035, 0.2921,-5.7976};
    double km3[] = {-0.0048, 0.0454,-0.1425, 0.1012, 6.7120};
    double ka1[] = {-0.0158, 0.0993,-0.2070,-0.7089, 0.6445};
    double ka2[] = {-0.0319, 0.1514,-0.1279,-0.9325, 2.6836};
    double ka3[] = {-0.0326, 0.1816,-0.2943,-0.6329, 2.3193};
#if 1 
    double Md = 4.5e+10*MWPOT_MSUN;   // BHG16
    double Rd = 2.6*MWPOT_KPC;        // BHG16
    double Md_TH = 0.e0;    //8.0e+9*MWPOT_MSUN; // BHG16
    double Rd_TH = 2.0*MWPOT_KPC;     // BHG16
#endif
#if 0 
    double Md = (1.00)*4.5e+10*MWPOT_MSUN;   // modified BHG16
    double Rd = (0.95)*2.6*MWPOT_KPC;        // modified BHG16
    double Md_TH = (1.15)*8.0e+9*MWPOT_MSUN; // modified BHG16
    double Rd_TH = (0.83)*2.0*MWPOT_KPC;     // modified BHG16
#endif
    double hz = 0.3*MWPOT_KPC;        // exp(-z/hz); BHG16
    double hz_TH = 0.9*MWPOT_KPC;     // exp(-z/hz); BGH16
    //double zd = 0.9*MWPOT_KPC;       // sech2(-z/zd)
    //double zd_TH = 2.7*MWPOT_KPC;    // sech2(-z/zd)
    double x  = bRd_exp(hz/Rd);
    double x_TH  = bRd_exp(hz_TH/Rd_TH);
    MWParamBaba2018.Md[0]  = Md*Smith2015Fitting(x,km1);
    MWParamBaba2018.Md[1]  = Md*Smith2015Fitting(x,km2);
    MWParamBaba2018.Md[2]  = Md*Smith2015Fitting(x,km3);
    MWParamBaba2018.ad[0]  = Rd*Smith2015Fitting(x,ka1);
    MWParamBaba2018.ad[1]  = Rd*Smith2015Fitting(x,ka2);
    MWParamBaba2018.ad[2]  = Rd*Smith2015Fitting(x,ka3);
    MWParamBaba2018.bd[0]  = x*Rd;
    MWParamBaba2018.bd[1]  = x*Rd;
    MWParamBaba2018.bd[2]  = x*Rd;
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Md_th = %e Rd_th = %f hd_th = %f b_th/Rd_th = %f Sig_th0 = %e\n",
                Md/MWPOT_MSUN,Rd/MWPOT_KPC,hz/MWPOT_KPC,x,Md/MWPOT_MSUN/(2.0*PI*SQ(Rd/MWPOT_KPC)));
        fprintf(stderr," Vc_th = %f (Rd), %f (2.2Rd)\n",
                CircularVelocityExpDisk(Rd,Md,Rd)/MWPOT_KMS,
                CircularVelocityExpDisk(2.2*Rd,Md,Rd)/MWPOT_KMS);
        for(int ic=0;ic<3;ic++)
            fprintf(stderr,"  MN%d: Md_th= %e ad_th = %f bd = %f\n",
                    ic,MWParamBaba2018.Md[ic]/MWPOT_MSUN,MWParamBaba2018.ad[ic]/MWPOT_KPC,MWParamBaba2018.bd[ic]/MWPOT_KPC);
    }
    
    MWParamBaba2018.Md_TH[0]  = Md_TH*Smith2015Fitting(x_TH,km1);
    MWParamBaba2018.Md_TH[1]  = Md_TH*Smith2015Fitting(x_TH,km2);
    MWParamBaba2018.Md_TH[2]  = Md_TH*Smith2015Fitting(x_TH,km3);
    MWParamBaba2018.ad_TH[0]  = Rd_TH*Smith2015Fitting(x_TH,ka1);
    MWParamBaba2018.ad_TH[1]  = Rd_TH*Smith2015Fitting(x_TH,ka2);
    MWParamBaba2018.ad_TH[2]  = Rd_TH*Smith2015Fitting(x_TH,ka3);
    MWParamBaba2018.bd_TH[0]  = x_TH*Rd_TH;
    MWParamBaba2018.bd_TH[1]  = x_TH*Rd_TH;
    MWParamBaba2018.bd_TH[2]  = x_TH*Rd_TH;
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Md_TH = %e Rd_TH = %f hz_TH = %f b_TH/Rd_TH = %f Sig_TH0 = %e\n",
            Md_TH/MWPOT_MSUN,Rd_TH/MWPOT_KPC,hz_TH/MWPOT_KPC,x_TH,Md_TH/MWPOT_MSUN/(2.0*PI*SQ(Rd_TH/MWPOT_KPC)));
        fprintf(stderr," Vc_TH = %f (Rd), %f (2.2Rd) \n",
                CircularVelocityExpDisk(Rd_TH,Md_TH,Rd_TH)/MWPOT_KMS,
                CircularVelocityExpDisk(2.2*Rd_TH,Md_TH,Rd_TH)/MWPOT_KMS);
        for(int ic=0;ic<3;ic++)
            fprintf(stderr,"  MN%d: Md_TH = %e ad_TH = %f bd_TH = %f\n",
                    ic,MWParamBaba2018.Md_TH[ic]/MWPOT_MSUN,MWParamBaba2018.ad_TH[ic]/MWPOT_KPC,MWParamBaba2018.bd_TH[ic]/MWPOT_KPC);
    }

    ///// gas disk (ref. Bigiel & Blitz, ApJ, 756, 183, (2012))
    //double Mg = 1.4e+10*MWPOT_MSUN;
    double Mg = 0.e0*MWPOT_MSUN;
    double Rg = 3.5*Rd;  // 9.1*MWPOT_KPC;
    double hg = 0.1*MWPOT_KPC;
    double zg = 0.1*MWPOT_KPC;   // sech2(-z/zd)
    double xg = bRd_sech2(zg/Rg);
    MWParamBaba2018.Mg[0]  = Mg*Smith2015Fitting(xg,km1);
    MWParamBaba2018.Mg[1]  = Mg*Smith2015Fitting(xg,km2);
    MWParamBaba2018.Mg[2]  = Mg*Smith2015Fitting(xg,km3);
    MWParamBaba2018.ag[0]  = Rg*Smith2015Fitting(xg,ka1);
    MWParamBaba2018.ag[1]  = Rg*Smith2015Fitting(xg,ka2);
    MWParamBaba2018.ag[2]  = Rg*Smith2015Fitting(xg,ka3);
    MWParamBaba2018.bg[0]  = xg*Rg;
    MWParamBaba2018.bg[1]  = xg*Rg;
    MWParamBaba2018.bg[2]  = xg*Rg;
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Mg = %e Rg = %f zg = %f bg/Rg = %f\n",Mg/MWPOT_MSUN,Rg/MWPOT_KPC,zg/MWPOT_KPC,xg);
        for(int ic=0;ic<3;ic++)
            fprintf(stderr,"  MN%d: Mg = %e ag = %f bg = %f\n",
                    ic,MWParamBaba2018.Mg[ic]/MWPOT_MSUN,MWParamBaba2018.ag[ic]/MWPOT_KPC,MWParamBaba2018.bg[ic]/MWPOT_KPC);
        
        fprintf(stderr," Vc_d = %f (Rd), %f (2.2Rd)\n",
                CircularVelocityDisk(Rd,MWModelBaba2018)/MWPOT_KMS,
                CircularVelocityDisk(2.2*Rd,MWModelBaba2018)/MWPOT_KMS);
    }
   
    // bulge: Hernquist
    //MWParamBaba2018.Mb  = 1.e+10*MWPOT_MSUN;
    //MWParamBaba2018.Rb  = 0.5*MWPOT_KPC;
    MWParamBaba2018.Mb  = 4.3e+9*MWPOT_MSUN;
    MWParamBaba2018.Rb  = 0.35*MWPOT_KPC;
    MWParamBaba2018.s_b = 0.21; // qb in eq.(10) of Widrow & Dubinski 2005
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Mb = %e Rb = %f Rho0 = %e Rhos = %e\n",
                MWParamBaba2018.Mb/MWPOT_MSUN,MWParamBaba2018.Rb/MWPOT_KPC,
                RhoHernquist(MWParamBaba2018.Rb,MWParamBaba2018.Mb,MWParamBaba2018.Rb)*CUBE(MWPOT_KPC)/MWPOT_MSUN,
                RhoHernquist_0(MWParamBaba2018.Mb,MWParamBaba2018.Rb)*CUBE(MWPOT_KPC)/MWPOT_MSUN);
    }
    
    // halo: NFW (Watkins+2018)
    double Rs = 15.62*MWPOT_KPC;
    MWParamBaba2018.Cnfw = 13.7;
    MWParamBaba2018.Rh   = Rs*MWParamBaba2018.Cnfw; // virial radius
    MWParamBaba2018.Mh   = 9.481e+11*MWPOT_MSUN;
    //MWParamBaba2018.Mh   = 1.26e+12*MWPOT_MSUN;
    //MWParamBaba2018.Cnfw = 11.184;
    //MWParamBaba2018.Rh   = 279.6*MWPOT_KPC; // Rvir   /MWParamBaba2018.Cnfw;    // Rs
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Mh = %e Rh = %f Cnfw = %f Rs = %f Rho0 = %e Rhos = %e\n",
                MWParamBaba2018.Mh/MWPOT_MSUN,MWParamBaba2018.Rh/MWPOT_KPC,MWParamBaba2018.Cnfw,Rs/MWPOT_KPC,
                RhoNFW_0(MWParamBaba2018.Mh,MWParamBaba2018.Rh,MWParamBaba2018.Cnfw)*CUBE(MWPOT_KPC)/MWPOT_MSUN,
                RhoNFW(Rs,MWParamBaba2018.Mh,MWParamBaba2018.Rh,MWParamBaba2018.Cnfw)*CUBE(MWPOT_KPC)/MWPOT_MSUN
                );
        double R_her = HernquistScaleLengthFromNFW(Rs,MWParamBaba2018.Cnfw);
        fprintf(stderr," R_Hernquist = %e \n",R_her/MWPOT_KPC);
        
        fprintf(stderr," Msmbh = %e \n",Msmbh/MWPOT_MSUN);   // Msun

        fprintf(stderr," Vc_t = %f (Rd), %f (2.2Rd)\n",
                CircularVelocity(Rd,MWModelBaba2018)/MWPOT_KMS,
                CircularVelocity(2.2*Rd,MWModelBaba2018)/MWPOT_KMS);
    }
    //exit(1);

    RefreshSpiralCircularVelocityTables(MWModelBaba2018PureDisk);
    return ;
}

void InitializeMilkyWayPotentialBaba2018LiveDisk(void){

    MWParamBaba2018.R0  = 8.2*MWPOT_KPC;
    MWParamBaba2018.SolarMotionID = SolarMotionSchonrich2009;

    // disk: Miyamoto-Nagai potential
    // ref. Smith et al. (2015)
    /// Table 1
    //double km1[] = {-0.0090, 0.0640,-0.1653, 0.1164, 1.9487};
    //double km2[] = { 0.0173,-0.0903, 0.0877, 0.2029,-1.3077};
    //double km3[] = {-0.0051, 0.0287,-0.0361,-0.0544, 0.2242};
    //double ka1[] = {-0.0358, 0.2610,-0.6987,-0.1193, 2.0074};
    //double ka2[] = {-0.0830, 0.4992,-0.7967,-1.2966, 4.4441};
    //double ka3[] = {-0.0247, 0.1718,-0.4124,-0.5944, 0.7333};
    /// Table 2
    double km1[] = { 0.0036,-0.0330, 0.1117,-0.1335, 0.1749};
    double km2[] = {-0.0131, 0.1090,-0.3035, 0.2921,-5.7976};
    double km3[] = {-0.0048, 0.0454,-0.1425, 0.1012, 6.7120};
    double ka1[] = {-0.0158, 0.0993,-0.2070,-0.7089, 0.6445};
    double ka2[] = {-0.0319, 0.1514,-0.1279,-0.9325, 2.6836};
    double ka3[] = {-0.0326, 0.1816,-0.2943,-0.6329, 2.3193};
#if 1 
    double Md = 0.e0; //4.5e+10*MWPOT_MSUN;   // BHG16
    double Rd = 2.6*MWPOT_KPC;        // BHG16
    double Md_TH = 8.0e+9*MWPOT_MSUN; // BHG16
    double Rd_TH = 2.0*MWPOT_KPC;     // BHG16
#endif
#if 0 
    double Md = (1.00)*4.5e+10*MWPOT_MSUN;   // modified BHG16
    double Rd = (0.95)*2.6*MWPOT_KPC;        // modified BHG16
    double Md_TH = (1.15)*8.0e+9*MWPOT_MSUN; // modified BHG16
    double Rd_TH = (0.83)*2.0*MWPOT_KPC;     // modified BHG16
#endif
    double hz = 0.3*MWPOT_KPC;        // exp(-z/hz); BHG16
    double hz_TH = 0.9*MWPOT_KPC;     // exp(-z/hz); BGH16
    //double zd = 0.9*MWPOT_KPC;       // sech2(-z/zd)
    //double zd_TH = 2.7*MWPOT_KPC;    // sech2(-z/zd)
    double x  = bRd_exp(hz/Rd);
    double x_TH  = bRd_exp(hz_TH/Rd_TH);
    MWParamBaba2018.Md[0]  = Md*Smith2015Fitting(x,km1);
    MWParamBaba2018.Md[1]  = Md*Smith2015Fitting(x,km2);
    MWParamBaba2018.Md[2]  = Md*Smith2015Fitting(x,km3);
    MWParamBaba2018.ad[0]  = Rd*Smith2015Fitting(x,ka1);
    MWParamBaba2018.ad[1]  = Rd*Smith2015Fitting(x,ka2);
    MWParamBaba2018.ad[2]  = Rd*Smith2015Fitting(x,ka3);
    MWParamBaba2018.bd[0]  = x*Rd;
    MWParamBaba2018.bd[1]  = x*Rd;
    MWParamBaba2018.bd[2]  = x*Rd;
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Md_th = %e Rd_th = %f hd_th = %f b_th/Rd_th = %f Sig_th0 = %e\n",
                Md/MWPOT_MSUN,Rd/MWPOT_KPC,hz/MWPOT_KPC,x,Md/MWPOT_MSUN/(2.0*PI*SQ(Rd/MWPOT_KPC)));
        fprintf(stderr," Vc_th = %f (Rd), %f (2.2Rd)\n",
                CircularVelocityExpDisk(Rd,Md,Rd)/MWPOT_KMS,
                CircularVelocityExpDisk(2.2*Rd,Md,Rd)/MWPOT_KMS);
        for(int ic=0;ic<3;ic++)
            fprintf(stderr,"  MN%d: Md_th= %e ad_th = %f bd = %f\n",
                    ic,MWParamBaba2018.Md[ic]/MWPOT_MSUN,MWParamBaba2018.ad[ic]/MWPOT_KPC,MWParamBaba2018.bd[ic]/MWPOT_KPC);
    }
    
    MWParamBaba2018.Md_TH[0]  = Md_TH*Smith2015Fitting(x_TH,km1);
    MWParamBaba2018.Md_TH[1]  = Md_TH*Smith2015Fitting(x_TH,km2);
    MWParamBaba2018.Md_TH[2]  = Md_TH*Smith2015Fitting(x_TH,km3);
    MWParamBaba2018.ad_TH[0]  = Rd_TH*Smith2015Fitting(x_TH,ka1);
    MWParamBaba2018.ad_TH[1]  = Rd_TH*Smith2015Fitting(x_TH,ka2);
    MWParamBaba2018.ad_TH[2]  = Rd_TH*Smith2015Fitting(x_TH,ka3);
    MWParamBaba2018.bd_TH[0]  = x_TH*Rd_TH;
    MWParamBaba2018.bd_TH[1]  = x_TH*Rd_TH;
    MWParamBaba2018.bd_TH[2]  = x_TH*Rd_TH;
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Md_TH = %e Rd_TH = %f hz_TH = %f b_TH/Rd_TH = %f Sig_TH0 = %e\n",
            Md_TH/MWPOT_MSUN,Rd_TH/MWPOT_KPC,hz_TH/MWPOT_KPC,x_TH,Md_TH/MWPOT_MSUN/(2.0*PI*SQ(Rd_TH/MWPOT_KPC)));
        fprintf(stderr," Vc_TH = %f (Rd), %f (2.2Rd) \n",
                CircularVelocityExpDisk(Rd_TH,Md_TH,Rd_TH)/MWPOT_KMS,
                CircularVelocityExpDisk(2.2*Rd_TH,Md_TH,Rd_TH)/MWPOT_KMS);
        for(int ic=0;ic<3;ic++)
            fprintf(stderr,"  MN%d: Md_TH = %e ad_TH = %f bd_TH = %f\n",
                    ic,MWParamBaba2018.Md_TH[ic]/MWPOT_MSUN,MWParamBaba2018.ad_TH[ic]/MWPOT_KPC,MWParamBaba2018.bd_TH[ic]/MWPOT_KPC);
    }

    ///// gas disk (ref. Bigiel & Blitz, ApJ, 756, 183, (2012))
    //double Mg = 1.4e+10*MWPOT_MSUN;
    double Mg = 0.e0*MWPOT_MSUN;
    double Rg = 3.5*Rd;  // 9.1*MWPOT_KPC;
    double hg = 0.1*MWPOT_KPC;
    double zg = 0.1*MWPOT_KPC;   // sech2(-z/zd)
    double xg = bRd_sech2(zg/Rg);
    MWParamBaba2018.Mg[0]  = Mg*Smith2015Fitting(xg,km1);
    MWParamBaba2018.Mg[1]  = Mg*Smith2015Fitting(xg,km2);
    MWParamBaba2018.Mg[2]  = Mg*Smith2015Fitting(xg,km3);
    MWParamBaba2018.ag[0]  = Rg*Smith2015Fitting(xg,ka1);
    MWParamBaba2018.ag[1]  = Rg*Smith2015Fitting(xg,ka2);
    MWParamBaba2018.ag[2]  = Rg*Smith2015Fitting(xg,ka3);
    MWParamBaba2018.bg[0]  = xg*Rg;
    MWParamBaba2018.bg[1]  = xg*Rg;
    MWParamBaba2018.bg[2]  = xg*Rg;
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Mg = %e Rg = %f zg = %f bg/Rg = %f\n",Mg/MWPOT_MSUN,Rg/MWPOT_KPC,zg/MWPOT_KPC,xg);
        for(int ic=0;ic<3;ic++)
            fprintf(stderr,"  MN%d: Mg = %e ag = %f bg = %f\n",
                    ic,MWParamBaba2018.Mg[ic]/MWPOT_MSUN,MWParamBaba2018.ag[ic]/MWPOT_KPC,MWParamBaba2018.bg[ic]/MWPOT_KPC);
        
        fprintf(stderr," Vc_d = %f (Rd), %f (2.2Rd)\n",
                CircularVelocityDisk(Rd,MWModelBaba2018)/MWPOT_KMS,
                CircularVelocityDisk(2.2*Rd,MWModelBaba2018)/MWPOT_KMS);
    }
   
    // bulge: Hernquist
    //MWParamBaba2018.Mb  = 1.e+10*MWPOT_MSUN;
    //MWParamBaba2018.Rb  = 0.5*MWPOT_KPC;
    MWParamBaba2018.Mb  = 4.3e+9*MWPOT_MSUN;
    MWParamBaba2018.Rb  = 0.35*MWPOT_KPC;
    MWParamBaba2018.s_b = 0.21; // qb in eq.(10) of Widrow & Dubinski 2005
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Mb = %e Rb = %f Rho0 = %e Rhos = %e\n",
                MWParamBaba2018.Mb/MWPOT_MSUN,MWParamBaba2018.Rb/MWPOT_KPC,
                RhoHernquist(MWParamBaba2018.Rb,MWParamBaba2018.Mb,MWParamBaba2018.Rb)*CUBE(MWPOT_KPC)/MWPOT_MSUN,
                RhoHernquist_0(MWParamBaba2018.Mb,MWParamBaba2018.Rb)*CUBE(MWPOT_KPC)/MWPOT_MSUN);
    }
    
    // halo: NFW (Watkins+2018)
    double Rs = 15.62*MWPOT_KPC;
    MWParamBaba2018.Cnfw = 13.7;
    MWParamBaba2018.Rh   = Rs*MWParamBaba2018.Cnfw;
    MWParamBaba2018.Mh   = 9.481e+11*MWPOT_MSUN;
    //MWParamBaba2018.Mh   = 1.26e+12*MWPOT_MSUN;
    //MWParamBaba2018.Cnfw = 11.184;
    //MWParamBaba2018.Rh   = 279.6*MWPOT_KPC; // Rvir   /MWParamBaba2018.Cnfw;    // Rs
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Mh = %e Rh = %f Cnfw = %f Rs = %f Rho0 = %e Rhos = %e\n",
                MWParamBaba2018.Mh/MWPOT_MSUN,MWParamBaba2018.Rh/MWPOT_KPC,MWParamBaba2018.Cnfw,Rs/MWPOT_KPC,
                RhoNFW_0(MWParamBaba2018.Mh,MWParamBaba2018.Rh,MWParamBaba2018.Cnfw)*CUBE(MWPOT_KPC)/MWPOT_MSUN,
                RhoNFW(Rs,MWParamBaba2018.Mh,MWParamBaba2018.Rh,MWParamBaba2018.Cnfw)*CUBE(MWPOT_KPC)/MWPOT_MSUN
                );
        double R_her = HernquistScaleLengthFromNFW(Rs,MWParamBaba2018.Cnfw);
        fprintf(stderr," R_Hernquist = %e \n",R_her/MWPOT_KPC);
        
        fprintf(stderr," Msmbh = %e \n",Msmbh/MWPOT_MSUN);   // Msun

        fprintf(stderr," Vc_t = %f (Rd), %f (2.2Rd)\n",
                CircularVelocity(Rd,MWModelBaba2018)/MWPOT_KMS,
                CircularVelocity(2.2*Rd,MWModelBaba2018)/MWPOT_KMS);
    }
    //exit(1);

    RefreshSpiralCircularVelocityTables(MWModelBaba2018LiveDisk);
    return ;
}


void InitializeMilkyWayPotentialBaba2018LiveThinThickDisks(void){

    MWParamBaba2018.R0  = 8.2*MWPOT_KPC;
    MWParamBaba2018.SolarMotionID = SolarMotionSchonrich2009;

    // disk: Miyamoto-Nagai potential
    // ref. Smith et al. (2015)
    /// Table 1
    //double km1[] = {-0.0090, 0.0640,-0.1653, 0.1164, 1.9487};
    //double km2[] = { 0.0173,-0.0903, 0.0877, 0.2029,-1.3077};
    //double km3[] = {-0.0051, 0.0287,-0.0361,-0.0544, 0.2242};
    //double ka1[] = {-0.0358, 0.2610,-0.6987,-0.1193, 2.0074};
    //double ka2[] = {-0.0830, 0.4992,-0.7967,-1.2966, 4.4441};
    //double ka3[] = {-0.0247, 0.1718,-0.4124,-0.5944, 0.7333};
    /// Table 2
    double km1[] = { 0.0036,-0.0330, 0.1117,-0.1335, 0.1749};
    double km2[] = {-0.0131, 0.1090,-0.3035, 0.2921,-5.7976};
    double km3[] = {-0.0048, 0.0454,-0.1425, 0.1012, 6.7120};
    double ka1[] = {-0.0158, 0.0993,-0.2070,-0.7089, 0.6445};
    double ka2[] = {-0.0319, 0.1514,-0.1279,-0.9325, 2.6836};
    double ka3[] = {-0.0326, 0.1816,-0.2943,-0.6329, 2.3193};
#if 1 
    double Md = 0.e0; //4.5e+10*MWPOT_MSUN;   // BHG16
    double Rd = 2.6*MWPOT_KPC;        // BHG16
    double Md_TH = 0.e0;    //8.0e+9*MWPOT_MSUN; // BHG16
    double Rd_TH = 2.0*MWPOT_KPC;     // BHG16
#endif
#if 0 
    double Md = (1.00)*4.5e+10*MWPOT_MSUN;   // modified BHG16
    double Rd = (0.95)*2.6*MWPOT_KPC;        // modified BHG16
    double Md_TH = (1.15)*8.0e+9*MWPOT_MSUN; // modified BHG16
    double Rd_TH = (0.83)*2.0*MWPOT_KPC;     // modified BHG16
#endif
    double hz = 0.3*MWPOT_KPC;        // exp(-z/hz); BHG16
    double hz_TH = 0.9*MWPOT_KPC;     // exp(-z/hz); BGH16
    //double zd = 0.9*MWPOT_KPC;       // sech2(-z/zd)
    //double zd_TH = 2.7*MWPOT_KPC;    // sech2(-z/zd)
    double x  = bRd_exp(hz/Rd);
    double x_TH  = bRd_exp(hz_TH/Rd_TH);
    MWParamBaba2018.Md[0]  = Md*Smith2015Fitting(x,km1);
    MWParamBaba2018.Md[1]  = Md*Smith2015Fitting(x,km2);
    MWParamBaba2018.Md[2]  = Md*Smith2015Fitting(x,km3);
    MWParamBaba2018.ad[0]  = Rd*Smith2015Fitting(x,ka1);
    MWParamBaba2018.ad[1]  = Rd*Smith2015Fitting(x,ka2);
    MWParamBaba2018.ad[2]  = Rd*Smith2015Fitting(x,ka3);
    MWParamBaba2018.bd[0]  = x*Rd;
    MWParamBaba2018.bd[1]  = x*Rd;
    MWParamBaba2018.bd[2]  = x*Rd;
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Md_th = %e Rd_th = %f hd_th = %f b_th/Rd_th = %f Sig_th0 = %e\n",
                Md/MWPOT_MSUN,Rd/MWPOT_KPC,hz/MWPOT_KPC,x,Md/MWPOT_MSUN/(2.0*PI*SQ(Rd/MWPOT_KPC)));
        fprintf(stderr," Vc_th = %f (Rd), %f (2.2Rd)\n",
                CircularVelocityExpDisk(Rd,Md,Rd)/MWPOT_KMS,
                CircularVelocityExpDisk(2.2*Rd,Md,Rd)/MWPOT_KMS);
        for(int ic=0;ic<3;ic++)
            fprintf(stderr,"  MN%d: Md_th= %e ad_th = %f bd = %f\n",
                    ic,MWParamBaba2018.Md[ic]/MWPOT_MSUN,MWParamBaba2018.ad[ic]/MWPOT_KPC,MWParamBaba2018.bd[ic]/MWPOT_KPC);
    }
    
    MWParamBaba2018.Md_TH[0]  = Md_TH*Smith2015Fitting(x_TH,km1);
    MWParamBaba2018.Md_TH[1]  = Md_TH*Smith2015Fitting(x_TH,km2);
    MWParamBaba2018.Md_TH[2]  = Md_TH*Smith2015Fitting(x_TH,km3);
    MWParamBaba2018.ad_TH[0]  = Rd_TH*Smith2015Fitting(x_TH,ka1);
    MWParamBaba2018.ad_TH[1]  = Rd_TH*Smith2015Fitting(x_TH,ka2);
    MWParamBaba2018.ad_TH[2]  = Rd_TH*Smith2015Fitting(x_TH,ka3);
    MWParamBaba2018.bd_TH[0]  = x_TH*Rd_TH;
    MWParamBaba2018.bd_TH[1]  = x_TH*Rd_TH;
    MWParamBaba2018.bd_TH[2]  = x_TH*Rd_TH;
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Md_TH = %e Rd_TH = %f hz_TH = %f b_TH/Rd_TH = %f Sig_TH0 = %e\n",
            Md_TH/MWPOT_MSUN,Rd_TH/MWPOT_KPC,hz_TH/MWPOT_KPC,x_TH,Md_TH/MWPOT_MSUN/(2.0*PI*SQ(Rd_TH/MWPOT_KPC)));
        fprintf(stderr," Vc_TH = %f (Rd), %f (2.2Rd) \n",
                CircularVelocityExpDisk(Rd_TH,Md_TH,Rd_TH)/MWPOT_KMS,
                CircularVelocityExpDisk(2.2*Rd_TH,Md_TH,Rd_TH)/MWPOT_KMS);
        for(int ic=0;ic<3;ic++)
            fprintf(stderr,"  MN%d: Md_TH = %e ad_TH = %f bd_TH = %f\n",
                    ic,MWParamBaba2018.Md_TH[ic]/MWPOT_MSUN,MWParamBaba2018.ad_TH[ic]/MWPOT_KPC,MWParamBaba2018.bd_TH[ic]/MWPOT_KPC);
    }

    ///// gas disk (ref. Bigiel & Blitz, ApJ, 756, 183, (2012))
    //double Mg = 1.4e+10*MWPOT_MSUN;
    double Mg = 0.e0*MWPOT_MSUN;
    double Rg = 3.5*Rd;  // 9.1*MWPOT_KPC;
    double hg = 0.1*MWPOT_KPC;
    double zg = 0.1*MWPOT_KPC;   // sech2(-z/zd)
    double xg = bRd_sech2(zg/Rg);
    MWParamBaba2018.Mg[0]  = Mg*Smith2015Fitting(xg,km1);
    MWParamBaba2018.Mg[1]  = Mg*Smith2015Fitting(xg,km2);
    MWParamBaba2018.Mg[2]  = Mg*Smith2015Fitting(xg,km3);
    MWParamBaba2018.ag[0]  = Rg*Smith2015Fitting(xg,ka1);
    MWParamBaba2018.ag[1]  = Rg*Smith2015Fitting(xg,ka2);
    MWParamBaba2018.ag[2]  = Rg*Smith2015Fitting(xg,ka3);
    MWParamBaba2018.bg[0]  = xg*Rg;
    MWParamBaba2018.bg[1]  = xg*Rg;
    MWParamBaba2018.bg[2]  = xg*Rg;
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Mg = %e Rg = %f zg = %f bg/Rg = %f\n",Mg/MWPOT_MSUN,Rg/MWPOT_KPC,zg/MWPOT_KPC,xg);
        for(int ic=0;ic<3;ic++)
            fprintf(stderr,"  MN%d: Mg = %e ag = %f bg = %f\n",
                    ic,MWParamBaba2018.Mg[ic]/MWPOT_MSUN,MWParamBaba2018.ag[ic]/MWPOT_KPC,MWParamBaba2018.bg[ic]/MWPOT_KPC);
        
        fprintf(stderr," Vc_d = %f (Rd), %f (2.2Rd)\n",
                CircularVelocityDisk(Rd,MWModelBaba2018)/MWPOT_KMS,
                CircularVelocityDisk(2.2*Rd,MWModelBaba2018)/MWPOT_KMS);
    }
   
    // bulge: Hernquist
    //MWParamBaba2018.Mb  = 1.e+10*MWPOT_MSUN;
    //MWParamBaba2018.Rb  = 0.5*MWPOT_KPC;
    MWParamBaba2018.Mb  = 4.3e+9*MWPOT_MSUN;
    MWParamBaba2018.Rb  = 0.35*MWPOT_KPC;
    MWParamBaba2018.s_b = 0.21; // qb in eq.(10) of Widrow & Dubinski 2005
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Mb = %e Rb = %f Rho0 = %e Rhos = %e\n",
                MWParamBaba2018.Mb/MWPOT_MSUN,MWParamBaba2018.Rb/MWPOT_KPC,
                RhoHernquist(MWParamBaba2018.Rb,MWParamBaba2018.Mb,MWParamBaba2018.Rb)*CUBE(MWPOT_KPC)/MWPOT_MSUN,
                RhoHernquist_0(MWParamBaba2018.Mb,MWParamBaba2018.Rb)*CUBE(MWPOT_KPC)/MWPOT_MSUN);
    }
    
    // halo: NFW (Watkins+2018)
    double Rs = 15.62*MWPOT_KPC;
    MWParamBaba2018.Cnfw = 13.7;
    MWParamBaba2018.Rh   = Rs*MWParamBaba2018.Cnfw;
    MWParamBaba2018.Mh   = 9.481e+11*MWPOT_MSUN;
    //MWParamBaba2018.Mh   = 1.26e+12*MWPOT_MSUN;
    //MWParamBaba2018.Cnfw = 11.184;
    //MWParamBaba2018.Rh   = 279.6*MWPOT_KPC; // Rvir   /MWParamBaba2018.Cnfw;    // Rs
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Mh = %e Rh = %f Cnfw = %f Rs = %f Rho0 = %e Rhos = %e\n",
                MWParamBaba2018.Mh/MWPOT_MSUN,MWParamBaba2018.Rh/MWPOT_KPC,MWParamBaba2018.Cnfw,Rs/MWPOT_KPC,
                RhoNFW_0(MWParamBaba2018.Mh,MWParamBaba2018.Rh,MWParamBaba2018.Cnfw)*CUBE(MWPOT_KPC)/MWPOT_MSUN,
                RhoNFW(Rs,MWParamBaba2018.Mh,MWParamBaba2018.Rh,MWParamBaba2018.Cnfw)*CUBE(MWPOT_KPC)/MWPOT_MSUN
                );
        double R_her = HernquistScaleLengthFromNFW(Rs,MWParamBaba2018.Cnfw);
        fprintf(stderr," R_Hernquist = %e \n",R_her/MWPOT_KPC);
        
        fprintf(stderr," Msmbh = %e \n",Msmbh/MWPOT_MSUN);   // Msun

        fprintf(stderr," Vc_t = %f (Rd), %f (2.2Rd)\n",
                CircularVelocity(Rd,MWModelBaba2018)/MWPOT_KMS,
                CircularVelocity(2.2*Rd,MWModelBaba2018)/MWPOT_KMS);
    }
    //exit(1);

    RefreshSpiralCircularVelocityTables(MWModelBaba2018LiveThinThickDisks);
    return ;
}

void InitializeMilkyWayPotentialBaba2018LiveThinThickDisksBulge(void){
    // live thin + thick disks + classical bulge

    MWParamBaba2018.R0  = 8.2*MWPOT_KPC;
    MWParamBaba2018.SolarMotionID = SolarMotionSchonrich2009;

    // disk: Miyamoto-Nagai potential
    // ref. Smith et al. (2015)
    /// Table 1
    //double km1[] = {-0.0090, 0.0640,-0.1653, 0.1164, 1.9487};
    //double km2[] = { 0.0173,-0.0903, 0.0877, 0.2029,-1.3077};
    //double km3[] = {-0.0051, 0.0287,-0.0361,-0.0544, 0.2242};
    //double ka1[] = {-0.0358, 0.2610,-0.6987,-0.1193, 2.0074};
    //double ka2[] = {-0.0830, 0.4992,-0.7967,-1.2966, 4.4441};
    //double ka3[] = {-0.0247, 0.1718,-0.4124,-0.5944, 0.7333};
    /// Table 2
    double km1[] = { 0.0036,-0.0330, 0.1117,-0.1335, 0.1749};
    double km2[] = {-0.0131, 0.1090,-0.3035, 0.2921,-5.7976};
    double km3[] = {-0.0048, 0.0454,-0.1425, 0.1012, 6.7120};
    double ka1[] = {-0.0158, 0.0993,-0.2070,-0.7089, 0.6445};
    double ka2[] = {-0.0319, 0.1514,-0.1279,-0.9325, 2.6836};
    double ka3[] = {-0.0326, 0.1816,-0.2943,-0.6329, 2.3193};
#if 1 
    double Md = 0.e0; //4.5e+10*MWPOT_MSUN;   // BHG16
    double Rd = 2.6*MWPOT_KPC;        // BHG16
    double Md_TH = 0.e0;    //8.0e+9*MWPOT_MSUN; // BHG16
    double Rd_TH = 2.0*MWPOT_KPC;     // BHG16
#endif
#if 0 
    double Md = (1.00)*4.5e+10*MWPOT_MSUN;   // modified BHG16
    double Rd = (0.95)*2.6*MWPOT_KPC;        // modified BHG16
    double Md_TH = (1.15)*8.0e+9*MWPOT_MSUN; // modified BHG16
    double Rd_TH = (0.83)*2.0*MWPOT_KPC;     // modified BHG16
#endif
    double hz = 0.3*MWPOT_KPC;        // exp(-z/hz); BHG16
    double hz_TH = 0.9*MWPOT_KPC;     // exp(-z/hz); BGH16
    //double zd = 0.9*MWPOT_KPC;       // sech2(-z/zd)
    //double zd_TH = 2.7*MWPOT_KPC;    // sech2(-z/zd)
    double x  = bRd_exp(hz/Rd);
    double x_TH  = bRd_exp(hz_TH/Rd_TH);
    MWParamBaba2018.Md[0]  = Md*Smith2015Fitting(x,km1);
    MWParamBaba2018.Md[1]  = Md*Smith2015Fitting(x,km2);
    MWParamBaba2018.Md[2]  = Md*Smith2015Fitting(x,km3);
    MWParamBaba2018.ad[0]  = Rd*Smith2015Fitting(x,ka1);
    MWParamBaba2018.ad[1]  = Rd*Smith2015Fitting(x,ka2);
    MWParamBaba2018.ad[2]  = Rd*Smith2015Fitting(x,ka3);
    MWParamBaba2018.bd[0]  = x*Rd;
    MWParamBaba2018.bd[1]  = x*Rd;
    MWParamBaba2018.bd[2]  = x*Rd;
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Md_th = %e Rd_th = %f hd_th = %f b_th/Rd_th = %f Sig_th0 = %e\n",
                Md/MWPOT_MSUN,Rd/MWPOT_KPC,hz/MWPOT_KPC,x,Md/MWPOT_MSUN/(2.0*PI*SQ(Rd/MWPOT_KPC)));
        fprintf(stderr," Vc_th = %f (Rd), %f (2.2Rd)\n",
                CircularVelocityExpDisk(Rd,Md,Rd)/MWPOT_KMS,
                CircularVelocityExpDisk(2.2*Rd,Md,Rd)/MWPOT_KMS);
        for(int ic=0;ic<3;ic++)
            fprintf(stderr,"  MN%d: Md_th= %e ad_th = %f bd = %f\n",
                    ic,MWParamBaba2018.Md[ic]/MWPOT_MSUN,MWParamBaba2018.ad[ic]/MWPOT_KPC,MWParamBaba2018.bd[ic]/MWPOT_KPC);
    }
    
    MWParamBaba2018.Md_TH[0]  = Md_TH*Smith2015Fitting(x_TH,km1);
    MWParamBaba2018.Md_TH[1]  = Md_TH*Smith2015Fitting(x_TH,km2);
    MWParamBaba2018.Md_TH[2]  = Md_TH*Smith2015Fitting(x_TH,km3);
    MWParamBaba2018.ad_TH[0]  = Rd_TH*Smith2015Fitting(x_TH,ka1);
    MWParamBaba2018.ad_TH[1]  = Rd_TH*Smith2015Fitting(x_TH,ka2);
    MWParamBaba2018.ad_TH[2]  = Rd_TH*Smith2015Fitting(x_TH,ka3);
    MWParamBaba2018.bd_TH[0]  = x_TH*Rd_TH;
    MWParamBaba2018.bd_TH[1]  = x_TH*Rd_TH;
    MWParamBaba2018.bd_TH[2]  = x_TH*Rd_TH;
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Md_TH = %e Rd_TH = %f hz_TH = %f b_TH/Rd_TH = %f Sig_TH0 = %e\n",
            Md_TH/MWPOT_MSUN,Rd_TH/MWPOT_KPC,hz_TH/MWPOT_KPC,x_TH,Md_TH/MWPOT_MSUN/(2.0*PI*SQ(Rd_TH/MWPOT_KPC)));
        fprintf(stderr," Vc_TH = %f (Rd), %f (2.2Rd) \n",
                CircularVelocityExpDisk(Rd_TH,Md_TH,Rd_TH)/MWPOT_KMS,
                CircularVelocityExpDisk(2.2*Rd_TH,Md_TH,Rd_TH)/MWPOT_KMS);
        for(int ic=0;ic<3;ic++)
            fprintf(stderr,"  MN%d: Md_TH = %e ad_TH = %f bd_TH = %f\n",
                    ic,MWParamBaba2018.Md_TH[ic]/MWPOT_MSUN,MWParamBaba2018.ad_TH[ic]/MWPOT_KPC,MWParamBaba2018.bd_TH[ic]/MWPOT_KPC);
    }

    ///// gas disk (ref. Bigiel & Blitz, ApJ, 756, 183, (2012))
    //double Mg = 1.4e+10*MWPOT_MSUN;
    double Mg = 0.e0*MWPOT_MSUN;
    double Rg = 3.5*Rd;  // 9.1*MWPOT_KPC;
    double hg = 0.1*MWPOT_KPC;
    double zg = 0.1*MWPOT_KPC;   // sech2(-z/zd)
    double xg = bRd_sech2(zg/Rg);
    MWParamBaba2018.Mg[0]  = Mg*Smith2015Fitting(xg,km1);
    MWParamBaba2018.Mg[1]  = Mg*Smith2015Fitting(xg,km2);
    MWParamBaba2018.Mg[2]  = Mg*Smith2015Fitting(xg,km3);
    MWParamBaba2018.ag[0]  = Rg*Smith2015Fitting(xg,ka1);
    MWParamBaba2018.ag[1]  = Rg*Smith2015Fitting(xg,ka2);
    MWParamBaba2018.ag[2]  = Rg*Smith2015Fitting(xg,ka3);
    MWParamBaba2018.bg[0]  = xg*Rg;
    MWParamBaba2018.bg[1]  = xg*Rg;
    MWParamBaba2018.bg[2]  = xg*Rg;
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Mg = %e Rg = %f zg = %f bg/Rg = %f\n",Mg/MWPOT_MSUN,Rg/MWPOT_KPC,zg/MWPOT_KPC,xg);
        for(int ic=0;ic<3;ic++)
            fprintf(stderr,"  MN%d: Mg = %e ag = %f bg = %f\n",
                    ic,MWParamBaba2018.Mg[ic]/MWPOT_MSUN,MWParamBaba2018.ag[ic]/MWPOT_KPC,MWParamBaba2018.bg[ic]/MWPOT_KPC);
        
        fprintf(stderr," Vc_d = %f (Rd), %f (2.2Rd)\n",
                CircularVelocityDisk(Rd,MWModelBaba2018)/MWPOT_KMS,
                CircularVelocityDisk(2.2*Rd,MWModelBaba2018)/MWPOT_KMS);
    }
   
    // bulge: Hernquist
    MWParamBaba2018.Mb  = 0.e0*MWPOT_MSUN;
    MWParamBaba2018.Rb  = 0.35*MWPOT_KPC;
    MWParamBaba2018.s_b = 0.21; // qb in eq.(10) of Widrow & Dubinski 2005
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Mb = %e Rb = %f Rho0 = %e Rhos = %e\n",
                MWParamBaba2018.Mb/MWPOT_MSUN,MWParamBaba2018.Rb/MWPOT_KPC,
                RhoHernquist(MWParamBaba2018.Rb,MWParamBaba2018.Mb,MWParamBaba2018.Rb)*CUBE(MWPOT_KPC)/MWPOT_MSUN,
                RhoHernquist_0(MWParamBaba2018.Mb,MWParamBaba2018.Rb)*CUBE(MWPOT_KPC)/MWPOT_MSUN);
    }
    
    // halo: NFW (Watkins+2018)
    double Rs = 15.62*MWPOT_KPC;
    MWParamBaba2018.Cnfw = 13.7;
    MWParamBaba2018.Rh   = Rs*MWParamBaba2018.Cnfw;
    MWParamBaba2018.Mh   = 9.481e+11*MWPOT_MSUN;
    //MWParamBaba2018.Mh   = 1.26e+12*MWPOT_MSUN;
    //MWParamBaba2018.Cnfw = 11.184;
    //MWParamBaba2018.Rh   = 279.6*MWPOT_KPC; // Rvir   /MWParamBaba2018.Cnfw;    // Rs
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Mh = %e Rh = %f Cnfw = %f Rs = %f Rho0 = %e Rhos = %e\n",
                MWParamBaba2018.Mh/MWPOT_MSUN,MWParamBaba2018.Rh/MWPOT_KPC,MWParamBaba2018.Cnfw,Rs/MWPOT_KPC,
                RhoNFW_0(MWParamBaba2018.Mh,MWParamBaba2018.Rh,MWParamBaba2018.Cnfw)*CUBE(MWPOT_KPC)/MWPOT_MSUN,
                RhoNFW(Rs,MWParamBaba2018.Mh,MWParamBaba2018.Rh,MWParamBaba2018.Cnfw)*CUBE(MWPOT_KPC)/MWPOT_MSUN
                );
        double R_her = HernquistScaleLengthFromNFW(Rs,MWParamBaba2018.Cnfw);
        fprintf(stderr," R_Hernquist = %e \n",R_her/MWPOT_KPC);
        
        fprintf(stderr," Msmbh = %e \n",Msmbh/MWPOT_MSUN);   // Msun

        fprintf(stderr," Vc_t = %f (Rd), %f (2.2Rd)\n",
                CircularVelocity(Rd,MWModelBaba2018)/MWPOT_KMS,
                CircularVelocity(2.2*Rd,MWModelBaba2018)/MWPOT_KMS);
    }
    //exit(1);

    RefreshSpiralCircularVelocityTables(MWModelBaba2018LiveThinThickDisksBulge);
    return ;
}


void InitializeMilkyWayPotentialBaba2018UserInput(StructBaba2018 MWParamInput){

    MWParamBaba2018.R0            = MWParamInput.R0;            // 8.2*MWPOT_KPC;
    MWParamBaba2018.SolarMotionID = MWParamInput.SolarMotionID; // SolarMotionSchonrich2009;

    // disk: Miyamoto-Nagai potential
    // ref. Smith et al. (2015)
    /// Table 1
    //double km1[] = {-0.0090, 0.0640,-0.1653, 0.1164, 1.9487};
    //double km2[] = { 0.0173,-0.0903, 0.0877, 0.2029,-1.3077};
    //double km3[] = {-0.0051, 0.0287,-0.0361,-0.0544, 0.2242};
    //double ka1[] = {-0.0358, 0.2610,-0.6987,-0.1193, 2.0074};
    //double ka2[] = {-0.0830, 0.4992,-0.7967,-1.2966, 4.4441};
    //double ka3[] = {-0.0247, 0.1718,-0.4124,-0.5944, 0.7333};
    /// Table 2
    double km1[] = { 0.0036,-0.0330, 0.1117,-0.1335, 0.1749};
    double km2[] = {-0.0131, 0.1090,-0.3035, 0.2921,-5.7976};
    double km3[] = {-0.0048, 0.0454,-0.1425, 0.1012, 6.7120};
    double ka1[] = {-0.0158, 0.0993,-0.2070,-0.7089, 0.6445};
    double ka2[] = {-0.0319, 0.1514,-0.1279,-0.9325, 2.6836};
    double ka3[] = {-0.0326, 0.1816,-0.2943,-0.6329, 2.3193};
    double Md    = MWParamInput.Mthin; //4.5e+10*MWPOT_MSUN;   // BHG16
    double Rd    = MWParamInput.Rthin; //2.6*MWPOT_KPC;        // BHG16
    double hz    = MWParamInput.zthin; //0.3*MWPOT_KPC;        // exp(-z/hz); BHG16
    double x     = bRd_exp(hz/Rd);
    double Md_TH = MWParamInput.Mthick; //8.0e+9*MWPOT_MSUN; // BHG16
    double Rd_TH = MWParamInput.Rthick; //2.0*MWPOT_KPC;     // BHG16
    double hz_TH = MWParamInput.zthick; //0.9*MWPOT_KPC;     // exp(-z/hz); BGH16
    double x_TH  = bRd_exp(hz_TH/Rd_TH);
    MWParamBaba2018.Md[0]  = Md*Smith2015Fitting(x,km1);
    MWParamBaba2018.Md[1]  = Md*Smith2015Fitting(x,km2);
    MWParamBaba2018.Md[2]  = Md*Smith2015Fitting(x,km3);
    MWParamBaba2018.ad[0]  = Rd*Smith2015Fitting(x,ka1);
    MWParamBaba2018.ad[1]  = Rd*Smith2015Fitting(x,ka2);
    MWParamBaba2018.ad[2]  = Rd*Smith2015Fitting(x,ka3);
    MWParamBaba2018.bd[0]  = x*Rd;
    MWParamBaba2018.bd[1]  = x*Rd;
    MWParamBaba2018.bd[2]  = x*Rd;
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Md_th = %e Rd_th = %f hd_th = %f b_th/Rd_th = %f Sig_th_c = %e\n",
                Md/MWPOT_MSUN,Rd/MWPOT_KPC,hz/MWPOT_KPC,x,Md/MWPOT_MSUN/(2.0*PI*SQ(Rd/MWPOT_KPC)));
        fprintf(stderr," Vc_th = %f (Rd), %f (2.2Rd)\n",
                CircularVelocityExpDisk(Rd,Md,Rd)/MWPOT_KMS,
                CircularVelocityExpDisk(2.2*Rd,Md,Rd)/MWPOT_KMS);
        for(int ic=0;ic<3;ic++)
            fprintf(stderr,"  MN%d: Md_th= %e ad_th = %f bd = %f\n",
                    ic,MWParamBaba2018.Md[ic]/MWPOT_MSUN,MWParamBaba2018.ad[ic]/MWPOT_KPC,MWParamBaba2018.bd[ic]/MWPOT_KPC);
    }
    
    MWParamBaba2018.Md_TH[0]  = Md_TH*Smith2015Fitting(x_TH,km1);
    MWParamBaba2018.Md_TH[1]  = Md_TH*Smith2015Fitting(x_TH,km2);
    MWParamBaba2018.Md_TH[2]  = Md_TH*Smith2015Fitting(x_TH,km3);
    MWParamBaba2018.ad_TH[0]  = Rd_TH*Smith2015Fitting(x_TH,ka1);
    MWParamBaba2018.ad_TH[1]  = Rd_TH*Smith2015Fitting(x_TH,ka2);
    MWParamBaba2018.ad_TH[2]  = Rd_TH*Smith2015Fitting(x_TH,ka3);
    MWParamBaba2018.bd_TH[0]  = x_TH*Rd_TH;
    MWParamBaba2018.bd_TH[1]  = x_TH*Rd_TH;
    MWParamBaba2018.bd_TH[2]  = x_TH*Rd_TH;
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Md_TH = %e Rd_TH = %f hz_TH = %f b_TH/Rd_TH = %f Sig_TH0 = %e\n",
            Md_TH/MWPOT_MSUN,Rd_TH/MWPOT_KPC,hz_TH/MWPOT_KPC,x_TH,Md_TH/MWPOT_MSUN/(2.0*PI*SQ(Rd_TH/MWPOT_KPC)));
        fprintf(stderr," Vc_TH = %f (Rd), %f (2.2Rd) \n",
                CircularVelocityExpDisk(Rd_TH,Md_TH,Rd_TH)/MWPOT_KMS,
                CircularVelocityExpDisk(2.2*Rd_TH,Md_TH,Rd_TH)/MWPOT_KMS);
        for(int ic=0;ic<3;ic++)
            fprintf(stderr,"  MN%d: Md_TH = %e ad_TH = %f bd_TH = %f\n",
                    ic,MWParamBaba2018.Md_TH[ic]/MWPOT_MSUN,MWParamBaba2018.ad_TH[ic]/MWPOT_KPC,MWParamBaba2018.bd_TH[ic]/MWPOT_KPC);
    }

    ///// gas disk (ref. Bigiel & Blitz, ApJ, 756, 183, (2012))
    double Mg = MWParamInput.Mgas; //Mg = 1.4e+10*MWPOT_MSUN;
    double Rg = MWParamInput.Rgas; //3.5*Rd;  // 9.1*MWPOT_KPC;
    //double hg = MWParamInput.zgas; //0.1*MWPOT_KPC;
    double zg = MWParamInput.zgas; // sech2(-z/zd)
    double xg = bRd_sech2(zg/Rg);
    MWParamBaba2018.Mg[0]  = Mg*Smith2015Fitting(xg,km1);
    MWParamBaba2018.Mg[1]  = Mg*Smith2015Fitting(xg,km2);
    MWParamBaba2018.Mg[2]  = Mg*Smith2015Fitting(xg,km3);
    MWParamBaba2018.ag[0]  = Rg*Smith2015Fitting(xg,ka1);
    MWParamBaba2018.ag[1]  = Rg*Smith2015Fitting(xg,ka2);
    MWParamBaba2018.ag[2]  = Rg*Smith2015Fitting(xg,ka3);
    MWParamBaba2018.bg[0]  = xg*Rg;
    MWParamBaba2018.bg[1]  = xg*Rg;
    MWParamBaba2018.bg[2]  = xg*Rg;
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Mg = %e Rg = %f zg = %f bg/Rg = %f\n",Mg/MWPOT_MSUN,Rg/MWPOT_KPC,zg/MWPOT_KPC,xg);
        for(int ic=0;ic<3;ic++)
            fprintf(stderr,"  MN%d: Mg = %e ag = %f bg = %f\n",
                    ic,MWParamBaba2018.Mg[ic]/MWPOT_MSUN,MWParamBaba2018.ag[ic]/MWPOT_KPC,MWParamBaba2018.bg[ic]/MWPOT_KPC);
        
        fprintf(stderr," Vc_d = %f (Rd), %f (2.2Rd)\n",
                CircularVelocityDisk(Rd,MWModelBaba2018)/MWPOT_KMS,
                CircularVelocityDisk(2.2*Rd,MWModelBaba2018)/MWPOT_KMS);
                
        fprintf(stderr," Sig_0 = %e\n",DiskSurfaceDensity(MWParamBaba2018.R0,MWModelBaba2018)*SQ(MWPOT_PC)/MWPOT_MSUN);
    }
   
    // bulge: Hernquist
    MWParamBaba2018.Mb  = MWParamInput.Mb; //4.3e+9*MWPOT_MSUN;
    MWParamBaba2018.Rb  = MWParamInput.Rb; //0.35*MWPOT_KPC;
    MWParamBaba2018.s_b = 0.21; // qb in eq.(10) of Widrow & Dubinski 2005
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Mb = %e Rb = %f Rho0 = %e Rhos = %e\n",
                MWParamBaba2018.Mb/MWPOT_MSUN,MWParamBaba2018.Rb/MWPOT_KPC,
                RhoHernquist(MWParamBaba2018.Rb,MWParamBaba2018.Mb,MWParamBaba2018.Rb)*CUBE(MWPOT_KPC)/MWPOT_MSUN,
                RhoHernquist_0(MWParamBaba2018.Mb,MWParamBaba2018.Rb)*CUBE(MWPOT_KPC)/MWPOT_MSUN);
    }
    
    // halo: NFW (Watkins+2018)
    double Rs = MWParamInput.Rh; //15.62*MWPOT_KPC;
    MWParamBaba2018.Mh   = MWParamInput.Mh; //9.481e+11*MWPOT_MSUN;
    MWParamBaba2018.Cnfw = MWParamInput.Cnfw; //13.7;
    MWParamBaba2018.Rh   = Rs*MWParamBaba2018.Cnfw;
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," Mh = %e Rh = %f Cnfw = %f Rs = %f Rho0 = %e Rhos = %e\n",
                MWParamBaba2018.Mh/MWPOT_MSUN,MWParamBaba2018.Rh/MWPOT_KPC,MWParamBaba2018.Cnfw,Rs/MWPOT_KPC,
                RhoNFW_0(MWParamBaba2018.Mh,MWParamBaba2018.Rh,MWParamBaba2018.Cnfw)*CUBE(MWPOT_KPC)/MWPOT_MSUN,
                RhoNFW(Rs,MWParamBaba2018.Mh,MWParamBaba2018.Rh,MWParamBaba2018.Cnfw)*CUBE(MWPOT_KPC)/MWPOT_MSUN
                );
        double R_her = HernquistScaleLengthFromNFW(Rs,MWParamBaba2018.Cnfw);
        fprintf(stderr," R_Hernquist = %e \n",R_her/MWPOT_KPC);
        
        fprintf(stderr," Msmbh = %e \n",Msmbh/MWPOT_MSUN);   // Msun

        fprintf(stderr," Vc_t = %f (Rd), %f (2.2Rd)\n",
                CircularVelocity(Rd,MWModelBaba2018)/MWPOT_KMS,
                CircularVelocity(2.2*Rd,MWModelBaba2018)/MWPOT_KMS);
    }
    //exit(1);

    RefreshSpiralCircularVelocityTables(MWModelBaba2018UserInput);
    return ;
}

double DensityBaba2018(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    double Rhoh = RhoNFW(r,MWParamBaba2018.Mh,MWParamBaba2018.Rh,MWParamBaba2018.Cnfw);
    //double Rhob = RhoTruncatedPowerLaw(r,MWParamBaba2018.Mb,MWParamBaba2018.Rb,MWParamBaba2018.s_b);
    double Rhob    = RhoHernquist(r,MWParamBaba2018.Mb,MWParamBaba2018.Rb);
    double Rhod_th = RhoMiyamotoNagaiBaba2018(R,z,MWParamBaba2018.Md,MWParamBaba2018.ad,MWParamBaba2018.bd);
    double Rhod_TH = RhoMiyamotoNagaiBaba2018(R,z,MWParamBaba2018.Md_TH,MWParamBaba2018.ad_TH,MWParamBaba2018.bd_TH);
    double Rhod_gs = RhoMiyamotoNagaiBaba2018(R,z,MWParamBaba2018.Mg,MWParamBaba2018.ag,MWParamBaba2018.bg);
    return Rhoh + Rhob + Rhod_th + Rhod_TH + Rhod_gs;
}

double PotBaba2018(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    double Rhoh = PotNFW(r,MWParamBaba2018.Mh,MWParamBaba2018.Rh,MWParamBaba2018.Cnfw);
    //double Rhob = PotTruncatedPowerLaw(r,MWParamBaba2018.Mb,MWParamBaba2018.Rb,MWParamBaba2018.s_b);
    double Rhob = PotHernquist(r,MWParamBaba2018.Mb,MWParamBaba2018.Rb);
    double Rhod_th = PotMiyamotoNagaiBaba2018(R,z,MWParamBaba2018.Md,MWParamBaba2018.ad,MWParamBaba2018.bd);
    double Rhod_TH = PotMiyamotoNagaiBaba2018(R,z,MWParamBaba2018.Md_TH,MWParamBaba2018.ad_TH,MWParamBaba2018.bd_TH);
    double Rhod_gs = PotMiyamotoNagaiBaba2018(R,z,MWParamBaba2018.Mg,MWParamBaba2018.ag,MWParamBaba2018.bg);
    return PotSMBH(r,GMsmbh) + Rhoh + Rhob + Rhod_th + Rhod_TH + Rhod_gs;
}

double ForceRBaba2018(double R, double z){
    double r      = sqrt(SQ(R)+SQ(z));
    double Frs    = ForceSMBH(r,GMsmbh)*R/r;
    double Frh    = ForceRNFW(R,z,MWParamBaba2018.Mh,MWParamBaba2018.Rh,MWParamBaba2018.Cnfw);
    double Frb    = ForceRHernquist(R,z,MWParamBaba2018.Mb,MWParamBaba2018.Rb);
    double Frd_th = ForceRMiyamotoNagaiBaba2018(R,z,MWParamBaba2018.Md,MWParamBaba2018.ad,MWParamBaba2018.bd);
    double Frd_TH = ForceRMiyamotoNagaiBaba2018(R,z,MWParamBaba2018.Md_TH,MWParamBaba2018.ad_TH,MWParamBaba2018.bd_TH);
    double Frd_gs = ForceRMiyamotoNagaiBaba2018(R,z,MWParamBaba2018.Mg,MWParamBaba2018.ag,MWParamBaba2018.bg);
    return Frs + Frh + Frb + Frd_th + Frd_TH + Frd_gs;
}
double ForceZBaba2018(double R, double z){
    double r      = sqrt(SQ(R)+SQ(z));
    double Fzs    = ForceSMBH(r,GMsmbh)*z/r;
    double Fzh    = ForceZNFW(R,z,MWParamBaba2018.Mh,MWParamBaba2018.Rh,MWParamBaba2018.Cnfw);
    double Fzb    = ForceZHernquist(R,z,MWParamBaba2018.Mb,MWParamBaba2018.Rb);
    double Fzd_th = ForceZMiyamotoNagaiBaba2018(R,z,MWParamBaba2018.Md,MWParamBaba2018.ad,MWParamBaba2018.bd);
    double Fzd_TH = ForceZMiyamotoNagaiBaba2018(R,z,MWParamBaba2018.Md_TH,MWParamBaba2018.ad_TH,MWParamBaba2018.bd_TH);
    double Fzd_gs = ForceZMiyamotoNagaiBaba2018(R,z,MWParamBaba2018.Mg,MWParamBaba2018.ag,MWParamBaba2018.bg);
    return Fzs + Fzh + Fzb + Fzd_th + Fzd_TH + Fzd_gs;
}

double CircularVelocityBaba2018(double R){
    double z = 0.e0;
    double Vcs    = -R*ForceSMBH(R,GMsmbh);
    double Vch    = -R*ForceRNFW(R,z,MWParamBaba2018.Mh,MWParamBaba2018.Rh,MWParamBaba2018.Cnfw);
    double Vcb    = -R*ForceRHernquist(R,z,MWParamBaba2018.Mb,MWParamBaba2018.Rb);
    double Vcd_th = -R*ForceRMiyamotoNagaiBaba2018(R,z,MWParamBaba2018.Md,MWParamBaba2018.ad,MWParamBaba2018.bd);
    double Vcd_TH = -R*ForceRMiyamotoNagaiBaba2018(R,z,MWParamBaba2018.Md_TH,MWParamBaba2018.ad_TH,MWParamBaba2018.bd_TH);
    double Vcd_gs = -R*ForceRMiyamotoNagaiBaba2018(R,z,MWParamBaba2018.Mg,MWParamBaba2018.ag,MWParamBaba2018.bg);
    return sqrt(Vcs + Vch + Vcb + Vcd_th + Vcd_TH + Vcd_gs); ///MWPOT_KMS;
}
