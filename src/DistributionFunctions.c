// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

#include "config.h"
#include "ActionAngleStackelFudge.h"
#include "MilkyWayPotential.h"
#include "DistributionFunctions.h"
    
static double GravConst = MWPOT_G;
static double Rmin = 0.e0*MWPOT_KPC;
static double Rmax = 30.0*MWPOT_KPC;

static double rho(double Rg, double n0, double R0, double Rd){
    return n0*exp(-(Rg-R0)/Rd);
}

static double sigmaR(double Rg, double sigmaR0, double R0, double RsigR){
    return sigmaR0*exp(-(Rg-R0)/RsigR);
}

static double sigmaZ(double Rg, double sigmaZ0, double R0, double RsigZ){
    return sigmaZ0*exp(-(Rg-R0)/RsigZ);
}

static double df2d(double R, int ModelID){
    double gamma = 2.*RotationalFrequency(R,ModelID)/EpicyclicFrequency(R,ModelID);
    return gamma*DiskSurfaceDensity(R,ModelID)/(2.*PI);        // eq.(6) of Dehnen (1999b)
}

///// Shu's 2D DF
// Shu (1969), ApJ, 158, 505
double DF_Shu1969(double E, double Lz, StructDFShu1969 Param){
    // eq.(41) of Bovy (2015), galpy
    double Rl    = GuidingRadiusFromLz(Lz,Rmin,Rmax,Param.ModelID);
    double Ec    = 0.5*SQ(CircularVelocity(Rl,Param.ModelID)) + PotentialTotal(Rl,0.,Param.ModelID);
    if(E-Ec<0.e0)    return 0.e0;
    double sigR2 = SQ(sigmaR(Rl,Param.sigmaR0,Param.R0,Param.RsigR));
    return df2d(Rl,Param.ModelID)*exp((Ec-E)/sigR2); // eq.(8) of Dehnen (1999b)
}


///// Dehnen's DF
// Dehnen (1999)
double DF_Dehnen1999(double E, double L, StructDFShu1969 Param){
    // eq.(41) of Bovy (2015), galpy
    double Re    = GuidingRadiusFromEnergy(E,Rmin,Rmax,Param.ModelID);
    double Lc    = Re*CircularVelocity(Re,Param.ModelID);
    double Omega = Lc/SQ(Re);
    double sigR2 = SQ(sigmaR(Re,Param.sigmaR0,Param.R0,Param.RsigR));
    return df2d(Re,Param.ModelID)*exp(Omega*(L-Lc)/sigR2)/sigR2;   // eq.(10) of Dehnen (199b)
    //fprintf(stderr," Re = %f Lc = %f Sig = %f sigR2 = %f",
    //        Re/MWPOT_KPC,Lc/MWPOT_KPC/MWPOT_KMS,Sig*SQ(MWPOT_PC)/MWPOT_MSUN,sigR2/SQ(MWPOT_KMS));
    //fprintf(stderr," Omega = %f kappa = %f\n",Omega*MWPOT_KPC/MWPOT_KMS,kappa*MWPOT_KPC/MWPOT_KMS);
    //fprintf(stderr," -> df = %e\n",df);
}


///// Bienayme & Sechaud's 3D DF (Bienayme & Sechaud 1997)
double DF_BienaymeSechaud1997(double ER, double Lz, double Ez, StructDFShu1969 Param){
    // eq.(8) of Bienayme && Sechaud (1997), A&A, 323, 781
    double Rl    = GuidingRadiusFromLz(Lz,Rmin,Rmax,Param.ModelID);
    double Ec    = 0.5*SQ(CircularVelocity(Rl,Param.ModelID)) + PotentialTotal(Rl,0.,Param.ModelID);
    if(ER-Ec<0.e0||Ez<0.e0)    return 0.e0;
    double Sig   = DiskSurfaceDensity(Rl,Param.ModelID);
    double sigR2 = SQ(sigmaR(Rl,Param.sigmaR0,Param.R0,Param.RsigR));
    double sigZ  = sigmaZ(Rl,Param.sigmaZ0,Param.R0,Param.RsigZ);
    double sigZ2 = SQ(sigZ);
    double Omega = RotationalFrequency(Rl,Param.ModelID);
    double kappa = EpicyclicFrequency(Rl,Param.ModelID);
    double fact  = 2.*Omega*Sig/(2.*PI*sqrt(2.*PI)*kappa*sigR2*sigZ);
    return fact*exp(-(ER-Ec)/sigR2-Ez/sigZ2);
}


///// Bienayme's 3D DF (Bienayme 1999; Bienayme et al. 2015)
double DF_Bienayme1999(double E, double Lz, double I3, StructDFShu1969 Param){
    // eq.(8) of Bienayme et al. (2015), A&A, 581, A123
    double Rl    = GuidingRadiusFromLz(Lz,Rmin,Rmax,Param.ModelID);
    double Ec    = 0.5*SQ(CircularVelocity(Rl,Param.ModelID)) + PotentialTotal(Rl,0.,Param.ModelID);
    if(E-Ec<0.e0)    return 0.e0;
    double Sig   = DiskSurfaceDensity(Rl,Param.ModelID);
    double sigR2 = SQ(sigmaR(Rl,Param.sigmaR0,Param.R0,Param.RsigR));
    double sigZ  = sigmaZ(Rl,Param.sigmaZ0,Param.R0,Param.RsigZ);
    double sigZ2 = SQ(sigZ);
    double Omega = RotationalFrequency(Rl,Param.ModelID);
    double kappa = EpicyclicFrequency(Rl,Param.ModelID);
    double fact  = Omega*Sig/(PI*sqrt(2.*PI)*kappa*sigR2*sigZ);
    return fact*exp(-(E-Ec)/sigR2-(E-Ec)*(1./sigZ2-1./sigR2)*I3);
}


///// Action-based Quasi-Isothermal DF
// Binney (2010), MNRAS, 401, 2318
// Binney & McMillan (2011), MNRAS, 413, 1889
double DF_BinneyMcMillan2011(double Jr, double Jz, double Lz, StructqDFBinney2010 Param){
    // eq.(10)(11) of Bovy (2015), galpy
    // eq.(4) of Binney & McMillan 2011
    double Rl        = GuidingRadiusFromLz(Lz,Rmin,Rmax,Param.ModelID);
    double Omega     = RotationalFrequency(Rl,Param.ModelID);
    double kappa     = EpicyclicFrequency(Rl,Param.ModelID);
    double nyu       = VerticalFrequency(Rl,Param.ModelID);
    double n         = rho(Rl,Param.n0,Param.R0,Param.Rd);
    double sigmaR2   = SQ(sigmaR(Rl,Param.sigmaR0,Param.R0,Param.RsigR));
    double sigmaZ2   = SQ(sigmaZ(Rl,Param.sigmaZ0,Param.R0,Param.RsigZ));
    double f_sigma_r = (n*Omega/(PI*sigmaR2*kappa))*exp(-kappa*Jr/sigmaR2)*(1.+tanh(Lz/Param.L0));
    double f_sigma_z = (nyu/(2.*PI*sigmaZ2))*exp(-nyu*Jz/sigmaZ2);
    //fprintf(stderr," Lz = %f Rl = %f\n",Lz/MWPOT_KPC/MWPOT_KMS,Rl/MWPOT_KPC);
    //fprintf(stderr," Rl = %f n = %f sigR2 = %f sigZ2 = %f",
    //        Rl/MWPOT_KPC,n,sigmaR2/SQ(MWPOT_KMS),sigmaZ2/SQ(MWPOT_KMS));
    //fprintf(stderr," Omega = %f kappa = %f nyu = %f\n",
    //        Omega*MWPOT_KPC/MWPOT_KMS,kappa*MWPOT_KPC/MWPOT_KMS,nyu*MWPOT_KPC/MWPOT_KMS);
    //fprintf(stderr," -> fr,fz = %e,%e\n",f_sigma_r,f_sigma_z);
    return f_sigma_r*f_sigma_z;
}


//// Action-based flattened isocrhone DF
// Binney (2014), 440, 787
// Sanders & Evans (2015), MNRAS, 454, 299
double DF_Henon1960(double Jr, double Jphi, double Jtheta, StructDFBinney2014 Param){
    // isochrone potential
    // eq.(5)(6)(7) of Binney (2014)
    double GM = GravConst*Param.Mb;
    double L  = Jtheta + fabs(Jphi);  // eq.(3.223) of BT08
    double Hi = 0.5*SQ(GM)/(Jr+0.5*(L+sqrt(SQ(L)+4.*GM*Param.Rb)));
    double H  = -Hi*Param.Rb/GM;
    double H2 = SQ(H), H3 = H*H2, H4 = H*H3;
    return (27.-66.*H+320*H2-240.0*H3+64.*H4+3.*(16.*H2+28.*H-9.)*asin(sqrt(H))/sqrt(H*(1.-H)))
           *sqrt(H)/(sqrt(2.)*CUBE(2.*PI)*pow(GM*Param.Rb,1.5)*pow(2.*(1.-H),4.));
}
double DF_Binney2014(double Jr, double Jphi, double Jtheta, StructDFBinney2014 Param){
    // FIXME: E, Omega_L and Omega_r of the flattened isochrone are not computed
    // from the actions yet, so the result is NaN.
    double E = NAN, Omega_L = NAN, Omega_r = NAN;
    // flattened isochrone potential
    // eq.(8) of Binney (2014); eq(23) of Sanders & Binney 2015 
    double GM      = GravConst*Param.Mb;
    double Jbar    = (2.*GM/sqrt(-2.*E)-sqrt(-0.5*SQ(GM)/E+3.*GM*Param.Rb))/3.;
    double a0      = 1.-Omega_L*(Param.a_theta0-1.)/(Omega_L+Omega_r);
    double ar0     = 1.-Omega_L*(Param.a_phi0+Param.a_theta0-2.)/Omega_r;
    double psi     = tanh(Jbar/sqrt(GM*Param.Rb));
    double a_r     = (1.-psi)*a0 + psi*ar0;
    double a_phi   = (1.-psi)*a0 + psi*Param.a_phi0;
    double a_theta = Param.a_theta0;
    return a_r*a_phi*a_theta*DF_Henon1960(a_r*Jr,a_phi*Jphi,a_theta*Jtheta,Param);
}


//// Action-based Triaxial system DF
// Sanders & Binney (2015), MNRAS, 447, 2479
// Sanders & Evans (2015), MNRAS, 454, 299
double DF_SandersBinney2015(double Jr, double Jphi, double Jtheta, StructDFSandersBinney2015 Param){
    // eq(36) of Sanders & Binney 2015 
    return pow(Param.J0 + Jr + Param.a_phi*fabs(Jphi) + Param.a_theta*fabs(Jtheta),Param.p);
}


//// Action-based Spherical system DF
// Posti, Binney et al. (2015), MNRAS, 447, 3060
// Williams & Evans (2015), MNRAS, 448, 1360
double DF_WilliamnsEvans2015(double Jr, double Jphi, double Jtheta, StructDFWilliamsEvans2015 Param){
    // eq(13)(14)(15) of Sanders & Evans (2015), MNRAS, 454, 299
    // J0 = sqrt(G*M*r0);
    double L      = fabs(Jphi)+fabs(Jtheta);
    double delta  = (6.-Param.a)/(4.-Param.a);
    double eta    = 2.*Param.b - 3.;
    double J      = sqrt(SQ(Jr)+SQ(L));
    double D_func = 0.e0;   // tentative
    //double L_func = L + D_func*Jr;  // eq(14)
    double L_func = D_func*fabs(Jr) + fabs(Jphi) + fabs(Jtheta)/Param.qz;  // eq(16)
    double T_func = (Param.T0+Param.T1*J/Param.JT)/(1.+J/Param.JT);   // eq(15)
    return T_func*pow(L_func,-delta)*pow(SQ(Param.J0)+SQ(L_func),-0.5*(eta-delta));   // eq(13)
}


//// Hernquist DF
// Hernquist (1990)
double DF_Hernquist(double E, StructDFSpherical Param){
    // eq(4.51) of BT08 
    double GM   = GravConst*Param.Mb;
    double e    = -E*Param.a/GM;
    if(e<0.)    return 0.;
    double e12  = sqrt(e);
    double fact = 1./(sqrt(2.)*CUBE(2.*PI)*pow(GM*Param.a,1.5));
    return fact*(e12/SQ(1.-e))*((1.-2*e)*(8.*e*e-8.*e-3.)+3.*asin(e12)/sqrt(e*(1.-e)));
}

double DF_King(double E, StructDFSpherical Param){
    // eq(4.110) of BT08 
    double e    = -E;
    if(e<0.)    return 0.;
    const double rho1 = 1.4771868996688056e31; // historical density normalization in solar masses/kpc^3
    return rho1*pow(2.*PI*Param.sig2,-1.5)*(exp(e/Param.sig2)-1.);
}

