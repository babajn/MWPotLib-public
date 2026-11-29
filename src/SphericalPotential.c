// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

#include "config.h"
#include <gsl/gsl_sf_gamma.h>
#include "SphericalPotential.h"
#include "DiskPotential.h"

static double GravConst = MWPOT_G;

////// Kepler Potential
double SemiMajorAxisKepler(double L, double ecc, double Mb){
    // (3.25b) of BT08
    return SQ(L)/(GravConst*Mb*(1.-SQ(ecc)));
}

double PotKepler(double r, double Mc){
    return -GravConst*Mc/r;
}
double EnergyKepler(double L, double ecc, double Mb){
    // (3.32) of BT08
    double a = SemiMajorAxisKepler(L,ecc,Mb);
    return -0.5*GravConst*Mb/a;
}

double ForceKepler(double r, double Mc){
    if(r==0.e0) return 0.e0;
    return -GravConst*Mc/SQ(r);
}
double ForceRKepler(double R, double z, double Mc){
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForceKepler(r,Mc)*R/r;
}
double ForceZKepler(double R, double z, double Mc){
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForceKepler(r,Mc)*z/r;
}

double PeriodRadialKepler(double L, double ecc, double Mb){
    // (3.31) of BT08
    double a = SemiMajorAxisKepler(L,ecc,Mb);
    return 2.*PI*sqrt(CUBE(a)/(GravConst*Mb));
}
double PeriodAzimuthalKepler(double L, double ecc, double Mb){
    // (3.31) of BT08
    return PeriodRadialKepler(L,ecc,Mb);
}

double ActionRadialKepler(double E, double L, double Lz, double Mb){
    return ActionRadialIsochrone(E,L,Lz,Mb,0.e0);
    //// J_r; eq.(2.8) of Chiba's text 
    //return GravConst*Mb/sqrt(-2.*E) - L;
}
double ActionAzimuthalKepler(double E, double L, double Lz, double Mb){
    return ActionAzimuthalIsochrone(E,L,Lz,Mb,0.e0);
    //// J_phi; eq.(2.10) of Chiba's text 
    //return Lz;
}
double ActionLatitudinalKepler(double E, double L, double Lz, double Mb){
    return ActionLatitudinalIsochrone(E,L,Lz,Mb,0.e0);
    //// J_theta; eq.(2.9) of Chiba's text 
    //return L-fabs(Lz);
}
void ActionKepler(double E, double L, double Lz, double Mb,
                     double *Jr, double *Jphi, double *Jtheta){
    double jr, jphi, jtheta;
    ActionIsochrone(E,L,Lz,Mb,0.e0,&jr,&jphi,&jtheta);
    *Jr     = jr;
    *Jphi   = jphi;
    *Jtheta = jtheta;
    return ;
}

double FrequencyRadialKepler(double E, double L, double Lz, double Mb){
    return FrequencyRadialIsochrone(E,L,Lz,Mb,0.0);
}
double FrequencyAzimuthalKepler(double E, double L, double Lz, double Mb){
    return FrequencyAzimuthalIsochrone(E,L,Lz,Mb,0.0);
}
double FrequencyLatitudinalKepler(double E, double L, double Lz, double Mb){
    return FrequencyLatitudinalIsochrone(E,L,Lz,Mb,0.0);
}
void FrequencyKepler(double E, double L, double Lz, double Mb,
                        double *Omega_r, double *Omega_phi, double *Omega_theta){
    FrequencyIsochrone(E,L,Lz,Mb,0.e0,Omega_r,Omega_phi,Omega_theta);
}


////// Homogeneous Potential
double MrHomogeneous(double r, double Mc, double Rc){
    if(r<=Rc)   return 4.*PI*RhoHomogeneous(r,Mc,Rc)*CUBE(r)/3.;
    else        return Mc;
}

double RhoHomogeneous(double r, double Mc, double Rc){
    if(r<=Rc)   return 3.*Mc/(4.*PI*CUBE(Rc));
    else        return 0.e0;
}

double PotHomogeneous(double r, double Mc, double Rc){
    double rho0 = 3.*Mc/(4.*PI*CUBE(Rc));
    if(r<Rc)    return  2.*PI*GravConst*rho0*(SQ(r)-3.*SQ(Rc))/3.;
    else        return -4.*PI*GravConst*rho0*CUBE(Rc)/3./r;
}

double ForceHomogeneous(double r, double Mc, double Rc){
    if(r==0.e0) return 0.e0;
    return -GravConst*MrHomogeneous(r,Mc,Rc)/SQ(r);
}
double ForceRHomogeneous(double R, double z, double Mc, double Rc){
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForceHomogeneous(r,Mc,Rc)*R/r;
}
double ForceZHomogeneous(double R, double z, double Mc, double Rc){
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForceHomogeneous(r,Mc,Rc)*z/r;
}
double FrequencyHomogeneous(double r, double Mc, double Rc){
    if(r==0.e0) return sqrt(4.*PI*GravConst*RhoHomogeneous(r,Mc,Rc)/3.);
    else        return sqrt(-ForceHomogeneous(r,Mc,Rc)/r);
}
double PeriodRadialHomogeneous(double r, double Mc, double Rc){
    // (3.22) of BT08
    return PI/FrequencyHomogeneous(r,Mc,Rc);
}
double PeriodAzimuthalHomogeneous(double r, double Mc, double Rc){
    // (3.22) of BT08
    return 2.*PI/FrequencyHomogeneous(r,Mc,Rc);
}

///// Isochrone Potential 
double MrIsochrone(double r, double Mb, double Rb){
    // eq.(2.48a) of BT
    double a = sqrt(SQ(r)+SQ(Rb));
    return Mb*CUBE(r)/(a*SQ(Rb+a));
}

double RhoIsochrone(double r, double Mb, double Rb){
    // eq.(2.49) of BT
    double a = sqrt(SQ(r)+SQ(Rb));
    return Mb*(3*(Rb+a)*SQ(a)-SQ(r)*(Rb+3*a))/(4.0*PI*CUBE(Rb+a)*CUBE(a));
}

double PotIsochrone(double r, double Mb, double Rb){
    // eq.(2.47) of BT
    return -GravConst*Mb/(Rb+sqrt(SQ(r)+SQ(Rb)));
}

double ForceIsochrone(double r, double Mb, double Rb){
    // eq.(2.48a) of BT
    //double a = sqrt(SQ(r)+SQ(Rb));
    //return -GravConst*Mb*r/(a*SQ(Rb+a));
    if(r==0.e0) return 0.e0;
    return -GravConst*MrIsochrone(r,Mb,Rb)/SQ(r);
}
double ForceRIsochrone(double R, double z, double Mb, double Rb){
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForceIsochrone(r,Mb,Rb)*R/r;
}
double ForceZIsochrone(double R, double z, double Mb, double Rb){
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForceIsochrone(r,Mb,Rb)*z/r;
}

double PeriodRadialIsochrone(double L, double E, double Mb, double Rb){
    // (3.39b) of BT08
    // depend on E but not L -- this unique property gives the isochrone its name. 
    return 2.*PI*GravConst*Mb*pow(-2.*E,-1.5);    
}
double PeriodAzimuthalIsochrone(double L, double E, double Mb, double Rb){
    // (3.42) of BT08
    double lm = sqrt(SQ(L)+4.*GravConst*Mb*Rb);
    return PeriodRadialIsochrone(L,E,Mb,Rb)*2.*lm/(fabs(L)+lm);
}

double ActionRadialIsochrone(double E, double L, double Lz, double Mb, double Rb){
    // (3.225) of BT08
    return GravConst*Mb/sqrt(-2.*E) - 0.5*(L+sqrt(SQ(L)+4.*GravConst*Mb*Rb));
}
double ActionAzimuthalIsochrone(double E, double L, double Lz, double Mb, double Rb){
    // (3.221) of BT08
    return Lz;
}
double ActionLatitudinalIsochrone(double E, double L, double Lz, double Mb, double Rb){
    // (3.223) of BT08
    return L-fabs(Lz);
}
void ActionIsochrone(double E, double L, double Lz, double Mb, double Rb, double *Jr, double *Jphi, double *Jtheta){
    // (3.221)(3.223)(3.225) of BT08
    *Jr     = ActionRadialIsochrone(E,L,Lz,Mb,Rb);
    *Jphi   = ActionAzimuthalIsochrone(E,L,Lz,Mb,Rb);
    *Jtheta = ActionLatitudinalIsochrone(E,L,Lz,Mb,Rb);
    return ;
}

double FrequencyRadialIsochrone(double E, double L, double Lz, double Mb, double Rb){
    // (3.226b) of BT08
    double Jr = ActionRadialIsochrone(E,L,Lz,Mb,Rb);
    return SQ(GravConst*Mb)/CUBE(Jr+0.5*(L+sqrt(SQ(L)+4.*GravConst*Mb*Rb)));
}
double FrequencyAzimuthalIsochrone(double E, double L, double Lz, double Mb, double Rb){
    // (3.226b) of BT08
    return Sign(Lz)*FrequencyLatitudinalIsochrone(E,L,Lz,Mb,Rb);
}
double FrequencyLatitudinalIsochrone(double E, double L, double Lz, double Mb, double Rb){
    // (3.226b) of BT08
    return 0.5*FrequencyRadialIsochrone(E,L,Lz,Mb,Rb)*(1.+L/sqrt(SQ(L)+4.*GravConst*Mb*Rb));
}
void FrequencyIsochrone(double E, double L, double Lz, double Mb, double Rb, double *Omega_r, double *Omega_phi, double *Omega_theta){
    *Omega_r     = FrequencyRadialIsochrone(E,L,Lz,Mb,Rb);
    *Omega_theta = 0.5*(*Omega_r)*(1.+L/sqrt(SQ(L)+4.*GravConst*Mb*Rb));
    *Omega_phi   = Sign(Lz)*(*Omega_theta);
    return ;
}


////// Plummer Potential
double MrPlummer(double r, double Mc, double Rc){
    if(Mc==0.e0)    return 0.e0;
    double x = r/Rc;
    return Mc*CUBE(x)*pow(1+SQ(x),-1.5);
}

double RhoPlummer(double r, double Mc, double Rc){
    if(Mc==0.e0)    return 0.e0;
    double rho0 = 3.0*Mc*IPI/(4.0*CUBE(Rc));
    return rho0*pow(1+SQ(r/Rc),-2.5);
}

double PotPlummer(double r, double Mc, double Rc){
    if(Mc==0.e0)    return 0.e0;
    return -GravConst*Mc/sqrt(SQ(r)+SQ(Rc));
}

double ForcePlummer(double r, double Mc, double Rc){
    if(Mc==0.e0)    return 0.e0;
    if(r==0.e0) return 0.e0;
    return -GravConst*MrPlummer(r,Mc,Rc)/SQ(r);
    //return -GravConst*Mc*r*pow(SQ(r)+SQ(Rc),-1.5);
}
double ForceRPlummer(double R, double z, double Mc, double Rc){
    if(Mc==0.e0)    return 0.e0;
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForcePlummer(r,Mc,Rc)*R/r;
}
double ForceZPlummer(double R, double z, double Mc, double Rc){
    if(Mc==0.e0)    return 0.e0;
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForcePlummer(r,Mc,Rc)*z/r;
}


////// Modified Hubble model
double MrModifiedHubble(double r, double rho0, double Rc){
    // eq.(2.56) of BT08
    if(rho0==0.e0)    return 0.e0;
    return 4.*PI*CUBE(Rc)*rho0*(log(r/Rc+sqrt(1.+SQ(r/Rc)))-(r/Rc)/sqrt(1.+SQ(r/Rc)));
}
double RhoModifiedHubble(double r, double rho0, double Rc){
    // eq.(2.53) of BT08
    if(rho0==0.e0)    return 0.e0;
    return rho0*pow(1.+SQ(r/Rc),-1.5);
}
double PotModifiedHubble(double r, double rho0, double Rc){
    // eq.(2.57) of BT08
    if(rho0==0.e0)    return 0.e0;
    double x = r/Rc;
    double ratio = x==0.e0 ? 1.e0 : asinh(x)/x;
    return -4.*PI*GravConst*rho0*SQ(Rc)*ratio;
}
double ForceModifiedHubble(double r, double rho0, double Rc){
    if(rho0==0.e0)    return 0.e0;
    if(r==0.e0) return 0.e0;
    return -GravConst*MrModifiedHubble(r,rho0,Rc)/SQ(r);
}
double ForceRModifiedHubble(double R, double z, double rho0, double Rc){
    if(rho0==0.e0)    return 0.e0;
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForceModifiedHubble(r,rho0,Rc)*R/r;
}
double ForceZModifiedHubble(double R, double z, double rho0, double Rc){
    if(rho0==0.e0)    return 0.e0;
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForceModifiedHubble(r,rho0,Rc)*z/r;
}


////// Burkert sphere (1995)
double MrBurkert(double r, double Mc, double Rc){
    return 0.e0;
}

double RhoBurkert(double r, double Mc, double Rc){
    double x = r/Rc;
    double rho0 = 0.e0;
    return rho0/((1.0+x)*(1.0+SQ(x)));
}

double PotBurkert(double r, double Mc, double Rc){
    return 0.e0;
}

double ForceBurkert(double r, double Mc, double Rc){
    if(r==0.e0) return 0.e0;
    return -GravConst*MrBurkert(r,Mc,Rc)/SQ(r);
}
double ForceRBurkert(double R, double z, double Mc, double Rc){
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForceBurkert(r,Mc,Rc)*R/r;
}
double ForceZBurkert(double R, double z, double Mc, double Rc){
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForceBurkert(r,Mc,Rc)*z/r;
}


////// Power-Law Potential
static double MrPowerLawBody(double r, double Mc, double Rc, double alpha){
    return 4.*PI*CUBE(Rc)*pow(Rc/r,alpha-3.)/(3.-alpha);
}
double MrPowerLaw(double r, double Mc, double Rc, double alpha){
    // eq(2.60) of BT08
    double rho0 = RhoPowerLaw(r,Mc,Rc,alpha);
    return rho0*MrPowerLawBody(r,Mc,Rc,alpha);
    //return 4.*PI*rho0*CUBE(Rc)*pow(Rc/r,alpha-3.)/(3.-alpha);
}

double RhoPowerLaw(double r, double Mc, double Rc, double alpha){
    // eq(2.58) of BT08
    double mr = MrPowerLawBody(Rc,Mc,Rc,alpha); // = M(<Rc)/rho0
    return (Mc/mr)*pow(Rc/r,alpha);
}

double PotPowerLaw(double r, double Mc, double Rc, double alpha){
    // eq(2.62) of BT08
    double rho0 = RhoPowerLaw(r,Mc,Rc,alpha);
    return -4.*PI*GravConst*rho0*SQ(Rc)*pow(Rc/r,alpha-2.)/(3.-alpha)/(2.-alpha);
}

double ForcePowerLaw(double r, double Mc, double Rc, double alpha){
    // eq(2.61) of BT08
    if(r==0.e0) return 0.e0;
    return -GravConst*MrPowerLaw(r,Mc,Rc,alpha)/SQ(r);
}
double ForceRPowerLaw(double R, double z, double Mc, double Rc, double alpha){
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForcePowerLaw(r,Mc,Rc,alpha)*R/r;
}
double ForceZPowerLaw(double R, double z, double Mc, double Rc, double alpha){
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForcePowerLaw(r,Mc,Rc,alpha)*z/r;
}


////// Truncated Power-Law Potential
static double LowerIncompleteGamma(double a, double x){
    return gsl_sf_gamma_inc_P(a,x)*gsl_sf_gamma(a);
}
static double GetAmp(double Mc, double Rc, double alpha){
    double xmax = 1.e+2;
    double M = 2.0*PI*pow(Rc,3.0-alpha)*LowerIncompleteGamma(1.5-0.5*alpha,xmax);
    return Mc/M;
}
double MrTruncatedPowerLaw(double r, double Mc, double Rc, double alpha){
    double amp = GetAmp(Mc,Rc,alpha);
    return 2.0*PI*amp*pow(Rc,3.0-alpha)*LowerIncompleteGamma(1.5-0.5*alpha,SQ(r/Rc));
    //return Mc*LowerIncompleteGamma(1.5-0.5*alpha,SQ(r/Rc));
}

double RhoTruncatedPowerLaw(double r, double Mc, double Rc, double alpha){
    double amp = GetAmp(Mc,Rc,alpha);
    return amp*pow(r,-alpha)*exp(-SQ(r/Rc));
}

double PotTruncatedPowerLaw(double r, double Mc, double Rc, double alpha){
    if(Mc==0.e0) return 0.e0;
    if(r==0.e0 && alpha>=2.0) return copysign(INFINITY,-Mc);
    double amp = GetAmp(Mc,Rc,alpha);
    double x = SQ(r/Rc);
    double pot_int = r==0.e0 ? 0.e0 : pow(Rc,3.0-alpha)*LowerIncompleteGamma(1.5-0.5*alpha,x)/r;
    double pot_ext = pow(Rc,2.0-alpha)*gsl_sf_gamma_inc(1.0-0.5*alpha,x);
    return -2.0*PI*GravConst*amp*(pot_int + pot_ext);
}

double ForceTruncatedPowerLaw(double r, double Mc, double Rc, double alpha){
    if(r==0.e0) return 0.e0;
    return -GravConst*MrTruncatedPowerLaw(r,Mc,Rc,alpha)/SQ(r);
}
double ForceRTruncatedPowerLaw(double R, double z, double Mc, double Rc, double alpha){
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForceTruncatedPowerLaw(r,Mc,Rc,alpha)*R/r;
}
double ForceZTruncatedPowerLaw(double R, double z, double Mc, double Rc, double alpha){
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForceTruncatedPowerLaw(r,Mc,Rc,alpha)*z/r;
}



///// Hernquist Potential (1990)
double MrHernquist(double r, double Mb, double Rb){
    return Mb*SQ(r/(r + Rb));
}

double RhoHernquist_0(double Mb, double Rb){
    return Mb/(2.0*PI*CUBE(Rb));
}

double RhoHernquist(double r, double Mb, double Rb){
    return (0.5*Mb/PI)*(Rb/r)/CUBE(r + Rb);
}

double SigvHernquist(double r, double Mb, double Rb){
    // eq.(10) of Hernquist (1990)
    double x = r/Rb;
    double sig2 = (GravConst*Mb/(12.*Rb))*(12.*x*CUBE(x+1.)*log((x+1)/x)-(25.+52.*x+42.*SQ(x)+12.*CUBE(x))*x/(x+1));
    return sqrt(sig2);
}

double PotHernquist(double r, double Mb, double Rb){
    return -GravConst*Mb/(r + Rb);
}

double ForceHernquist(double r, double Mb, double Rb){
    if(r==0.e0) return 0.e0;
    return -GravConst*MrHernquist(r,Mb,Rb)/SQ(r);
    //return -GravConst*Mb/SQ(r + Rb);
}
double ForceRHernquist(double R, double z, double Mb, double Rb){
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForceHernquist(r,Mb,Rb)*R/r;
}
double ForceZHernquist(double R, double z, double Mb, double Rb){
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForceHernquist(r,Mb,Rb)*z/r;
}


///// Hernquist Profile (see Hernquist 1993)
double MrHernquistQ(double R, double z, double Mb, double Rmj, double Rmn){
    double m = sqrt(SQ(R/Rmj)+SQ(z/Rmn));
    return Mb*SQ(m/(1+m));
}

double RhoHernquistQ(double R, double z, double Mb, double Rmj, double Rmn){
    double m = sqrt(SQ(R/Rmj)+SQ(z/Rmn));
    return 0.5*Mb/(PI*Rmj*SQ(Rmn)*m*CUBE(1+m));
}


double HernquistScaleLengthFromNFW(double Rs, double Cnfw){
    // ref. eq.(2) of Springel et al. (2005)
    return Rs*sqrt(2.0*(log(1+Cnfw)-Cnfw/(1+Cnfw)));
}

double NFWScaleLengthFromHernquits(double Rb, double Cnfw){
    // ref. eq.(2) of Springel et al. (2005)
    return Rb/sqrt(2.0*(log(1+Cnfw)-Cnfw/(1+Cnfw)));
}


///// NFW Halo (1997)
static double Fnfw( double y ){
    if(fabs(y)<1.e-4)
        return SQ(y)*(0.5 + y*(-2./3. + y*(0.75 - 0.8*y)));
    return log1p(y) - y/(1.0+y);
}

static double NFWLogRatio(double x){
    return x==0.e0 ? 1.e0 : log1p(x)/x;
}

double Cnfw_Bullock01(double Mh, double zf){
    double Cnfw0 = 11;
    const double reference_mass = 5.0278543128934293e-32; // historical mass normalization in solar masses
    return Cnfw0*pow(Mh/reference_mass, 0.15)/(1.0 + zf);
}

double MrNFW(double r, double Mh, double Rh, double Cnfw){
    return Mh*Fnfw(Cnfw*r/Rh)/Fnfw(Cnfw);
}

double RhoNFW_0(double Mh, double Rh, double Cnfw){
    double Rs = Rh/Cnfw;
    return Mh/(4.0*PI*CUBE(Rs)*Fnfw(Cnfw));
}

double RhoNFW(double r, double Mh, double Rh, double Cnfw){
    double Rs = Rh/Cnfw;
    double x = r/Rs;
    double fact = Mh/(4.0*PI*CUBE(Rs)*Fnfw(Cnfw));
    return fact/(x*SQ(1+x));
}

double Vcdm2NFW(double r, double Mh, double Rh, double Cnfw){
    return GravConst*MrNFW(r,Mh,Rh,Cnfw)/r;
}

double SigvNFW(double r, double Mh, double Rh, double Cnfw){
    double Rb = HernquistScaleLengthFromNFW(Rh/Cnfw,Cnfw);
    return SigvHernquist(r,Mh,Rb);
}

double PotNFW(double r, double Mh, double Rh, double Cnfw){
    if(Mh==0.e0) return 0.e0;
    double Rs = Rh/Cnfw;
    return -GravConst*Mh/(Rs*Fnfw(Cnfw))*NFWLogRatio(r/Rs);
}

double ForceNFW(double r, double Mh, double Rh, double Cnfw){
    if(r==0.e0) return 0.e0;
    return -GravConst*MrNFW(r,Mh,Rh,Cnfw)/SQ(r);
}
double ForceRNFW(double R, double z, double Mh, double Rh, double Cnfw){
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForceNFW(r,Mh,Rh,Cnfw)*R/r;
}
double ForceZNFW(double R, double z, double Mh, double Rh, double Cnfw){
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForceNFW(r,Mh,Rh,Cnfw)*z/r;
}

double MrNFW_Rs(double r, double Mh, double Rs){
    return Mh*Fnfw(r/Rs);
}

double RhoNFW_Rs(double r, double Mh, double Rs){
    //// eq.(24) of Irrgang et al. 2013
    return Mh/(4.0*PI*SQ(Rs+r)*r);
}

double PotNFW_Rs(double r, double Mh, double Rs){
    // eq.(25) of Irrgang et al. 2013
    if(Mh==0.e0) return 0.e0;
    return -(GravConst*Mh/Rs)*(NFWLogRatio(r/Rs)-NFWLogRatio(5.3));
}

double Vcdm2NFW_Rs(double r, double Mh, double Rs){
    return GravConst*MrNFW_Rs(r,Mh,Rs)/r;
}

//double SigvNFW_Rs(double r, double Mh, double Rs){
//    // eq.(2) Dehnen et al. 2006 for a power-law rho & Vcir case
//    // alpha = 0 (flat CR), beta = 0 (isotropic) 
//    //return 0.53*sqrt(Vcdm2NFW_Rs(r,Mh,Rs)); // for gamma = 3.5
//    return sqrt(Vcdm2NFW_Rs(Rs,Mh,Rs)/3.0);  // for NFW
//}

double ForceNFW_Rs(double r, double Mh, double Rs){
    if(r==0.e0) return 0.e0;
    return -GravConst*MrNFW_Rs(r,Mh,Rs)/SQ(r);
}
double ForceRNFW_Rs(double R, double z, double Mh, double Rs){
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForceNFW_Rs(r,Mh,Rs)*R/r;
}
double ForceZNFW_Rs(double R, double z, double Mh, double Rs){
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForceNFW_Rs(r,Mh,Rs)*z/r;
}


////// Logarithmic potential
double MrLogarithmic(double r, double Vh, double Rh){
    fprintf(stderr,"Error: MrLogarithmic \n");
    exit(1);
    return 0.e0;
}

double RhoLogarithmic(double r, double Vh, double Rh){
    // q=1 in eq.(2.71c) of BT
    double r2  = SQ(r);
    double Rh2 = SQ(Rh);
    return (0.25*SQ(Vh)/(PI*GravConst))*(r2+3*Rh2)/SQ(Rh2+r2);
}

double PotLogarithmic(double r, double Vh, double Rh){
    // q=1 in eq.(2.71a) of BT
    double PotMax = 0.5*SQ(Vh)*log(SQ(1.e+3*MWPOT_KPC)+SQ(Rh));
    return 0.5*SQ(Vh)*log(SQ(r)+SQ(Rh)) - PotMax;
}
double ForceLogarithmic(double r, double Vh, double Rh){
    if(r==0.e0) return 0.e0;
    return -SQ(Vh)*r/(SQ(r)+SQ(Rh));
}
double ForceRLogarithmic(double R, double z, double Vh, double Rh){
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForceLogarithmic(r,Vh,Rh)*R/r;
}
double ForceZLogarithmic(double R, double z, double Vh, double Rh){
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForceLogarithmic(r,Vh,Rh)*z/r;
}

////// Logarithmic potential (flattened)
double RhoLogarithmicQ(double R, double z, double Vh, double Rh, double q){
    return RhoBinneyLogarithmicDisk(R,z,Vh,Rh,q);
    //if(q>1.0){
    //    fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
    //    exit(1);
    //}
    //// eq.(2.71c) of BT
    //double R2 = SQ(R);
    //double z2 = SQ(z);
    //double Rh2 = SQ(Rh);
    //double q2 = SQ(q), invq2 = 1.e0/q2;
    //return (0.25*SQ(Vh)/(PI*GravConst*q2))*(R2+(2*q2+1)*Rh2+(2-invq2)*z2)/SQ(Rh2+R2+z2*invq2);
}
double PotLogarithmicQ(double R, double z,  double Vh, double Rh, double q){
    return PotBinneyLogarithmicDisk(R,z,Vh,Rh,q);
    //// eq.(2.71a) of BT
    //if(q>1.0){
    //    fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
    //    exit(1);
    //}
    //double R2 = SQ(R);
    //double z2 = SQ(z);
    //double Rh2 = SQ(Rh);
    //double q2 = SQ(q), invq2 = 1.e0/q2;
    //double PotMax = 0.5*SQ(Vh)*log(Rh2+SQ(1.e+3*MWPOT_KPC)+z2*invq2);
    //return 0.5*SQ(Vh)*log(Rh2+R2+z2*invq2) - PotMax;
}
double ForceRLogarithmicQ(double R, double z, double Vh, double Rh, double q){
    return ForceRBinneyLogarithmicDisk(R,z,Vh,Rh,q);
    //if(q>1.0){
    //    fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
    //    exit(1);
    //}
    //if(R==0.e0) return 0.e0;
    //return -R*SQ(Vh)/(SQ(Rh)+SQ(R)+SQ(z/q));
}
double ForceZLogarithmicQ(double R, double z, double Vh, double Rh, double q){
    return ForceZBinneyLogarithmicDisk(R,z,Vh,Rh,q);
    //if(q>1.0){
    //    fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
    //    exit(1);
    //}
    //if(R==0.e0) return 0.e0;
    //return -z*SQ(Vh/q)/(SQ(Rh)+SQ(R)+SQ(z/q));
}

////// Allen & Martos (1986) potential
#define LAMBDA (200*MWPOT_KPC)
#define gamm (2.0)
#define gm1  (gamm-1.0)
double MrAM1986(double r, double Mh, double Rh){
    double x = r/Rh;
    return Mh*pow(x,gamm)/(1+pow(x,gamm-1));  
}

double RhoAM1986(double r, double Mh, double Rh){
    double x = r/Rh;
    double xgm1 = pow(x,gm1);
    return Mh*xgm1*(xgm1+gamm)/(4.0*PI*Rh*SQ(r*(1+xgm1)));
}

double PotAM1986(double r, double Mh, double Rh){
    double xgm1 = pow(r/Rh,gm1);
    double Lgm1 = pow(LAMBDA/Rh,gm1);
    return GravConst*(Mh/Rh)*((log((1+xgm1)/(1+Lgm1)))/gm1 - Lgm1/(1+Lgm1));
}

double ForceAM1986(double r, double Mh, double Rh){
    if(r==0.e0) return 0.e0;
    return -GravConst*Mh*pow(r,gm1-1)/(pow(Rh,gamm)*(1+pow(r/Rh,gm1)));
}
double ForceRAM1986(double R, double z, double Mh, double Rh){
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForceAM1986(r,Mh,Rh)*R/r;
}
double ForceZAM1986(double R, double z, double Mh, double Rh){
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForceAM1986(r,Mh,Rh)*z/r;
}


////// Allen & Santillan (1991) potential
double MrAS1991(double r, double Mh, double Rh){
    double x = r/Rh;
    return Mh*pow(x,2.02)/(1+pow(x,1.02));
}

double RhoAS1991(double r, double Mh, double Rh){
    double fact = Mh/(4.0*PI*Rh*SQ(r));
    double x102 = pow(r/Rh,1.02);
    return fact*x102*(2.02+x102)/SQ(1+x102);
}

double PotAS1991(double r, double Mh, double Rh){
    double Rh102 = 1.02*Rh;
    double x102 = pow(r/Rh,1.02);
    if(r==0.e0) return 0.e0;
    return -GravConst*MrAS1991(r,Mh,Rh)/r - GravConst*(Mh/Rh102)*(-1.02/(1+x102)+log(1+x102)); 
}

double ForceAS1991(double r, double Mh, double Rh){
    return 0.e0;
    //double Rh102 = 1.02*Rh;
    //double x102 = pow(r/Rh,1.02);
    //double x202 = pow(r/Rh,2.02);
    //double dMh = 2.02*x202/(r*(1+x102)) - x202*x102/(r*SQ(1+x102)); 
    //return - GravConst*Mh/SQ(r) 
    //       + GravConst*Mh*dMh/r;
    //       +(GravConst*Mh/Rh102)*(SQ(1.02)*x102/r/SQ(1+x102) + x102/r/(1+x102));
}

double ForceRAS1991(double R, double z, double Mh, double Rh){
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForceAS1991(r,Mh,Rh)*R/r;
}
   
double ForceZAS1991(double R, double z, double Mh, double Rh){
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForceAS1991(r,Mh,Rh)*z/r;
}


////// Wilkinson & Evans (1999) potential
double RhoWE1999(double r, double Mh, double Rh){
    return Mh*SQ(Rh)/(4.0*PI*SQ(r)*pow(SQ(r)+SQ(Rh),1.5));
}

double PotWE1999(double r, double Mh, double Rh){
    return -GravConst*(Mh/Rh)*log((Rh+sqrt(SQ(r)+SQ(Rh)))/r);
}

double ForceWE1999(double r, double Mh, double Rh){
    if(r==0.e0) return 0.e0;
    return -GravConst*Mh/(r*sqrt(SQ(r)+SQ(Rh)));
}
double ForceRWE1999(double R, double z, double Mh, double Rh){
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForceWE1999(r,Mh,Rh)*R/r;
}
double ForceZWE1999(double R, double z, double Mh, double Rh){
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForceWE1999(r,Mh,Rh)*z/r;
}
