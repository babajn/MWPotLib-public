// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

#include "config.h"
#include <gsl/gsl_poly.h>
#include <gsl/gsl_sf_bessel.h>
#include <gsl/gsl_sf_erf.h>
#include <gsl/gsl_sf_gegenbauer.h>
#include <gsl/gsl_sf_legendre.h>
#include <gsl/gsl_sf_gamma.h>
#include <gsl/gsl_sf_ellint.h>
#include "SpecialFunctions.h"

int KroneckerDelt(int i, int j){
   if(i==j) return 1;
   else     return 0;
}

// Factorials; n! = Gamma(n+1)
double Factorial(int n){
    if(n<0) return 0.e0;
    return gsl_sf_fact(n);
}

// Gamma Functions
double GammaFunc(double x){
    return gsl_sf_gamma(x);
}

// Legendre Polynomials
double LegendreFunc(int l, double x){
    return gsl_sf_legendre_Pl(l,x);
}

// Associated Legendre Polynomials
double AssociatedLegendreFunc(int l, int m, double x){
    // eq.(C36)(C41) of BT08
    if(fabs(m)>l||l<0)   return 0.e0;
    return gsl_sf_legendre_Plm(l,m,x);
    //return pow(-1,m)*gsl_sf_legendre_Plm(l,m,x);    // ??
}
double AssociatedLegendreFunc_deriv(int l, int m, double x){
    if(fabs(x)==1.e0) x = nextafter(x,0.e0);
    double Plm   = AssociatedLegendreFunc(l,m  ,x);
    double Plmp1 = AssociatedLegendreFunc(l,m+1,x);
    double sin2 = (1.-x)*(1.+x);
    return -Plmp1/sqrt(sin2) - Plm*m*x/sin2;
}

double AssociatedLegendreFuncNormalized(int l, int m, double x){
    return AssociatedLegendreFunc(l,m,x)*sqrt((l+0.5)*Factorial(l-m)/Factorial(l+m));
}
double AssociatedLegendreFuncNormalized_deriv(int l, int m, double x){
    return AssociatedLegendreFunc_deriv(l,m,x)*sqrt((l+0.5)*Factorial(l-m)/Factorial(l+m));
}

double SphecialHarmonicsFunc(int l, int m, double x){
    // eq.(C42) of BT08
    // sqrt((2*l+1)/4*pi)*sqrt((l-m)!/(l+m)!)*P_lm(x)
    //return gsl_sf_legendre_sphPlm(l,m,x);
    return sqrt(((2*l+1)/(4.*PI))*Factorial(l-m)/Factorial(l+m))*AssociatedLegendreFunc(l,m,x);
}
double SphecialHarmonicsFunc_deriv(int l, int m, double x){
    return sqrt(((2*l+1)/(4.*PI))*Factorial(l-m)/Factorial(l+m))*AssociatedLegendreFunc_deriv(l,m,x);
}

double SphecialHarmonicsFuncYlm_cos(int l, int m, double theta, double phi){
    // sqrt((2*l+1)/4*pi)*sqrt((l-m)!/(l+m)!)*P_lm(x)*cos(m*phi)
    //return gsl_sf_legendre_sphPlm(l,m,cos(theta))*cos(m*phi);
    return SphecialHarmonicsFunc(l,m,cos(theta))*cos(m*phi);
}
double SphecialHarmonicsFuncYlm_cos_deriv_phi(int l, int m, double theta, double phi){
    return -m*SphecialHarmonicsFunc(l,m,cos(theta))*sin(m*phi);
}
double SphecialHarmonicsFuncYlm_cos_deriv_theta(int l, int m, double theta, double phi){
    return -sin(theta)*SphecialHarmonicsFunc_deriv(l,m,cos(theta))*cos(m*phi);
}

double SphecialHarmonicsFuncYlm_sin(int l, int m, double theta, double phi){
    // sqrt((2*l+1)/4*pi)*sqrt((l-m)!/(l+m)!)*P_lm(x)*sin(m*phi)
    //return gsl_sf_legendre_sphPlm(l,m,cos(theta))*sin(m*phi);
    return SphecialHarmonicsFunc(l,m,cos(theta))*sin(m*phi);
}
double SphecialHarmonicsFuncYlm_sin_deriv_phi(int l, int m, double theta, double phi){
    return m*SphecialHarmonicsFunc(l,m,cos(theta))*cos(m*phi);
}
double SphecialHarmonicsFuncYlm_sin_deriv_theta(int l, int m, double theta, double phi){
    return -sin(theta)*SphecialHarmonicsFunc_deriv(l,m,cos(theta))*sin(m*phi);
}


// Gegenbauer Functions, C_n^(lambda)(x)
double GegenbauerFunc(int n, double lambda, double x){
    if(n<0||lambda<-0.5)    return 0.e0;
    //exit(1);
    return gsl_sf_gegenpoly_n(n,lambda,x);
}

//Regular Cylindrical Bessel Functions
double BesselFuncJ(int n, double x){
    return gsl_sf_bessel_Jn(n,x);
}

// Regular Modified Cylindrical Bessel Functions
double ModifiedBesselI(int n, double x){
    return gsl_sf_bessel_In(n,x); 
}

double ModifiedBesselI0(double x){
    return gsl_sf_bessel_I0(x); 
}

double ModifiedBesselI1(double x){
    return gsl_sf_bessel_I1(x); 
}

// Irregular Modified Cylindrical Bessel Functions
double ModifiedBesselK(int n, double x){
    return gsl_sf_bessel_Kn(n,x); 
}

double ModifiedBesselK0(double x){
    return gsl_sf_bessel_K0(x);
}

double ModifiedBesselK1(double x){
    return gsl_sf_bessel_K1(x);
}

// Complete Ellipitic Integrals
double CompleteEllipticIntegralFirstKindK(double k){
    return 0.0;
}
    
double CompleteEllipticIntegralSecondKindE(double k){
    return 0.0;
}

// Incomplete Ellipitic Integrals
double IncompleteEllipticIntegralFirstKindF(double x, double k){
    return gsl_sf_ellint_F(x,k,GSL_PREC_DOUBLE);
}
    
double IncompleteEllipticIntegralSecondKindE(double x, double k){
    return gsl_sf_ellint_E(x,k,GSL_PREC_DOUBLE);
}
