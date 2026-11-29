// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

#include "config.h"
#include "SpecialFunctions.h"
#include "MultipoleExpansion.h"

#include <gsl/gsl_interp.h>
#include <gsl/gsl_spline.h>

//#define ME_L_MAX    (6)
//#define ME_L_MAX    (10)
static int ME_L_MAX = 10;
static int ME_M_MAX = 10;
#define Offset (ME_L_MAX)

static gsl_interp_accel *RadiusAccess;
static double ME_RMIN_NATIVE, ME_RMAX_NATIVE; // physical radial cutoffs
static double ME_RMIN, ME_RMAX;         // dimensionless table endpoints
static double ME_RUNIT;             // characteristic radius in native length units
static const double ME_DENSITY_UNIT = MWPOT_MSUN/CUBE(MWPOT_PC); // characteristic density in native units
static gsl_spline ***rhoAccess_cos;
static gsl_spline ***rhoAccess_sin;
static gsl_spline ***potIntAccess_cos;
static gsl_spline ***potIntAccess_sin;
static gsl_spline ***potExtAccess_cos;
static gsl_spline ***potExtAccess_sin;

double InterpolateValue(double x, gsl_interp_accel *XAccess, gsl_spline *SplineAccess){
    return gsl_spline_eval(SplineAccess, x, XAccess);
}

static double Rho_cos(double r, int l, int m){
    // eq(2.94) ot BT08
    return InterpolateValue(r,RadiusAccess,rhoAccess_cos[l][Offset+m]);
}
static double Rho_sin(double r, int l, int m){
    // eq(2.94) ot BT08
    return InterpolateValue(r,RadiusAccess,rhoAccess_sin[l][Offset+m]);
}

static double PotInt_cos(double r, int l, int m){
    // eq(2.245) ot BT08
    return InterpolateValue(r,RadiusAccess,potIntAccess_cos[l][Offset+m]);
}
static double PotInt_sin(double r, int l, int m){
    // eq(2.245) ot BT08
    return InterpolateValue(r,RadiusAccess,potIntAccess_sin[l][Offset+m]);
}

static double PotExt_cos(double r, int l, int m){
    // eq(2.245) ot BT08
    return InterpolateValue(r,RadiusAccess,potExtAccess_cos[l][Offset+m]);
}
static double PotExt_sin(double r, int l, int m){
    // eq(2.245) ot BT08
    return InterpolateValue(r,RadiusAccess,potExtAccess_sin[l][Offset+m]);
}

//static double Qlm_cos(double r, int l, int m){
//    // eq(2.245) ot BT08
//    return PotExt_cos(r,l,m)*pow(r,-l-1) + PotInt_cos(r,l,m)*pow(r,l);
//}
//static double Qlm_sin(double r, int l, int m){
//    // eq(2.245) ot BT08
//    return PotExt_sin(r,l,m)*pow(r,-l-1) + PotInt_sin(r,l,m)*pow(r,l);
//}

static void Ylm(int l, int m, double phi, double cos_theta, double *Ylm_cos, double *Ylm_sin){
    double Nlm = sqrt(((l+0.5)/(2.*PI))*Factorial(l-fabs(m))/Factorial(l+fabs(m)));
    double Plm = AssociatedLegendreFunc(l,fabs(m),cos_theta);
    if(m>=0){
        *Ylm_cos = Nlm*Plm*cos(m*phi);
        *Ylm_sin = Nlm*Plm*sin(m*phi);
        return ;
    }else{
        // using Y(l,-m) = (-1)^m Y(l,m)* 
        *Ylm_cos = Nlm*Plm*cos(-m*phi)*pow(-1,-m);
        *Ylm_sin = Nlm*Plm*sin(-m*phi)*pow(-1,-m);
        return ;
    }
}
static double Ylm_cos(int l, int m, double phi, double cos_theta){
    // Y(l,-m) = (-1)^m Y(l,m)* 
    double Nlm = sqrt(((l+0.5)/(2.*PI))*Factorial(l-fabs(m))/Factorial(l+fabs(m)));
    double Plm = AssociatedLegendreFunc(l,fabs(m),cos_theta);
    if(m>=0)    return Nlm*Plm*cos(m*phi);
    else        return Nlm*Plm*cos(-m*phi)*pow(-1,-m);
}
static double Ylm_sin(int l, int m, double phi, double cos_theta){
    // Y(l,-m) = (-1)^m Y(l,m)* 
    double Nlm = sqrt(((l+0.5)/(2.*PI))*Factorial(l-fabs(m))/Factorial(l+fabs(m)));
    double Plm = AssociatedLegendreFunc(l,fabs(m),cos_theta);
    if(m>=0)    return Nlm*Plm*sin(m*phi);
    else        return Nlm*Plm*sin(-m*phi)*pow(-1,-m);
}
static double Ylm_cos_deriv_phi(int l, int m, double phi, double cos_theta){
    // im*Y(l,m);
    //return -m*Ylm_sin(l,m,phi,cos_theta);
    if(m>=0)    return -m*Ylm_sin(l,m,phi,cos_theta);
    else        return pow(-1,m)*(m)*Ylm_sin(l,-m,phi,cos_theta);
}
static double Ylm_sin_deriv_phi(int l, int m, double phi, double cos_theta){
    // im*Y(l,m);
    //return m*Ylm_cos(l,m,phi,cos_theta);
    if(m>=0)    return  m*Ylm_cos(l,m,phi,cos_theta);
    else        return -pow(-1,m)*(m)*Ylm_cos(l,-m,phi,cos_theta);
}
static double Ylm_cos_deriv_theta(int l, int m, double phi, double cos_theta){
    //return 0.0;
    double Nlm = sqrt(((l+0.5)/(2.*PI))*Factorial(l-fabs(m))/Factorial(l+fabs(m)));
    double Plm = AssociatedLegendreFunc_deriv(l,fabs(m),cos_theta)*(-sqrt(1.-SQ(cos_theta)));
    if(m>=0)    return Nlm*Plm*cos(m*phi);
    else        return Nlm*Plm*cos(-m*phi)*pow(-1,-m);
}
static double Ylm_sin_deriv_theta(int l, int m, double phi, double cos_theta){
    //return 0.0;
    double Nlm = sqrt(((l+0.5)/(2.*PI))*Factorial(l-fabs(m))/Factorial(l+fabs(m)));
    double Plm = AssociatedLegendreFunc_deriv(l,fabs(m),cos_theta)*(-sqrt(1.-SQ(cos_theta)));
    if(m>=0)    return Nlm*Plm*sin(m*phi);
    else        return Nlm*Plm*sin(-m*phi)*pow(-1,-m);
}

static bool first = true;
void ResetMultipoleExpansion(void){
    if(MPIGetMyID() == MPI_ROOT_RANK)
        fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
    first = true;
    return ;
}
void InitializeMultipoleExpansion(int lmax, int mmax, double rlim[], double dlnrad, double dphi, double dcos, double(*rho_fun)(double r, double phi, double theta)){    
    if(MPIGetMyID() == MPI_ROOT_RANK)
        fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);

    if(first!=true){
        fprintf(stderr,"To reset Multipole expansion\n");
        exit(1);
    }

    ME_L_MAX = lmax;
    ME_M_MAX = MIN(mmax,lmax);

    double lnrmin = log10(rlim[0]);
    double lnrmax = log10(rlim[1]);
    const int nRMax     = (lnrmax-lnrmin)/dlnrad;
    // Midpoint rule on [0,2pi) x [-1,1]: no node is counted twice.
    const int nPhiMax   = lround(2.*PI/dphi);
    const int nThetaMax = lround(2./dcos);
    dphi = 2.*PI/nPhiMax;
    dcos = 2./nThetaMax;
    double dW = dcos*dphi;
    double *rad      = (double *)malloc(nRMax*sizeof(double));
    double *rad_native  = (double *)malloc(nRMax*sizeof(double));
    double *mass_cos = (double *)malloc(nRMax*sizeof(double));
    double *mass_sin = (double *)malloc(nRMax*sizeof(double));
    double *potI_cos = (double *)malloc(nRMax*sizeof(double));
    double *potI_sin = (double *)malloc(nRMax*sizeof(double));
    double *potE_cos = (double *)malloc(nRMax*sizeof(double));
    double *potE_sin = (double *)malloc(nRMax*sizeof(double));
    double *PotI_cos = (double *)malloc(nRMax*sizeof(double));
    double *PotI_sin = (double *)malloc(nRMax*sizeof(double));
    double *PotE_cos = (double *)malloc(nRMax*sizeof(double));
    double *PotE_sin = (double *)malloc(nRMax*sizeof(double));
    //fprintf(stderr," (lnRmin,lnRmax,dlnR) = (%f,%f,%f), diff = %f nR = %f\n",lnrmin,lnrmax,drad,lnrmax-lnrmax,(lnrmax-lnrmin)/drad);
    if(MPIGetMyID() == MPI_ROOT_RANK)
        fprintf(stderr," (Lmax,M_max) = (%d,%d) (nR,nPhi,nThe) = (%d,%d,%d)\n",ME_L_MAX,ME_M_MAX,nRMax,nPhiMax,nThetaMax);
            
    RadiusAccess     = gsl_interp_accel_alloc();
    rhoAccess_cos    = (gsl_spline***)malloc((ME_L_MAX+1)*sizeof(gsl_spline**));
    rhoAccess_sin    = (gsl_spline***)malloc((ME_L_MAX+1)*sizeof(gsl_spline**));
    potIntAccess_cos = (gsl_spline***)malloc((ME_L_MAX+1)*sizeof(gsl_spline**));
    potIntAccess_sin = (gsl_spline***)malloc((ME_L_MAX+1)*sizeof(gsl_spline**));
    potExtAccess_cos = (gsl_spline***)malloc((ME_L_MAX+1)*sizeof(gsl_spline**));
    potExtAccess_sin = (gsl_spline***)malloc((ME_L_MAX+1)*sizeof(gsl_spline**));
    for(int l=0; l<=ME_L_MAX; l++){
        rhoAccess_cos[l]    = (gsl_spline**)malloc((2*ME_L_MAX+1)*sizeof(gsl_spline*));
        rhoAccess_sin[l]    = (gsl_spline**)malloc((2*ME_L_MAX+1)*sizeof(gsl_spline*));
        potIntAccess_cos[l] = (gsl_spline**)malloc((2*ME_L_MAX+1)*sizeof(gsl_spline*));
        potIntAccess_sin[l] = (gsl_spline**)malloc((2*ME_L_MAX+1)*sizeof(gsl_spline*));
        potExtAccess_cos[l] = (gsl_spline**)malloc((2*ME_L_MAX+1)*sizeof(gsl_spline*));
        potExtAccess_sin[l] = (gsl_spline**)malloc((2*ME_L_MAX+1)*sizeof(gsl_spline*));
        for(int m=-MIN(l,ME_M_MAX); m<=MIN(l,ME_M_MAX); m++){
            rhoAccess_cos[l][Offset+m]    = gsl_spline_alloc(gsl_interp_cspline,nRMax);
            rhoAccess_sin[l][Offset+m]    = gsl_spline_alloc(gsl_interp_cspline,nRMax);
            potIntAccess_cos[l][Offset+m] = gsl_spline_alloc(gsl_interp_cspline,nRMax);
            potIntAccess_sin[l][Offset+m] = gsl_spline_alloc(gsl_interp_cspline,nRMax);
            potExtAccess_cos[l][Offset+m] = gsl_spline_alloc(gsl_interp_cspline,nRMax);
            potExtAccess_sin[l][Offset+m] = gsl_spline_alloc(gsl_interp_cspline,nRMax);
        }
    }

    for(int ia=0;ia<nRMax;ia++)
        rad_native[ia] = pow(10.,lnrmin+ia*dlnrad);
    // Balance the positive and negative powers of radius across the log grid.
    ME_RMIN_NATIVE = rad_native[0];
    ME_RMAX_NATIVE = rad_native[nRMax-1];
    ME_RUNIT = sqrt(ME_RMIN_NATIVE)*sqrt(ME_RMAX_NATIVE);
    for(int ia=0;ia<nRMax;ia++)
        rad[ia] = rad_native[ia]/ME_RUNIT;
    ME_RMIN = rad[0];
    ME_RMAX = rad[nRMax-1];
    //for(int iph=0;iph<nPhiMax;iph++){
    //    double phi = iph*dphi;
    //    fprintf(stderr,"iphi = %d phi = %f\n",iph,phi*RadToDeg);
    //}
    for(int l=0; l<=ME_L_MAX; l++){
        for(int m=-MIN(l,ME_M_MAX); m<=MIN(l,ME_M_MAX); m++){
            // mass
            for(int ia=0;ia<nRMax;ia++){
                // eq(2.94) in BT08
                mass_cos[ia] = mass_sin[ia] = 0.e0;
#if 1
                for(int iph=0;iph<nPhiMax;iph++){
                    double phi = (iph+0.5)*dphi;
                    for(int ith=0;ith<nThetaMax;ith++){
                        // rho(r,phi,theta) x Y*(l,m), both at the same node
                        double cos_the = -1.+(ith+0.5)*dcos;
                        double rho = rho_fun(rad_native[ia],phi,acos(cos_the));
                        mass_cos[ia] += +rho*Ylm_cos(l,m,phi,cos_the);
                        mass_sin[ia] += -rho*Ylm_sin(l,m,phi,cos_the);
                    }
                }
                mass_cos[ia] *= dW;
                mass_sin[ia] *= dW;
#else
                for(int iph=0;iph<nPhiMax-1;iph++){
                    double phi = iph*dphi;
                    for(int ith=0;ith<nThetaMax-1;ith++){
                        // rho(r,phi,theta) x Y*(l,m)
                        double cos_the = -1.+ith*dcos;
                        double rho = rho_fun(rad_native[ia],phi,acos(cos_the));
                        mass_cos[ia] += +rho*Ylm_cos(l,m,phi,cos_the);
                        mass_sin[ia] += -rho*Ylm_sin(l,m,phi,cos_the);
                       
                        rho = rho_fun(rad_native[ia],phi+dphi,acos(cos_the));
                        mass_cos[ia] += +rho*Ylm_cos(l,m,phi+dphi,cos_the);
                        mass_sin[ia] += -rho*Ylm_sin(l,m,phi+dphi,cos_the);

                        rho = rho_fun(rad_native[ia],phi,acos(cos_the+dcos));
                        mass_cos[ia] += +rho*Ylm_cos(l,m,phi,cos_the+dcos);
                        mass_sin[ia] += -rho*Ylm_sin(l,m,phi,cos_the+dcos);

                        rho = rho_fun(rad_native[ia],phi+dphi,acos(cos_the+dcos));
                        mass_cos[ia] += +rho*Ylm_cos(l,m,phi+dphi,cos_the+dcos);
                        mass_sin[ia] += -rho*Ylm_sin(l,m,phi+dphi,cos_the+dcos);
                    }
                }
                mass_cos[ia] *= dW/4.;
                mass_sin[ia] *= dW/4.;
#endif
                // Eq. (2.95) of BT08 in normalized length and density units.
                mass_cos[ia] /= ME_DENSITY_UNIT;
                mass_sin[ia] /= ME_DENSITY_UNIT;
                potE_cos[ia] = mass_cos[ia]*pow(rad[ia],l+2);
                potE_sin[ia] = mass_sin[ia]*pow(rad[ia],l+2);
                potI_cos[ia] = mass_cos[ia]*pow(rad[ia],1-l);
                potI_sin[ia] = mass_sin[ia]*pow(rad[ia],1-l);
            }
            gsl_spline_init(rhoAccess_cos[l][Offset+m],rad,mass_cos,nRMax);
            gsl_spline_init(rhoAccess_sin[l][Offset+m],rad,mass_sin,nRMax);
            
            // potential 
            // eq(2.95) in BT08
            // int_0^rmin rho_lm r^(l+2) dr with a regular rho_lm ~ r^l inside rmin
            PotE_cos[0] = potE_cos[0]*rad[0]/(2.*l+3.);
            PotE_sin[0] = potE_sin[0]*rad[0]/(2.*l+3.);
            for(int ia=1;ia<nRMax;ia++){
                PotE_cos[ia] = PotE_cos[ia-1] + 0.5*(potE_cos[ia]+potE_cos[ia-1])*(rad[ia]-rad[ia-1]);
                PotE_sin[ia] = PotE_sin[ia-1] + 0.5*(potE_sin[ia]+potE_sin[ia-1])*(rad[ia]-rad[ia-1]);
            }
            gsl_spline_init(potExtAccess_cos[l][Offset+m],rad,PotE_cos,nRMax);
            gsl_spline_init(potExtAccess_sin[l][Offset+m],rad,PotE_sin,nRMax);

            // no mass is tabulated beyond rmax
            PotI_cos[nRMax-1] = 0.e0;
            PotI_sin[nRMax-1] = 0.e0;
            for(int ia=nRMax-2;ia>=0;ia--){
                PotI_cos[ia] = PotI_cos[ia+1] + 0.5*(potI_cos[ia+1]+potI_cos[ia])*(rad[ia+1]-rad[ia]);
                PotI_sin[ia] = PotI_sin[ia+1] + 0.5*(potI_sin[ia+1]+potI_sin[ia])*(rad[ia+1]-rad[ia]);
            }
            gsl_spline_init(potIntAccess_cos[l][Offset+m],rad,PotI_cos,nRMax);
            gsl_spline_init(potIntAccess_sin[l][Offset+m],rad,PotI_sin,nRMax);
        }
    }
    free(rad     );
    free(rad_native );
    free(mass_cos);
    free(mass_sin);
    free(potI_cos);
    free(potI_sin);
    free(potE_cos);
    free(potE_sin);
    free(PotI_cos);
    free(PotI_sin);
    free(PotE_cos);
    free(PotE_sin);

    first = false;

    return ;
}

void PotAccMEComponent(int l, int m, double radius, double phi, double theta, double *rho, double *pot, double *a_rad, double *a_phi, double *a_theta){
    // l=m=0: monopole
    // l=1: dipole
    // l=2: quadropole
    // l: 2^l pole
    *rho     =
    *pot     = 
    *a_rad   = 
    *a_phi   = 
    *a_theta = 0.e0;
    if(l>ME_L_MAX)  return ;
    double r = radius/ME_RUNIT;
    double cos_theta = cos(theta);
    double sin_theta = sin(theta);
    //for(int m=-MIN(l,ME_M_MAX); m<=MIN(l,ME_M_MAX); m++){

    double Ycos = Ylm_cos(l,m,phi,cos_theta)/(2.*l+1);
    double Ysin = Ylm_sin(l,m,phi,cos_theta)/(2.*l+1); 
    double Ycos_deriv_phi = Ylm_cos_deriv_phi(l,m,phi,cos_theta)/(2.*l+1);
    double Ysin_deriv_phi = Ylm_sin_deriv_phi(l,m,phi,cos_theta)/(2.*l+1);
    double Ycos_deriv_the = Ylm_cos_deriv_theta(l,m,phi,cos_theta)/(2.*l+1);
    double Ysin_deriv_the = Ylm_sin_deriv_theta(l,m,phi,cos_theta)/(2.*l+1);

    // All radial parts use r/ME_RUNIT and rho_lm/ME_DENSITY_UNIT.
    // E = int_0^r rho_lm r'^(l+2) dr', I = int_r^inf rho_lm r'^(1-l) dr'.
    // Q = E r^(-l-1) + I r^l is the radial factor of the potential,
    // A = (l+1) E r^(-l-2) - l I r^(l-1) that of the radial acceleration, and
    // Q_r = Q/r that of the angular accelerations (for l = 0 these vanish, so the
    // I/r term is dropped there to stay finite at r = 0).
    double Qcos, Qsin, Qcos_r, Qsin_r, Acos, Asin, rho_lm_cos, rho_lm_sin;
    if(radius>=ME_RMAX_NATIVE){
        // outside the tables: all the mass is inside
        double Ecos = PotExt_cos(ME_RMAX,l,m), Esin = PotExt_sin(ME_RMAX,l,m);
        double rl1 = pow(r,-l-1);
        Qcos = Ecos*rl1;            Qsin = Esin*rl1;
        Qcos_r = Qcos/r;            Qsin_r = Qsin/r;
        Acos = (l+1)*Qcos_r;        Asin = (l+1)*Qsin_r;
        rho_lm_cos = rho_lm_sin = 0.e0;
    }else if(radius<ME_RMIN_NATIVE){
        // inside the tables: regular expansion rho_lm(r) = rho_lm(rmin) (r/rmin)^l,
        // consistent with the starting value of E at rmin; finite at r = 0
        double x = r/ME_RMIN;
        double Ecos0 = PotExt_cos(ME_RMIN,l,m), Esin0 = PotExt_sin(ME_RMIN,l,m);
        double Icos0 = PotInt_cos(ME_RMIN,l,m), Isin0 = PotInt_sin(ME_RMIN,l,m);
        double Rcos0 = Rho_cos(ME_RMIN,l,m),    Rsin0 = Rho_sin(ME_RMIN,l,m);
        double Icos = Icos0 + 0.5*Rcos0*pow(ME_RMIN,-l)*(SQ(ME_RMIN)-SQ(r));
        double Isin = Isin0 + 0.5*Rsin0*pow(ME_RMIN,-l)*(SQ(ME_RMIN)-SQ(r));
        double e_r  = pow(ME_RMIN,-l-2)*pow(x,l+1);   // E(r) r^(-l-2) / E(rmin)
        double i_r  = (l==0) ? 0.e0 : pow(r,l-1);     // r^(l-1)
        Qcos   = Ecos0*e_r*r + Icos*pow(r,l);
        Qsin   = Esin0*e_r*r + Isin*pow(r,l);
        Qcos_r = Ecos0*e_r + Icos*i_r;
        Qsin_r = Esin0*e_r + Isin*i_r;
        Acos   = (l+1)*Ecos0*e_r - l*Icos*i_r;
        Asin   = (l+1)*Esin0*e_r - l*Isin*i_r;
        rho_lm_cos = Rcos0*pow(x,l);
        rho_lm_sin = Rsin0*pow(x,l);
    }else{
        double Ecos = PotExt_cos(r,l,m);
        double Esin = PotExt_sin(r,l,m);
        double Icos = PotInt_cos(r,l,m);
        double Isin = PotInt_sin(r,l,m);
        double rl1 = pow(r,-l-1), rl = pow(r,l);
        Qcos   = Ecos*rl1 + Icos*rl;
        Qsin   = Esin*rl1 + Isin*rl;
        Qcos_r = Qcos/r;
        Qsin_r = Qsin/r;
        Acos   = ((l+1)*Ecos*rl1 - l*Icos*rl)/r;
        Asin   = ((l+1)*Esin*rl1 - l*Isin*rl)/r;
        rho_lm_cos = Rho_cos(r,l,m);
        rho_lm_sin = Rho_sin(r,l,m);
    }
    // on the polar axis dY/dphi = 0 for every (l,m) and the azimuthal force is not defined
    double inv_sin = (sin_theta>0.e0) ? 1./sin_theta : 0.e0;
    double rho_cos   = (2.*l+1)*Ycos*rho_lm_cos;
    double rho_sin   = (2.*l+1)*Ysin*rho_lm_sin;
    double pot_cos   = Ycos*Qcos; 
    double pot_sin   = Ysin*Qsin; 
    double a_rad_cos =  Ycos*Acos; 
    double a_rad_sin =  Ysin*Asin; 
    double a_phi_cos = -inv_sin*Ycos_deriv_phi*Qcos_r;
    double a_phi_sin = -inv_sin*Ysin_deriv_phi*Qsin_r;
    double a_the_cos = -Ycos_deriv_the*Qcos_r;
    double a_the_sin = -Ysin_deriv_the*Qsin_r;
#if 0
    if(a_phi_cos!=0.0){
        fprintf(stderr,"(r,phi,theta) = (%e,%e,%e)\n",r,phi,theta);
        fprintf(stderr," a_phi(cos,sin) = (%e,%e)\n",a_phi_cos,a_phi_sin);
        fprintf(stderr," Qlm(cos,sin) = (%e,%e)\n",Qlmcos,Qlmsin);
        fprintf(stderr," Y(cos,sin) = (%e,%e)\n",Ycos,Ysin);
        fprintf(stderr," Y_deriv_phi(cos,sin) = (%e,%e)\n",Ycos_deriv_phi,Ysin_deriv_phi);
        fprintf(stderr," Y_deriv_the(cos,sin) = (%e,%e)\n",Ycos_deriv_the,Ysin_deriv_the);
    }
#endif
    // Restore native units. The potential has one extra length factor over acceleration.
    double acc_factor = (-4.*PI*MWPOT_G*ME_DENSITY_UNIT)*ME_RUNIT;
    *rho     = (rho_cos+rho_sin)*ME_DENSITY_UNIT;
    *pot     = (pot_cos+pot_sin)*acc_factor*ME_RUNIT;
    *a_rad   = (a_rad_cos+a_rad_sin)*acc_factor;
    *a_phi   = (a_phi_cos+a_phi_sin)*acc_factor;
    *a_theta = (a_the_cos+a_the_sin)*acc_factor;
    return ;
}

void PotAccMEComponentAzimuthalMoment(int m, double r, double phi, double theta, double *rho, double *pot, double *a_rad, double *a_phi, double *a_theta){
    *rho     =
    *pot     = 
    *a_rad   = 
    *a_phi   = 
    *a_theta = 0.e0;
    if(fabs(m)>ME_M_MAX)    return;
    double rho_l, pot_l, a_rad_l, a_phi_l, a_the_l;
    for(int l=0; l<=ME_L_MAX; l++){
        //if(fabs(m)>l)   continue;
        if(fabs(m)<=l){
            PotAccMEComponent(l,m,r,phi,theta,&rho_l,&pot_l,&a_rad_l,&a_phi_l,&a_the_l);
            *rho     += rho_l;
            *pot     += pot_l;
            *a_rad   += a_rad_l;
            *a_phi   += a_phi_l;
            *a_theta += a_the_l;
        }else
            continue;
    }
    return ;
}

void PotAccMEComponentMeridionalMoment(int l, double r, double phi, double theta, double *rho, double *pot, double *a_rad, double *a_phi, double *a_theta){
    *rho     =
    *pot     = 
    *a_rad   = 
    *a_phi   = 
    *a_theta = 0.e0;
    double rho_l, pot_l, a_rad_l, a_phi_l, a_the_l;
    for(int m=-MIN(l,ME_M_MAX); m<=MIN(l,ME_M_MAX); m++){
        PotAccMEComponent(l,m,r,phi,theta,&rho_l,&pot_l,&a_rad_l,&a_phi_l,&a_the_l);
        *rho     += rho_l;
        *pot     += pot_l;
        *a_rad   += a_rad_l;
        *a_phi   += a_phi_l;
        *a_theta += a_the_l;
    }
    return ;
}

void PotAccME(double t, double radius, double phi, double theta, double *rho, double *pot, double *a_rad, double *a_phi, double *a_theta){
#if 1
    *rho     =
    *pot     = 
    *a_rad   = 
    *a_phi   = 
    *a_theta = 0.e0;
    double rho_l, pot_l, a_rad_l, a_phi_l, a_the_l;
    for(int l=0; l<=ME_L_MAX; l++){
        for(int m=-MIN(l,ME_M_MAX); m<=MIN(l,ME_M_MAX); m++){
            PotAccMEComponent(l,m,radius,phi,theta,&rho_l,&pot_l,&a_rad_l,&a_phi_l,&a_the_l);
            *rho     += rho_l;
            *pot     += pot_l;
            *a_rad   += a_rad_l;
            *a_phi   += a_phi_l;
            *a_theta += a_the_l;
        }
    }
#else
    double r = radius/ME_RUNIT;
    double inv_r = 1./r;
    double cos_theta = cos(theta);
    double sin_theta = sin(theta);
    double inv_sin = 1./sin_theta;
    double fact = (-4.*PI*MWPOT_G*ME_DENSITY_UNIT)*ME_RUNIT;
    for(int l=0;l<ME_L_MAX;l++){
    for(int m=-MIN(l,ME_M_MAX); m<=MIN(l,ME_M_MAX); m++){
        double Ycos = Ylm_cos(l,m,phi,cos_theta)/(2.*l+1);
        double Ysin = Ylm_sin(l,m,phi,cos_theta)/(2.*l+1); 
        double Ycos_deriv_phi = Ylm_cos_deriv_phi(l,m,phi,cos_theta)/(2.*l+1);
        double Ysin_deriv_phi = Ylm_sin_deriv_phi(l,m,phi,cos_theta)/(2.*l+1);
        double Ycos_deriv_the = Ylm_cos_deriv_theta(l,m,phi,cos_theta)/(2.*l+1);
        double Ysin_deriv_the = Ylm_sin_deriv_theta(l,m,phi,cos_theta)/(2.*l+1);
        double Ecos = PotExt_cos(r,l,m);
        double Esin = PotExt_sin(r,l,m);
        double Icos = PotInt_cos(r,l,m);
        double Isin = PotInt_sin(r,l,m);
        double Qlmcos = Ecos*pow(r,-l-1) + Icos*pow(r,l);
        double Qlmsin = Esin*pow(r,-l-1) + Isin*pow(r,l);
        double pot_cos   = Ycos*Qlmcos; 
        double pot_sin   = Ysin*Qlmsin; 
        double a_rad_cos =  inv_r*Ycos*((l+1)*Ecos*pow(r,-l-1) - l*Icos*pow(r,l)); 
        double a_rad_sin =  inv_r*Ysin*((l+1)*Esin*pow(r,-l-1) - l*Isin*pow(r,l)); 
        double a_phi_cos = -inv_r*inv_sin*Ycos_deriv_phi*Qlmcos;
        double a_phi_sin = -inv_r*inv_sin*Ysin_deriv_phi*Qlmsin;
        double a_the_cos = -inv_r*Ycos_deriv_the*Qlmcos;
        double a_the_sin = -inv_r*Ysin_deriv_the*Qlmsin;
        *pot     += pot_cos   + pot_sin  ;
        *a_rad   += a_rad_cos + a_rad_sin;
        *a_phi   += a_phi_cos + a_phi_sin;
        *a_theta += a_the_cos + a_the_sin;
    }}
    *pot     *= fact*ME_RUNIT;
    *a_rad   *= fact;
    *a_phi   *= fact;
    *a_theta *= fact;
#endif

    return ;
}
