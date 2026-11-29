// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

#include "config.h"
#include "SpecialFunctions.h"
#include "DiskPotential.h"
//#include <gsl/gsl_sf_bessel.h>
//#include <gsl/gsl_sf_erf.h>
//#include "RandomNumberGenerator.h"

static double GravConst = MWPOT_G;

//// Mestel Disk
// FIXME: the circular velocity Vc of the Mestel disk is not defined from the
// arguments yet, so these return NaN instead of using an uninitialised value.
double RhoMestelDisk(double R, double z, double Md, double q){
    double Vc = NAN;
    double R2 = SQ(R), z2 = SQ(z), q2 = SQ(q);
    return SQ(Vc)*q2*sqrt(R2+z2)*pow(q2*R2+z2,-1.5)/4./PI/GravConst;
}

double PotMestelDisk(double R, double z, double Md, double q){
    double Vc = NAN;
    double R2 = SQ(R), z2 = SQ(z), q2 = SQ(q);
    return SQ(Vc)*log(sqrt(R2+z2)+sqrt(q2*R2+z2));
}


//// Miyamoto-Nagai-Mestel Disk
// Bienayme (2000), A&A, 500, 781



/////////
double Rho2DExpDisk(double R, double Md, double Rd){
    // surface density
    double Sig0 = Md/(2.0*PI*SQ(Rd));
    return Sig0*exp(-R/Rd);
}

double PotExpDisk(double R, double Md, double Rd){
    // eq.(2.164a) of Binney & Tremaine 2008
    double y = 0.5*R/Rd;
    double Sig0 = Md/(2.0*PI*SQ(Rd));
    double I0 = ModifiedBesselI0(y); //gsl_sf_bessel_I0(y);
    double I1 = ModifiedBesselI1(y); //gsl_sf_bessel_I1(y);
    double K0 = ModifiedBesselK0(y); //gsl_sf_bessel_K0(y);
    double K1 = ModifiedBesselK1(y); //gsl_sf_bessel_K1(y);
    return -PI*GravConst*Sig0*R*(I0*K1-I1*K0); 
}
double ForceRExpDisk(double R, double Md, double Rd){
    // eq.(2.165) of Binney & Tremaine 2008
    double y = 0.5*R/Rd;
    double Sig0 = Md/(2.0*PI*SQ(Rd));
    double I0 = ModifiedBesselI0(y); //gsl_sf_bessel_I0(y);
    double I1 = ModifiedBesselI1(y); //gsl_sf_bessel_I1(y);
    double K0 = ModifiedBesselK0(y); //gsl_sf_bessel_K0(y);
    double K1 = ModifiedBesselK1(y); //gsl_sf_bessel_K1(y);
    //return -4.0*PI*GravConst*Sig0*Rd*SQ(y)*(I0*K0-I1*K1)/R;
    return -PI*GravConst*Sig0*(I0*K0-I1*K1)*R/Rd;
}
double CircularVelocityExpDisk(double R, double Md, double Rd){
    return -R*ForceRExpDisk(R,Md,Rd);
    //double y = 0.5*R/Rd;
    //double Sig0 = Md/(2.0*PI*SQ(Rd));
    //double I0 = ModifiedBesselI0(y); //gsl_sf_bessel_I0(y);
    //double I1 = ModifiedBesselI1(y); //gsl_sf_bessel_I1(y);
    //double K0 = ModifiedBesselK0(y); //gsl_sf_bessel_K0(y);
    //double K1 = ModifiedBesselK1(y); //gsl_sf_bessel_K1(y);
    //return sqrt(4.0*PI*GravConst*Sig0*Rd*SQ(y)*(I0*K0-I1*K1));
}

static double rho_z(double z, double hz){
    return 0.5*exp(-fabs(z)/hz)/hz;
}
double RhoExpDiskThick(double R, double z, double Md, double Rd, double hz){
    return Rho2DExpDisk(R,Md,Rd)*rho_z(z,hz);
}
double PotExpDiskThick(double R, double z, double Md, double Rd, double hz){
    // eq.(2.170) of Binney & Tremaine 2008
    enum { STEPS_PER_SCALE = 100, LIMIT = 10*STEPS_PER_SCALE };
    const double step = 1./STEPS_PER_SCALE;
    const double radius = R/Rd, height = z/Rd, thickness = hz/Rd;

    // The a=0 contribution vanishes since a*K0(a) tends to zero and asin is bounded.
    double radial_weights[LIMIT];
    for(int i=1; i<LIMIT; i++){
        double a = i*step;
        radial_weights[i] = step*a*ModifiedBesselK0(a);
    }

    double integral = 0.;
    for(int j=-LIMIT; j<=LIMIT; j++){
        double zp = j*step;
        double separation = height-zp*thickness;
        double radial_integral = 0.;
        for(int i=1; i<LIMIT; i++){
            double a = i*step;
            double sine = 2.*a/(hypot(separation,a+radius)+hypot(separation,a-radius));
            // The triangle inequality bounds the ratio by one.
            radial_integral += radial_weights[i]*asin(sine>1. ? 1. : sine);
        }
        integral += 0.5*step*exp(-fabs(zp))*radial_integral;
    }

    return -(2./PI)*(GravConst*Md/Rd)*integral;
}

static double RhoExpDiskBessel_k(double k, double z, double Md, double Rd, double hz){
    // 2.33 of Chiba's text
    double Sig0 = Md/(2.0*PI*SQ(Rd));
    return Sig0*rho_z(z,hz)*SQ(Rd)*pow(1.+SQ(k*Rd),-1.5);
}
static double PotExpDiskBessel_k(double k, double R, double z, double Md, double Rd, double hz){
    // (A10) of Kuijken & Gilmore 1989a
    // 2.35 of Chiba's text
    double J0    = BesselFuncJ(1,k*R);
    double zab   = fabs(z);
    double pot_k = J0*(k*hz*exp(-zab/hz)-exp(-k*zab))*pow(1.+SQ(k*Rd),-1.5)/(SQ(k*hz)-1.);
    return -GravConst*Md*pot_k;
}
static double ForceRExpDiskBessel_k(double k, double R, double z, double Md, double Rd, double hz){
    // (A11) of Kuijken & Gilmore 1989a
    // 2.36 of Chiba's text
    double J1   = BesselFuncJ(1,k*R);
    double zab  = fabs(z);
    double aR_k = k*J1*(k*hz*exp(-zab/hz)-exp(-k*zab))*pow(1.+SQ(k*Rd),-1.5)/(SQ(k*hz)-1.);
    return -GravConst*Md*aR_k;
}
static double ForceZExpDiskBessel_k(double k, double R, double z, double Md, double Rd, double hz){
    // (A12) of Kuijken & Gilmore 1989a
    // 2.37 of Chiba's text
    double J0   = BesselFuncJ(1,k*R);
    double zab  = fabs(z);
    double az_k = k*SGN(z)*J0*(exp(-zab/hz)-exp(-k*zab))*pow(1.+SQ(k*Rd),-1.5)/(SQ(k*hz)-1.);
    return -GravConst*Md*az_k;
}
static void PotForcceExpDiskBessel_k(double k, double R, double z, double Md, double Rd, double hz, double *pot_k, double *aR_k, double *az_k){
    // (A10) of Kuijken & Gilmore 1989a; 2.35 of Chiba's text
    // (A11) of Kuijken & Gilmore 1989a; 2.36 of Chiba's text
    // (A12) of Kuijken & Gilmore 1989a; 2.37 of Chiba's text
    // these integrals have oscillating integrals, so some care needs to be taken when evaluating them numerically; 
    // if this done properly, though, the resulting convergence is quite rapid. 
    // Only for small hz do we have to go to large k before the integrals converge.
    double J0  = BesselFuncJ(0,k*R);
    double J1  = BesselFuncJ(1,k*R);
    double zab = fabs(z);
    double inv = pow(1.+SQ(k*Rd),-1.5)/(SQ(k*hz)-1.);
    *pot_k = -GravConst*Md*J0    *(k*hz*exp(-zab/hz)-exp(-k*zab))*inv;
    *aR_k  = -GravConst*Md*k*J1  *(k*hz*exp(-zab/hz)-exp(-k*zab))*inv;
    *az_k  = -GravConst*Md*k*SGN(z)*J0*(exp(-zab/hz)-exp(-k*zab))*inv;
    return ;
}
void PotForcceExpDiskBessel(double R, double z, double Md, double Rd, double hz, double *pot, double *aR, double *az){
    // Preserve the historical integration grid using its wavenumber scale in kpc^-1.
    const double wavenumber_scale = 3.08568025e21;
    const double step = 0.1, dk = step*wavenumber_scale;
    double u = 0.;
    double pot_k, aR_k, az_k;
    do{
        double k = u*wavenumber_scale;
        PotForcceExpDiskBessel_k(k,R,z,Md,Rd,hz,&pot_k,&aR_k,&az_k);
        *pot += dk*pot_k;
        *aR  += dk*aR_k ;
        *az  += dk*az_k ;
        u += step;
    }while(u<100.);

    return ;
}


double RhoExpDiskSpherical(double r, double Md, double b0, double c0){
    return Md*r*exp(-r/b0)/(4.0*PI*SQ(r*b0));
}
double PotExpDiskSpherical(double r, double Md, double b0, double c0){
    if(r==0.e0) return -GravConst*Md/b0;    // limit r -> 0
    return GravConst*Md*expm1(-r/b0)/r;
}
static double ForceExpDiskSpherical(double r, double Md, double b0, double c0){
    if(r==0.e0) return 0.e0;
    return -(GravConst*Md/SQ(r))*(1-(r+b0)*exp(-r/b0)/b0);
}
double ForceRExpDiskSpherical(double R, double z, double Md, double b0, double c0){
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForceExpDiskSpherical(r,Md,b0,c0)*R/r;
}
double ForceZExpDiskSpherical(double R, double z, double Md, double b0, double c0){
    double r = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    return ForceExpDiskSpherical(r,Md,b0,c0)*z/r;
}


//// Kuzmin/Toomre Disk (2D)
// Kuzmin (1956); Toomre (1963)
double Rho2DKuzminToomreDisk(double R, double Md, double Rd){
    // eq. (2.68b) of BT08
    double sig0 = Rd*Md/(2.*PI);
    return sig0*pow(SQ(R)+SQ(Rd),-1.5);
}
double PotKuzminToomreDisk(double R, double z, double Md, double Rd){
    // eq. (2.68a) of BT08
    return -GravConst*Md/sqrt(SQ(R)+SQ(Rd+fabs(z)));
}
double ForceRKuzminToomreDisk(double R, double z, double Md, double Rd){
    return -GravConst*Md*pow(SQ(R)+SQ(Rd+fabs(z)),-1.5)*R;
}
double ForceZKuzminToomreDisk(double R, double z, double Md, double Rd){
    return -GravConst*Md*pow(SQ(R)+SQ(Rd+fabs(z)),-1.5)*(Rd+fabs(z))*SGN(z);
}

//// Kuzmin/Toomre Disk (3D)
//#define KT_3D_ZMAX  (3.0)
//#define KT_3D_ZDIFF (0.03)
//static zeta(double x){
//    return exp(-fabs(x))/(2.*(1.-exp(-KT_3D_ZMAX)));
//}
double Rho2DKuzminToomreDisk3D(double R, double z, double Md, double Rd, double Zd){
    return RhoMiyamotoNagai1(R,z,Md,Rd,Zd);
//    // eq. (2.68b) of BT08
//    double sig0 = Rd*Md/(2.*PI);
//    return sig0*pow(SQ(R)+SQ(Rd),-1.5)*zeta(z/Zd);
}
void PotAccKuzminToomreDisk3D(double R, double z, double Md, double Rd, double Zd, double *pot, double *a_R, double *a_z){
    exit(1);
//    // eq.(2.168) of BT08
//    double zmax = KT_3D_ZMAX*Zd, zmin = -zmax;
//    double dz = KT_3D_ZDIFF*Zd;
//    double zia, zib;
//    *pot = *a_R = *a_z = 0.e0;
//    for(int i=0;i<(zmax-zmin)/dz;i++){
//        zia = zmin+i*dz; 
//        zib = zia+dz;
//        *pot += zeta(zia/Zd)*PotKuzminToomreDisk(R,z-zia,Md,Rd)
//              + zeta(zib/Zd)*PotKuzminToomreDisk(R,z-zib,Md,Rd);
//        *a_R += zeta(zia/Zd)*ForceRKuzminToomreDisk(R,z-zia,Md,Rd)
//              + zeta(zib/Zd)*ForceRKuzminToomreDisk(R,z-zib,Md,Rd);
//        *a_z += zeta(zia/Zd)*ForceZKuzminToomreDisk(R,z-zia,Md,Rd)
//              + zeta(zib/Zd)*ForceZKuzminToomreDisk(R,z-zib,Md,Rd);
//    }
//    *pot *= 0.5*dz;
//    *a_R *= 0.5*dz;
//    *a_z *= 0.5*dz;
//    return ;
}
double PotKuzminToomreDisk3D(double R, double z, double Md, double Rd, double Zd){
    return PotMiyamotoNagai1(R,z,Md,Rd,Zd);
//    // eq.(2.168) of BT08
//    double zmax = KT_3D_ZMAX*Zd, zmin = -zmax;
//    double dz = KT_3D_ZDIFF*Zd;
//    double zia, zib;
//    double pot = 0.e0;
//    for(int i=0;i<(zmax-zmin)/dz;i++){
//        zia = zmin+i*dz; 
//        zib = zia+dz;
//        pot += zeta(zia/Zd)*PotKuzminToomreDisk(R,z-zia,Md,Rd)
//             + zeta(zib/Zd)*PotKuzminToomreDisk(R,z-zib,Md,Rd);
//    }
//    return 0.5*pot*dz;
}
double ForceRKuzminToomreDisk3D(double R, double z, double Md, double Rd, double Zd){
    return ForceRMiyamotoNagai1(R,z,Md,Rd,Zd);
//    // eq.(2.168) of BT08
//    double zmax = KT_3D_ZMAX*Zd, zmin = -zmax;
//    double dz = KT_3D_ZDIFF*Zd;
//    double zia, zib;
//    double a_R = 0.e0;
//    for(int i=0;i<(zmax-zmin)/dz;i++){
//        zia = zmin+i*dz; 
//        zib = zia+dz;
//        a_R += zeta(zia/Zd)*ForceRKuzminToomreDisk(R,z-zia,Md,Rd)
//             + zeta(zib/Zd)*ForceRKuzminToomreDisk(R,z-zib,Md,Rd);
//    }
//    return 0.5*a_R*dz;
}
double ForceZKuzminToomreDisk3D(double R, double z, double Md, double Rd, double Zd){
    return ForceZMiyamotoNagai1(R,z,Md,Rd,Zd);
//    if(z==0.e0) return 0.e0;
//    // eq.(2.168) of BT08
//    double zmax = KT_3D_ZMAX*Zd, zmin = -zmax;
//    double dz = KT_3D_ZDIFF*Zd;
//    double zia, zib;
//    double a_z = 0.e0;
//    for(int i=0;i<(zmax-zmin)/dz;i++){
//        zia = zmin+i*dz; 
//        zib = zia+dz;
//        a_z += zeta(zia/Zd)*ForceZKuzminToomreDisk(R,z-zia,Md,Rd)
//             + zeta(zib/Zd)*ForceZKuzminToomreDisk(R,z-zib,Md,Rd);
//    }
//    return 0.5*a_z*dz;
}

//// Satoh Disk
// Satoh (1980)
static double Sfunc(double R, double z, double a, double b){
    // eq(2.70c) of BT08
    return sqrt(SQ(R)+SQ(z)+a*(a+2.*sqrt(SQ(z)+SQ(b))));
}
static double dSfunc_dR(double R, double z, double a, double b){
    // dS/dR = (dS^2/dR)/2S
    return R/Sfunc(R,z,a,b); 
}
static double dSfunc_dz(double R, double z, double a, double b){
    // dS/dz = (dS^2/dz)/2S
    return z*(1.+a/sqrt(SQ(z)+SQ(b)))/Sfunc(R,z,a,b); 
}

double RhoSatohDisk(double R, double z, double Md, double a, double b){
    // eq(2.70b) of BT08
    double S  = Sfunc(R,z,a,b); 
    double S2 = SQ(S);
    double R2 = SQ(R);
    double z2 = SQ(z);
    double b2 = SQ(b);
    return a*b2*Md*(1./sqrt(z2+b2) + 3.*(1.-(R2+z2)/S2)/a)/(4.*PI*S*S2*(z2+b2));
}

double PotSatohDisk(double R, double z, double Md, double a, double b){
    // eq(2.70a) of BT08
    return -GravConst*Md/Sfunc(R,z,a,b); 
}

double ForceRSatohDisk(double R, double z, double Md, double a, double b){
    // -dPhi/dR = -dPhi/dS * dS/dR = -dPhi/dS * dS^2/dR / 2S
    double S = Sfunc(R,z,a,b); 
    return -(GravConst*Md/SQ(S))*dSfunc_dR(R,z,a,b);
}

double ForceZSatohDisk(double R, double z, double Md, double a, double b){
    // -dPhi/dz = -dPhi/dS * dS/dz = -dPhi/dS * dS^2/dz / 2S
    double S = Sfunc(R,z,a,b); 
    return -(GravConst*Md/SQ(S))*dSfunc_dz(R,z,a,b);
}


//// Binney & Tremaine (1987)
double RhoBinneyLogarithmicDisk(double R, double z, double V0, double Rc, double q){
    if(q>1.0){
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        exit(1);
    }
    // eq.(2.71c) of BT
    double R2 = SQ(R);
    double z2 = SQ(z);
    double Rc2 = SQ(Rc);
    double q2 = SQ(q), invq2 = 1.e0/q2;
    return (0.25*SQ(V0)/(PI*GravConst*q2))*(R2+(2*q2+1)*Rc2+(2-invq2)*z2)/SQ(Rc2+R2+z2*invq2);
}

double PotBinneyLogarithmicDisk(double R, double z, double V0, double Rc, double q){
    // eq.(2.71a) of BT
    if(q>1.0){
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        exit(1);
    }
    double R2 = SQ(R);
    double z2 = SQ(z);
    double Rc2 = SQ(Rc);
    double q2 = SQ(q), invq2 = 1.e0/q2;
    //double PotMax = 0.5*SQ(V0)*log(Rc2+SQ(1.e+3*MWPOT_KPC)+z2*invq2);
    double PotMax = SQ(V0)*log(1.e+3*MWPOT_KPC);
    return 0.5*SQ(V0)*log(Rc2+R2+z2*invq2) - PotMax;
}

double ForceRBinneyLogarithmicDisk(double R, double z, double V0, double Rc, double q){
    if(q>1.0){
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        exit(1);
    }
    if(R==0.e0) return 0.e0;
    return -R*SQ(V0)/(SQ(Rc)+SQ(R)+SQ(z/q));
}

double ForceZBinneyLogarithmicDisk(double R, double z, double V0, double Rc, double q){
    if(q>1.0){
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        exit(1);
    }
    if(z==0.e0) return 0.e0;
    return -z*SQ(V0/q)/(SQ(Rc)+SQ(R)+SQ(z/q));
}
//// Binney & Tremaine (1987)
//double RhoBinneyLogarithmicDisk(double R, double z, double V0, double Rc, double q){
//    if(fabs(q)>1.0){
//        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
//        exit(1);
//    }
//    return 0.e0;
//}
//
//double PotBinneyLogarithmicDisk(double R, double z, double V0, double Rc, double q){
//    // eq.(3.104) of BT08
//    if(fabs(q)>1.0){
//        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
//        exit(1);
//    }
//    //double pot_inf = 0.e0;
//    double pot_inf = 2.*log(200.*MWPOT_KPC);
//    return 0.5*SQ(V0)*(log(SQ(Rc)+SQ(R)+SQ(z/q))-pot_inf);
//}
//
//double ForceRBinneyLogarithmicDisk(double R, double z, double V0, double Rc, double q){
//    if(fabs(q)>1.0){
//        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
//        exit(1);
//    }
//    return -R*SQ(V0)/(SQ(Rc)+SQ(R)+SQ(z/q));
//}
//
//double ForceZBinneyLogarithmicDisk(double R, double z, double V0, double Rc, double q){
//    if(fabs(q)>1.0){
//        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
//        exit(1);
//    }
//    return -z*SQ(V0/q)/(SQ(Rc)+SQ(R)+SQ(z/q));
//}



///// 3 component Miyamoto-Nagai disk
// ref.) Barros et al., A&A, 593, A108, (2016)
double RhoMiyamotoNagaiDisk(double R, double z, double Md, double a, double b){
    return RhoMiyamotoNagai1(R,z,Md,a,b);
}

double RhoMiyamotoNagai1(double R, double z, double Md, double a, double b){
    if(Md==0.e0)    return 0.e0;
    double fact = 0.25*SQ(b)*Md*IPI;
    double R2 = SQ(R);
    double zeta = sqrt(SQ(z)+SQ(b));
    double zeta2 = SQ(zeta);
    double zeta3 = zeta*zeta2;
    double azeta2 = SQ(a+zeta);
    double A = a*R2+(a+3*zeta)*azeta2;
    return fact*A/(zeta3*pow(R2+azeta2,2.5));
}

double RhoMiyamotoNagai2(double R, double z, double Md, double a, double b){
    if(Md==0.e0)    return 0.e0;
    double fact = 0.25*SQ(b)*Md*IPI;
    double R2 = SQ(R);
    double a2 = SQ(a);
    double zeta = sqrt(SQ(z)+SQ(b));
    double zeta2 = SQ(zeta);
    double zeta3 = zeta*zeta2;
    double azeta  = a+zeta;
    double azeta2 = SQ(azeta);
    double A = 3*azeta*(R2*(zeta2-a*zeta+a2) + azeta2*(zeta2+4*a*zeta+a2));
    return fact*A/(zeta3*pow(R2+azeta2,3.5));
}

double RhoMiyamotoNagai3(double R, double z, double Md, double a, double b){
    if(Md==0.e0)    return 0.e0;
    double fact = 0.25*SQ(b)*Md*IPI;
    double R2 = SQ(R), R4 = SQ(R2);
    double a2 = SQ(a), a3 = a*a2;
    double zeta  = sqrt(SQ(z)+SQ(b));
    double zeta2 = SQ(zeta);
    double zeta3 = zeta*zeta2;
    double azeta  = a+zeta;
    double azeta2 = SQ(azeta);
    double azeta4 = SQ(azeta2);
    double A = 3*R4*zeta3 
             + R2*azeta2*(6*zeta3+15*a*zeta2-10*a2*zeta+5*a3)
             + azeta4*(3*zeta3+15*a*zeta2+25*a2*zeta+5*a3);
    return fact*A/(zeta3*pow(R2+SQ(a+zeta),4.5));
}

double RhoMiyamotoNagaiFlynn1996(double R, double z, double Md[], double a[], double b[]){
    double fR1 = RhoMiyamotoNagai1(R,z,Md[0],a[0],b[0]);
    double fR2 = RhoMiyamotoNagai1(R,z,Md[1],a[1],b[1]);
    double fR3 = RhoMiyamotoNagai1(R,z,Md[2],a[2],b[2]);
    return fR1 + fR2 + fR3;
}

double RhoMiyamotoNagaiBarros2016(double R, double z, double Md[], double a[], double b[], int MNid){
    double fR1 = 0.0, fR2 = 0.0, fR3 = 0.0;
    if(MNid==1){
        fR1 = RhoMiyamotoNagai1(R,z,Md[0],a[0],b[0]);
        fR2 = RhoMiyamotoNagai1(R,z,Md[1],a[1],b[1]);
        fR3 = RhoMiyamotoNagai1(R,z,Md[2],a[2],b[2]);
    }else if(MNid==2){
        fR1 = RhoMiyamotoNagai2(R,z,Md[0],a[0],b[0]);
        fR2 = RhoMiyamotoNagai2(R,z,Md[1],a[1],b[1]);
        fR3 = RhoMiyamotoNagai2(R,z,Md[2],a[2],b[2]);
    }else if(MNid==3){
        fR1 = RhoMiyamotoNagai3(R,z,Md[0],a[0],b[0]);
        fR2 = RhoMiyamotoNagai3(R,z,Md[1],a[1],b[1]);
        fR3 = RhoMiyamotoNagai3(R,z,Md[2],a[2],b[2]);
    }else{
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr,"MNid Error: %d\n",MNid);
        exit(1);
    }
    return fR1 + fR2 + fR3;
}

double RhoMiyamotoNagaiBaba2018(double R, double z, double Md[], double a[], double b[]){
    return RhoMiyamotoNagaiFlynn1996(R,z,Md,a,b);
}


/////////
double PotMiyamotoNagaiDisk(double R, double z, double Md, double a, double b){
    return PotMiyamotoNagai1(R,z,Md,a,b);
}

double PotMiyamotoNagai1(double R, double z, double Md, double a, double b){
    if(Md==0.e0)    return 0.e0;
    double zeta = sqrt(SQ(z)+SQ(b));
    return -GravConst*Md/sqrt(SQ(R)+SQ(a+zeta));
}

double PotMiyamotoNagai2(double R, double z, double Md, double a, double b){
    if(Md==0.e0)    return 0.e0;
    double zeta   = sqrt(SQ(z)+SQ(b));
    double R2     = SQ(R);
    double azeta  = a+zeta;
    double azeta2 = SQ(azeta);
    double fact   = 1+a*azeta/(R2+azeta2);
    return PotMiyamotoNagai1(R,z,Md,a,b)*fact;
}

double PotMiyamotoNagai3(double R, double z, double Md, double a, double b){
    if(Md==0.e0)    return 0.e0;
    double zeta   = sqrt(SQ(z)+SQ(b));
    double R2     = SQ(R);
    double azeta  = a+zeta;
    double azeta2 = SQ(azeta);
    double fact   = 1+a*azeta/(R2+azeta2) - SQ(a)*(R2-2*azeta2)/SQ(R2+azeta2)/3.0;
    return PotMiyamotoNagai1(R,z,Md,a,b)*fact;
}

double PotMiyamotoNagaiFlynn1996(double R, double z, double Md[], double a[], double b[]){
    double fR1 = PotMiyamotoNagai1(R,z,Md[0],a[0],b[0]);
    double fR2 = PotMiyamotoNagai1(R,z,Md[1],a[1],b[1]);
    double fR3 = PotMiyamotoNagai1(R,z,Md[2],a[2],b[2]);
    return fR1 + fR2 + fR3;
}

double PotMiyamotoNagaiBarros2016(double R, double z, double Md[], double a[], double b[], int MNid){
    double fR1 = 0.0, fR2 = 0.0, fR3 = 0.0;
    if(MNid==1){
        fR1 = PotMiyamotoNagai1(R,z,Md[0],a[0],b[0]);
        fR2 = PotMiyamotoNagai1(R,z,Md[1],a[1],b[1]);
        fR3 = PotMiyamotoNagai1(R,z,Md[2],a[2],b[2]);
    }else if(MNid==2){
        fR1 = PotMiyamotoNagai2(R,z,Md[0],a[0],b[0]);
        fR2 = PotMiyamotoNagai2(R,z,Md[1],a[1],b[1]);
        fR3 = PotMiyamotoNagai2(R,z,Md[2],a[2],b[2]);
    }else if(MNid==3){
        fR1 = PotMiyamotoNagai3(R,z,Md[0],a[0],b[0]);
        fR2 = PotMiyamotoNagai3(R,z,Md[1],a[1],b[1]);
        fR3 = PotMiyamotoNagai3(R,z,Md[2],a[2],b[2]);
    }else{
        fprintf(stderr,"MNid Error: %d\n",MNid);
        exit(1);
    }
    return fR1 + fR2 + fR3;
}

double PotMiyamotoNagaiBaba2018(double R, double z, double Md[], double a[], double b[]){
    return PotMiyamotoNagaiFlynn1996(R,z,Md,a,b);
}


/////////
double ForceRMiyamotoNagaiFlynn1996(double R, double z, double Md[], double a[], double b[]){
    double fR1 = ForceRMiyamotoNagai1(R,z,Md[0],a[0],b[0]);
    double fR2 = ForceRMiyamotoNagai1(R,z,Md[1],a[1],b[1]);
    double fR3 = ForceRMiyamotoNagai1(R,z,Md[2],a[2],b[2]);
    return fR1 + fR2 + fR3;
}
double ForceZMiyamotoNagaiFlynn1996(double R, double z, double Md[], double a[], double b[]){
    double fz1 = ForceZMiyamotoNagai1(R,z,Md[0],a[0],b[0]);
    double fz2 = ForceZMiyamotoNagai1(R,z,Md[1],a[1],b[1]);
    double fz3 = ForceZMiyamotoNagai1(R,z,Md[2],a[2],b[2]);
    return fz1 + fz2 + fz3;
}

double ForceRMiyamotoNagaiBarros2016(double R, double z, double Md[], double a[], double b[], int MNid){
    double fR1 = 0.0, fR2 = 0.0, fR3 = 0.0;
    if(MNid==1){
        fR1 = ForceRMiyamotoNagai1(R,z,Md[0],a[0],b[0]);
        fR2 = ForceRMiyamotoNagai1(R,z,Md[1],a[1],b[1]);
        fR3 = ForceRMiyamotoNagai1(R,z,Md[2],a[2],b[2]);
    }else if(MNid==2){
        fR1 = ForceRMiyamotoNagai2(R,z,Md[0],a[0],b[0]);
        fR2 = ForceRMiyamotoNagai2(R,z,Md[1],a[1],b[1]);
        fR3 = ForceRMiyamotoNagai2(R,z,Md[2],a[2],b[2]);
    }else if(MNid==3){
        fR1 = ForceRMiyamotoNagai3(R,z,Md[0],a[0],b[0]);
        fR2 = ForceRMiyamotoNagai3(R,z,Md[1],a[1],b[1]);
        fR3 = ForceRMiyamotoNagai3(R,z,Md[2],a[2],b[2]);
    }else{
        fprintf(stderr,"MNid Error: %d\n",MNid);
        exit(1);
    }
    return fR1 + fR2 + fR3;
}
double ForceZMiyamotoNagaiBarros2016(double R, double z, double Md[], double a[], double b[], int MNid){
    double fz1 = 0.0, fz2 = 0.0, fz3 = 0.0;
    if(MNid==1){
        fz1 = ForceZMiyamotoNagai1(R,z,Md[0],a[0],b[0]);
        fz2 = ForceZMiyamotoNagai1(R,z,Md[1],a[1],b[1]);
        fz3 = ForceZMiyamotoNagai1(R,z,Md[2],a[2],b[2]);
    }else if(MNid==2){
        fz1 = ForceZMiyamotoNagai2(R,z,Md[0],a[0],b[0]);
        fz2 = ForceZMiyamotoNagai2(R,z,Md[1],a[1],b[1]);
        fz3 = ForceZMiyamotoNagai2(R,z,Md[2],a[2],b[2]);
    }else if(MNid==3){
        fz1 = ForceZMiyamotoNagai3(R,z,Md[0],a[0],b[0]);
        fz2 = ForceZMiyamotoNagai3(R,z,Md[1],a[1],b[1]);
        fz3 = ForceZMiyamotoNagai3(R,z,Md[2],a[2],b[2]);
    }else{
        fprintf(stderr,"MNid Error: %d\n",MNid);
        exit(1);
    }
    return fz1 + fz2 + fz3;
}

double ForceRMiyamotoNagaiBaba2018(double R, double z, double Md[], double a[], double b[]){
    return ForceRMiyamotoNagaiFlynn1996(R,z,Md,a,b);
}
double ForceZMiyamotoNagaiBaba2018(double R, double z, double Md[], double a[], double b[]){
    return ForceZMiyamotoNagaiFlynn1996(R,z,Md,a,b);
}

double ForceRMiyamotoNagaiDisk(double R, double z, double Md, double a, double b){
    return ForceRMiyamotoNagai1(R,z,Md,a,b);
}

double ForceZMiyamotoNagaiDisk(double R, double z, double Md, double a, double b){
    return ForceZMiyamotoNagai1(R,z,Md,a,b);
}

double ForceRMiyamotoNagai1(double R, double z, double Md, double a, double b){
    if(Md==0.e0)    return 0.e0;
    double zeta = sqrt(SQ(z)+SQ(b));
    double azeta2 = SQ(a+zeta);
    return -GravConst*Md*R*pow(SQ(R)+azeta2,-1.5);
}
double ForceZMiyamotoNagai1(double R, double z, double Md, double a, double b){
    if(Md==0.e0)    return 0.e0;
    double zeta = sqrt(SQ(z)+SQ(b));
    double A = (a+zeta)/zeta;
    return -GravConst*Md*z*A*pow(SQ(R)+SQ(a+zeta),-1.5);
}

double ForceRMiyamotoNagai2(double R, double z, double Md, double a, double b){
    if(Md==0.e0)    return 0.e0;
    double zeta = sqrt(SQ(z)+SQ(b));
    double azeta = a+zeta, azeta2 = SQ(azeta);
    double A = SQ(R) + azeta2 + 3*a*azeta;
    return -GravConst*Md*R*A*pow(SQ(R)+azeta2,-2.5);
}
double ForceZMiyamotoNagai2(double R, double z, double Md, double a, double b){
    if(Md==0.e0)    return 0.e0;
    double zeta = sqrt(SQ(z)+SQ(b));
    double azeta = a+zeta, azeta2 = SQ(azeta), azeta3 = azeta*azeta2;
    double A = (zeta*SQ(R) + azeta3 + 2*a*azeta2)/zeta;
    return -GravConst*Md*z*A*pow(SQ(R)+azeta2,-2.5);
}

double ForceRMiyamotoNagai3(double R, double z, double Md, double a, double b){
    if(Md==0.e0)    return 0.e0;
    double zeta = sqrt(SQ(z)+SQ(b));
    double azeta = a+zeta, azeta2 = SQ(azeta), azeta3 = azeta*azeta2;
    double R2 = SQ(R), a2 = SQ(a);
    double A  = SQ(R2+azeta2) + 3*a*zeta*R2 + 3*a*azeta3 + 4*a2*azeta2 + 2*a2*R2;
    return -GravConst*Md*R*A*pow(R2+azeta2,-3.5);
}
double ForceZMiyamotoNagai3(double R, double z, double Md, double a, double b){
    if(Md==0.e0)    return 0.e0;
    double zeta = sqrt(SQ(z)+SQ(b));
    double azeta = a+zeta, azeta2 = SQ(azeta);
    double R2 = SQ(R), D = R2+azeta2;
    double A = zeta*SQ(D) + 3*a*azeta2*D + SQ(a)*azeta*(2*azeta2-3*R2);
    return -GravConst*Md*(z/zeta)*A*pow(D,-3.5);
}

#if 0
////////
// 3D ring (Heller & Shlosman 1996)
// Rr: semimajor axis
// e : ellipticity
// ep: softening parameter (effective thickness)
double Rho3DRing(double R, double z, double Mr, double Rr, double e, double ep){
    double lambda = Mr/(2.*PI*Rr);  // linear density
    return lambda/(PI*SQ(ep)); 
}

double Pot3DRing(double R, double z, double Mr, double Rr, double e, double ep){
    double ep2 = SQ(ep); 
    double R2  = SQ(R);
    double z2  = SQ(z);
    double R_1 = sqrt(SQ(R-Rr)+z2+ep2);
    double R_2 = sqrt(SQ(R+Rr)+z2+ep2);
    double kp  = R_1/R_2;
    double k2  = 1.-SQ(kp);
    double k   = sqrt(k);
    if(e==0.){
        //eq.(12): ciurcular hoop
        return -2.*GravConst*Mr*CompleteEllipticIntegralFirstKindK(k)/(PI*R_2);
    }else{
        double x2;
        // eq.(9a)(9b)(9c)(9d)(9e)
        double R3 = R*R2, R4 = R*R3;
        double C0 = -4.;
        double C1 =  (2.*Rr*x2*R-2.*R3*Rr-2.*ep2*x2+2.*R4+2.*z2*R2-2.*x2*R2-2.*z2*x2+2.*ep2*R2)/R2;
        double C2 = -(8.*R4+8.*ep2*R2-16.*ep2*x2+8.*z2*R2-12.*R3*Rr-16.*z2*x2-16.*x2*R2+20.*Rr*x2*R)/R2;
        double C3 = (-16.*z2*x2-16.*x2*R2+8.*R4-16.*ep2*x2+8.*z2*R2-24.*R3*Rr+48.*Rr*x2*R+8.*ep2*R2)/R2;
        double C4 = -16.*Rr*(2.*x2-R2)/R;
        //eq.(11a)(11b)(11c)(11d)(11e)
        double kp2= SQ(kp);
        double K  = CompleteEllipticIntegralFirstKindK(k);
        double E  = CompleteEllipticIntegralFirstKindE(k);
        double I0 = K;
        double I1 = E/kp2;
        double I2 = (K-E)/k2;
        double I3 = ((kp2+1.)*E-2.*kp2*K)/SQ(k2);
        double I4 = ((2.*k2-4.*kp2)*I3+3.*kp2*I2)/(3.*k2);
        // eq.(10)
        return GravConst*(Mr/(2.*PI*Rr))*(C0*I0 + (C1*I1+C2*I2+C3*I3+C4*I4)*SQ(e/R_2))*Rr/R_2;
    }
}

double ForceR3DRing(double R, double z, double Mr, double Rr, double e, double ep){

}
#endif
