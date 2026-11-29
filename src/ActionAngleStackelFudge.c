// Copyright (C) 2026 Junichi Baba (original MWPotLib code)
// The original MWPotLib and TACT-derived portions use GPL-3.0-or-later.
//
// The Stackel-fudge actions follow Actions_AxisymmetricStackel_Fudge in
// aa/src/stackel_aa.cpp of TACT by Jason Sanders (2014-2015, Institute of
// Astronomy, University of Cambridge), https://github.com/jls713/tact,
// distributed under the GNU GPL version 3 or later. Adapted and modified
// for MWPotLib in November 2026.

#include "config.h"
#include "ActionAngleStackelFudge.h"
#include "MWPotUnits.h"
#include "SolarMotionParameters.h"
#include "MilkyWayPotential.h"
#include <gsl/gsl_integration.h>

static int MWModelID = -1;
static double u0, umin, umax, du;
static double v0, vmin, vmax, dv;
static double delta;
static double delta2;
static double W, a3;    // eq(3.252) of BT08

void InitializeActionForStackelPotential(int ModelID){

    MWModelID = ModelID;
        
    char SMModelName[100];
    int ism = 0;    // solar motion paremters ID
    double R0 = 8.0;    // GetMilkyWayModelParameters returns kpc
    double x[3], v[3];
    GetMilkyWayModelParameters(MWModelID,&R0,&ism);
    GetSolarMotionModelName(ism,SMModelName);
    SetSolarMotion(x,v,R0*MWPOT_KPC,0.0,ism);
    double V0 = RotaionVelocityLSR(R0*MWPOT_KPC,ism)/MWPOT_KMS;
    if(MPIGetMyID() == MPI_ROOT_RANK)
        fprintf(stderr,"  LSR value: R0 = %f V0 = %f w/ %s\n",R0,V0,SMModelName);

    // paramter that specifies the focal point of the prolate confocal coordinate
    delta  = 0.45*R0*MWPOT_KPC;    // Bovy & Rix (2013)
    //delta  = XXX;    // eq(9) of Sanders (2012), MNRAS, 426, 128
    delta2 = SQ(delta);

    return ;
}

///// Boundary of Orbits in (u,v) plane
#ifdef TACT_STACKEL_FUDGE
typedef struct func_nl_params_tag{
    int id;
    double E;
    double Lz;
    double I3;
} func_nl_params;
static double func_nl(double x, void *params){
    func_nl_params *p = (func_nl_params*)params;
    if(p->id==0)   return Momentum_u_StackelFudge(x,p->E,p->Lz,p->I3);
    return Momentum_v_StackelFudge(x,p->E,p->Lz,p->I3);
}

// Adapted for MWPotLib from GNU Scientific Library (GSL) examples
// doc/examples/roots.c and doc/examples/rootnewt.c.
// First imported into the MWPotLib repository on 2026-11-29.
// This adaptation is distributed under GNU GPL version 3. See LICENSE.
static int NonlinerEquationSolver(double *x_lower, double *x_upper, func_nl_params params){
#define MAX_ITERATIONS 1000
    double r = 0.e0;
    double x_lo = *x_lower;
    double x_hi = *x_upper;

    gsl_function F;
    F.function = &func_nl;
    F.params   = &params;
    const gsl_root_fsolver_type *solver_type = gsl_root_fsolver_brent;
    gsl_root_fsolver      *solver      = gsl_root_fsolver_alloc(solver_type);

    gsl_root_fsolver_set(solver,&F,x_lo,x_hi);

    fprintf(stderr,"using %s method\n", gsl_root_fsolver_name(solver));
    fprintf(stderr,"%-5s %10s %10s %10s\n", "iter", "root", "err", "err(est)");

    int iter = 0;
    int status = GSL_CONTINUE;
    do{
        iter ++;
        status = gsl_root_fsolver_iterate(solver);
        r      = gsl_root_fsolver_root(solver);
        x_lo   = gsl_root_fsolver_x_lower(solver);
        x_hi   = gsl_root_fsolver_x_upper(solver);
        status = gsl_root_test_interval(x_lo,x_hi,0,0.001);
        if(status==GSL_SUCCESS)
            fprintf(stderr,"Converged:\n");
        fprintf(stderr,"%5d [%.7f, %.7f] %.7f %.7f\n",iter, x_lo, x_hi, r, x_hi-x_lo);
    }while(status==GSL_CONTINUE && iter<MAX_ITERATIONS);

    gsl_root_fsolver_free(solver);
    if(status==GSL_CONTINUE){
        fprintf(stderr,"error: too many iterations");
    }else if(status!=GSL_SUCCESS){
        fprintf(stderr,"error: %s\n", gsl_strerror(status));
    }

    *x_lower = x_lo;
    *x_upper = x_hi;

    return status;
}
void DetermineStackelFudgeBoundary(double E, double Lz, double I3){
    // Bovy & Rix (2013)
    // The boundrary is determined using Brent's (1973) method
    // for finding the zeros of the integrands.

    func_nl_params params;
    params.E  = E;
    params.Lz = Lz;
    params.I3 = I3;

    // p_u(u) = 0
    params.id = 0;
    umin   = 0.e0;
    umax   = 30.0*MWPOT_KPC;
    NonlinerEquationSolver(&umin,&umax,params);

    // p_v(v) = 0
    params.id = 1;
    vmin   = 0.e0;
    vmax   = 30.0*MWPOT_KPC;
    NonlinerEquationSolver(&vmin,&vmax,params);
    vmax   = vmin + PI;  // Mackereth & Bovy 2018

    return ;
}

///// Approximate Orbital Paramters
// Mackereth & Bovy (2018), PASP, 130,, 114501
void GetOrbitalPatametersMackerethBoby2018(double *rperi, double *rapo, double *zmax, double *ecc){
    // eq(8)(9)(10)
    
    *rperi = delta*sinh(umin);
    *zmax  = delta*cosh(umax)*cos(vmin);
    *rapo  = sqrt(SQ(delta*sinh(umax)*sin(vmin))+SQ(*zmax));
    *ecc   = (*rapo-*rperi)/(*rapo+*rperi);

    return ;
}



#endif

////////// prolate confocal coordinate //////////
// de Zeeuw (1985)
static double Coordinate_R(double u, double v){
    // eq(1) of Binney (2012)
    // eq(6) of Bovy & Rix 2015
    // eq(1) of Mackereth & Bovy 2018 
    return delta*sinh(u)*sin(v);
}
static double Coordinate_z(double u, double v){
    // eq(1) of Binney (2012)
    // eq(2) of Mackereth & Bovy 2018 
    return delta*cosh(u)*cos(v);
}

/// p_u = dS/du
double Momentum_u(double u, double v, double pR, double pZ){
    // eq(3) of Binney (2012)
    // eq(3) of Mackereth & Bovy 2018 
    return delta*(pR*cosh(u)*sin(v) + pZ*sinh(u)*cos(v));
}
/// p_v = dS/dv
double Momentum_v(double u, double v, double pR, double pZ){
    // eq(3) of Binney (2012)
    // eq(3) of Mackereth & Bovy 2018 
    return delta*(pR*sinh(u)*cos(v) - pZ*cosh(u)*sin(v));
}

/// S(pR,pZ,u,v): (R,z) <-> (u,v)
double GeneratingFunction(double u,  double v, double pR, double pZ){
    // eq(2) of Binney (2012)
    return pR*Coordinate_R(u,v) + pZ*Coordinate_z(u,v);
}



////////// Stackel potential //////////
double StackelU(double u){
    // eq(3.252) of BT08
    return -W*sinh(u)*atan(delta*sinh(u)/a3);
}
double StackelV(double v){
    // eq(3.252) of BT08
    return W*sin(v)*atanh(delta*sin(v)/a3);
}
double PotentialStackel(double u, double v){
    // eq(4) of Binney (2012)
    return (StackelU(u)-StackelV(v))/(SQ(sinh(u))+SQ(sin(v)));
}
double Momentum_u_Stackel(double u, double E, double Lz, double I3){
    // eq(5) of Binney (2012)
    double pu2 = E*SQ(sinh(u)) - I3 - StackelU(u) - 0.5*SQ(Lz/delta/sinh(u));
    return sqrt(2.*delta2*pu2);
}
double Momentum_v_Stackel(double v, double E, double Lz, double I3){
    // eq(5) of Binney (2012)
    double pv2 = E*SQ(sin(v)) + I3 + StackelV(v) - 0.5*SQ(Lz/delta/sin(v));
    return sqrt(2.*delta2*pv2);
}
double ActionJr_Stackel(double u, double v, double E, double Lz, double I3){
    // eq(6) of Binney (2012)
    double Jr = 0.e0;
    for(double u=umin; u<=umax; u+=du){
       Jr += Momentum_u_Stackel(u,E,Lz,I3);
    }
    return du*Jr/PI;
}
double ActionJz_Stackel(double v, double E, double Lz, double I3){
    // eq(6) of Binney (2012)
    double Jz = 0.e0;
    for(double v=vmin; v<=0.5*PI; v+=dv){
       Jz += Momentum_v_Stackel(v,E,Lz,I3);
    }
    return dv*Jz*2./PI;
}



////////// Stackel Fudge Method //////////
#ifdef TACT_STACKEL_FUDGE
/// Potential  : actual gravitational potential
/// Potential_S: Stackel potental, = (U(u)-V(v))/((sinhu)^2 + (sinv)^2)

///// Refence point to creata an approximate Stackel potential Phi_S for Phi
void DetermineStackelFudgeReferencePoint(double E, double Lz, double I3){
    // Binney (2012):
    // The natural choice for u0 is the location <u> of the minimum
    // with respect to u of dU at fixed v. 
    // This minimum can be determined before we have specified u0
    // because the derivative with respect to u of the first of
    // eq(8) is manifestly independently of u0. 
    // Physically <u> is the radial coordinate of the shell orbit
    // Jr = 0 of given values of E and Lz.

    u0 = 0.e0;  // tentative
    v0 = 0.5*PI;

    return ;
}

static double Potential(double u, double v){
    double R = Coordinate_R(u,v);
    double z = Coordinate_z(u,v);
    return PotentialTotal(R,z,MWModelID);
}
double StackelFudgeU(double u){
    // eq(6) of Mackereth & Bovy 2018 
    return SQ(cosh(u))*Potential(u,v0); // v0 = PI/2
}
double StackelFudgeV(double v){
    // eq(7) of Mackereth & Bovy 2018 
    return SQ(cosh(u0))*Potential(u0,v0) - (SQ(sinh(u0))+SQ(sin(v)))*Potential(u0,v);
}
double PotentialStackelFudge(double u, double v){
    // eq(4) of Binney (2012)
    // eq(4) of Mackereth & Bovy 2018 
    return (StackelFudgeU(u)-StackelFudgeV(v))/(SQ(sinh(u))+SQ(sin(v)));
}

/// dU(u) definition
static double dStackelFudgeU(double u, double v){
    // eq(7) of Binney (2012); eq(12)(13) of Bovy & Rix 2015
    return (SQ(sinh(u))+SQ(sin(v)))*Potential(u,v) - (SQ(sinh(u0))+SQ(sin(v)))*Potential(u0,v);
}
/// dV(v) definition
static double dStackelFudgeV(double u, double v){
    // eq(8) of Binney (2012); eq(14) of Bovy & Rix 2015
    return SQ(cosh(u))*Potential(u,v0) - (SQ(sinh(u))+SQ(sin(v)))*Potential(u,v);
}

/// Stackel fudge: I3 + U(u0)
double ConstI3U0_StackelFudge(double u, double E, double pu, double Lz){
    // eq(15) of Bovy & Rix 2015
    return E*SQ(sinh(u)) - 0.5*SQ(pu/delta) - 0.5*SQ(Lz/delta/sinh(u));
}
/// Stackel fudge: I3 + V(pi/2)
double ConstI3V0_StackelFudge(double v, double E, double pv, double Lz){
    // eq(16) of Bovy & Rix 2015
    return -E*SQ(sin(v)) + 0.5*SQ(pv/delta) + 0.5*SQ(Lz/delta/sin(v));
}

/// Momentum for Stackel potential
double Momentum_u_StackelFudge(double u, double E, double Lz, double I3){
    // eq(10) of Binney (2012)
    //double pu2 = E*SQ(sinh(u)) - (I3 + StackelFudgeU(u0) + dStackelFudgeU(u,v)) - 0.5*SQ(Lz/delta/sinh(u));
    // eq(5) of Mackereth & Bovy (2018)
    double pu2 = E*SQ(sinh(u)) - (I3 + StackelFudgeU(u)) - 0.5*SQ(Lz/delta/sinh(u));
    return sqrt(2.*delta2*pu2);
}
double Momentum_v_StackelFudge(double v, double E, double Lz, double I3){
    // eq(10)' of Binney (2012)
    //double pv2 = E*SQ(sin(v)) + (I3 + StackelFudgeV(v0) + dStackelFudgeV(u,v)) - 0.5*SQ(Lz/delta/sin(v)); 
    // eq(5) of Mackereth & Bovy (2018)
    double pv2 = E*SQ(sin(v)) + (I3 + StackelFudgeV(v)) - 0.5*SQ(Lz/delta/sin(v)); 
    return sqrt(2.*delta2*pv2);
}

/// Action integrals for the Stackel potential
// The integrals are then calculated using 10th order Gauss-Legendre quadrature.
double ActionJr_StackelFudge(double E, double Lz, double I3){
    double Jr = 0.e0;
    for(double u=umin; u<=umax; u+=du){
       //Jr += Momentum_u_StackelFudge(u,v,E,Lz,I3);
       Jr += Momentum_u_StackelFudge(u,E,Lz,I3); // eq(5) of Mackereth & Bovy (2018)
    }
    return du*Jr/PI;
}
double ActionJz_StackelFudge(double E, double Lz, double I3){
    double Jz = 0.e0;
    for(double v=vmin; v<=0.5*PI; v+=dv){
       //Jz += Momentum_v_StackelFudge(u,v,E,Lz,I3);
       Jz += Momentum_v_StackelFudge(v,E,Lz,I3); // eq(5) of Mackereth & Bovy (2018)
    }
    return dv*Jz*2./PI;
}
void CalcActionWithStackelFudge(double x[3], double v[3], double *Jr, double *Jphi, double *Jz){

    if(MWModelID==-1){
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr,"ERROR\n");
        exit(1);
    }

    double R   = sqrt(SQ(x[0])+SQ(x[1]));
    double z   = x[2];
    double Int[3];  // integrans of motion
    double E  = 0.5*NORM2(v) + PotentialTotal(R,z,MWModelID);
    double Lz = x[0]*v[1]-x[1]*v[0];
    double I2 = 0.5*SQ(Lz);
    double I3;

    DetermineStackelFudgeReferencePoint(E,Lz,I3);
    DetermineStackelFudgeBoundary(E,Lz,I3);

    *Jr   = ActionJr_StackelFudge(E,Lz,I3);
    *Jphi = Lz; 
    *Jz   = ActionJz_StackelFudge(E,Lz,I3);
    
    return ;
}

//// Stackel fudge: dU ~ U(u) - U(u0)
//double U_U0(double u, double v){
//    // eq(7) of Binney (2012)
//    return dStackelU(u,v);
//}
//// Stackel fudge: dV ~ V(v) - V(PI/2)
//double V_V0(double u, double v){
//    // eq(8) of Binney (2012)
//    return dStackelV(u,v);
//}

#else
///////////////////
typedef struct StructCoordinateSystem_tag{
    double alpha;
    double beta;
    double gamma;
    double delta;
} StructCoodinateSystem;

typedef struct StructDistributionFunctionBinney2014_tag{
    int ModelID;    // MW Model ID
    StructCoodinateSystem cs;
    //double alpha;
    //double beta;
    //double gamma;
    //double delta;
    //double actions[3];
    //double angles[3];

    int swit;   // 0: lambda, 1: nu
    double E, I2, I3, Lz, Btl, Btn;
    double Int[3];
    double tau_i[6];
    double taubargl;
    double Deltagl;
    double tau_lo;      // lower limit of the action integral
    double lo_pa;       // tau_lo + alpha
    double lo_pg;       // tau_lo + gamma
    //double tiny_number;
} StructActionStackelFudge;

// Prolate spheroidal coordinates of (x, v). With Delta^2 = gamma - alpha, the distances from
// the coordinate singularities A = lambda+alpha >= 0 and N = nu+alpha <= 0 are the roots of
//   t^2 - (R^2+z^2-Delta^2) t - Delta^2 R^2 = 0,
// and G = lambda+gamma = A+Delta^2, M = nu+gamma = Delta^2 z^2/G. Each is taken from the form
// without cancellation, so that M ~ z^2 near the plane and A, N ~ R^2 near the axis keep their
// precision. q[] = {A, N, G, M, lambda-nu, dR/dt}; tau = {lambda, phi, nu, dlambda/dt, dphi/dt, dnu/dt}.
static void xv2tau(double x[], double v[], double tau[], double q[], StructCoodinateSystem *params){
    double D2 = params->gamma-params->alpha;
    double R2 = SQ(x[0])+SQ(x[1]), z2 = SQ(x[2]);
    double s  = R2+z2-D2;
    double D  = sqrt(SQ(s)+4.*D2*R2);   // lambda - nu
    double A, N;
    if(s>=0.){
        A = 0.5*(s+D);
        N = (A>0.) ? -D2*R2/A : 0.;
    }else{
        N = 0.5*(s-D);
        A = -D2*R2/N;
    }
    double G = A+D2;
    double M = D2*z2/G;
    double w    = x[0]*v[0]+x[1]*v[1];              // R dR/dt
    double sdot = 2.*(w+x[2]*v[2]);
    double Adot = (A*sdot+2.*D2*w)/D;
    tau[0] = A-params->alpha;
    // keep the small one of nu+gamma and nu+alpha exact (and of the right sign)
    tau[2] = (M<=-N) ? -params->gamma+M : N-params->alpha;
    tau[1] = atan2(x[1],x[0]);
    tau[3] = Adot;
    tau[5] = sdot-Adot;
    tau[4] = (R2>0.) ? (x[0]*v[1]-v[0]*x[1])/R2 : 0.;
    q[0] = A; q[1] = N; q[2] = G; q[3] = M; q[4] = D;
    q[5] = (R2>0.) ? w/sqrt(R2) : hypot(v[0],v[1]);  // dR/dt; on the axis its limit along the orbit
    return ;
}
//static void tau2x(double tau[], double x[], StructActionStackelFudge *params){
//    if(tau[2]+params->gamma<TINY){
//        x[0] = sqrt(tau[0]+params->alpha);
//        x[2] = 0.;
//    }
//    else{
//        x[0] = sqrt((tau[0]+params->alpha)*(tau[2]+params->alpha)/(params->alpha-params->gamma));
//        x[2] = sqrt((tau[0]+params->gamma)*(tau[2]+params->gamma)/(params->gamma-params->alpha));
//    }
//    x[1] = x[0]*sin(tau[1]);
//    x[0] = x[0]*cos(tau[1]);
//    return ;
//}
static void tau2polar(double tau[], double *R, double *z, StructCoodinateSystem *params){
    *R = sqrt(MAX(0.e0,(tau[0]+params->alpha)*(tau[2]+params->alpha)/(params->alpha-params->gamma)));
    *z = sqrt(MAX(0.e0,(tau[0]+params->gamma)*(tau[2]+params->gamma)/(params->gamma-params->alpha)));
    return ;
}

static double Potential_tau(double tau[], StructCoodinateSystem *params){
    double R, z;
    tau2polar(tau,&R,&z,params);
    return PotentialTotal(R,z,MWModelID);
}
static void ForcesPolar(double R, double z, double f[]){
    // R < 0 (central differences next to the axis) is the mirror point: F_R is odd in R
    double F_R = (R<0.) ? -ForceRTotal(-R,z,MWModelID) : ForceRTotal(R,z,MWModelID);
    double F_z = ForceZTotal(fabs(R),z,MWModelID);
    f[0] = F_R;
    f[1] = 0.e0;
    f[2] = F_z;
    return ;
}
static void dPhidRdz(double R, double z, double d2P[]){
    // second derivatives (Phi_RR, Phi_Rz, Phi_zz) from central differences of the forces;
    // the step is TACT's 0.005 kpc
    double Delta = 0.005*MWPOT_KPC;
    double Rplus[3], Rminus[3], zplus[3], zminus[3];
    ForcesPolar(R+Delta,z,Rplus );
    ForcesPolar(R-Delta,z,Rminus);
    ForcesPolar(R,z+Delta,zplus );
    ForcesPolar(R,z-Delta,zminus);
    d2P[0] = 0.5*(Rminus[0]-Rplus[0])/Delta;
    d2P[1] = 0.5*(Rminus[2]-Rplus[2])/Delta;
    d2P[2] = 0.5*(zminus[2]-zplus[2])/Delta;
    return;
}

static double DeltaGuess(double x[]){
    // Returns a guess of Gamma-Alpha = Delta^2 assuming dldv((l-v)V)=0
    double R = sqrt(SQ(x[0])+SQ(x[1])), z = x[2];
    // d2P/dRdz is identically zero for an up-down symmetric potential at z=0;
    // the offset is TACT's TINY in kpc (both the numerator and d2P/dRdz scale with z)
    if(x[2]==0.) z += 1.e-10*MWPOT_KPC;
    // likewise every term (and d2P/dRdz) is odd in R, so stay away from the rotation axis:
    // d2P/dRdz is the difference F_z(delta-R) - F_z(delta+R) of an even function of R, which
    // cancels for R << delta. Delta^2 changes only by O(R^2) over this distance.
    if(R<1.e-6*MWPOT_KPC) R = 1.e-6*MWPOT_KPC;
    double F[3], d2P[3];
    ForcesPolar(R,z,F);
    dPhidRdz(R,z,d2P);
    return z*z-R*R+(-3.0*z*F[0]+3.0*R*F[2]+R*z*(d2P[0]-d2P[2]))/d2P[1];
}

// eq(33) of Sanders & Binney (2016)
static double chil(double tau[], StructCoodinateSystem *params){
    // chi_lambda(lambda,nu)
    return -(tau[0]-tau[2])*Potential_tau(tau,params);
}
static double chin(double tau[], StructCoodinateSystem *params){
    // chi_nu(lambda,nu)
    return  (tau[0]-tau[2])*Potential_tau(tau,params);
}

static double ptau2Root_StackelFudge(double tau, void *params){
    // eq.(36) of Sanders & Binney (2016):
    //   2*(tau+alpha)*(tau+gamma)*ptau^2 = E*(tau+gamma) - I2*(tau+gamma)/(tau+alpha) - B_tau + chi_tau
    // (the same expression as in J_integrand_StackelFudge()). (tau+alpha)*(tau+gamma) is
    // positive for lambda and negative for nu, so the motion is where this is >= 0 for
    // lambda and <= 0 for nu.
    StructActionStackelFudge *p = (StructActionStackelFudge *)params;
    double chi = 0.e0;
    if(p->swit==0){
        double t[] = {tau,0.,p->tau_i[2]};
        chi = chil(t,&(p->cs));
    }
    if(p->swit==1){
        double t[] = {p->tau_i[0],0.,tau};
        chi = chin(t,&(p->cs));
    }
    // Lz = 0 (I2 = 0) orbits reach tau = -alpha, where the centrifugal term is 0*(1/0)
    double cent = (p->Int[1]>0.) ? p->Int[1]*(tau+p->cs.gamma)/(tau+p->cs.alpha) : 0.e0;
    return p->Int[0]*(tau+p->cs.gamma) - cent - p->Int[2] + chi;
}

// Root of ptau2Root_StackelFudge() in [lo, hi] by Brent's method; NAN if [lo, hi] does not bracket one.
static double TurningPoint(double lo, double hi, StructActionStackelFudge *p){
    double f_lo = ptau2Root_StackelFudge(lo,p), f_hi = ptau2Root_StackelFudge(hi,p);
    if(f_lo==0.)    return lo;
    if(f_hi==0.)    return hi;
    if(!(f_lo*f_hi<0.)) return NAN;
    gsl_function F;
    F.function = &ptau2Root_StackelFudge;
    F.params   = p;
    gsl_root_fsolver *solver = gsl_root_fsolver_alloc(gsl_root_fsolver_brent);
    gsl_root_fsolver_set(solver,&F,lo,hi);
    double root = 0.5*(lo+hi);
    for(int iter=0; iter<200; iter++){
        if(gsl_root_fsolver_iterate(solver)!=GSL_SUCCESS) break;
        root = gsl_root_fsolver_root(solver);
        if(gsl_root_test_interval(gsl_root_fsolver_x_lower(solver),gsl_root_fsolver_x_upper(solver),
                                  0.,1.e-12)==GSL_SUCCESS)
            break;
    }
    gsl_root_fsolver_free(solver);
    return root;
}

// Turning points of the orbit: limits = {lambda_min, lambda_max, nu_min, nu_max}, as in
// Actions_AxisymmetricStackel_Fudge::find_limits() of TACT. NAN where none is found (unbound orbit).
static void find_limits(double tau[], double limits[], StructActionStackelFudge *as){
    double alpha  = as->cs.alpha, gamma = as->cs.gamma;
    double tiny   = 1.e-10*(gamma-alpha);   // in units of tau
    double lambda = tau[0];
    double nu     = tau[2];
    for(int i=0; i<4; i++)
        limits[i] = NAN;

    // roots of p^2(lambda); lambda >= -alpha
    StructActionStackelFudge rs_l = *as;
    rs_l.swit   = 0;
    rs_l.Int[0] = as->E  ;
    rs_l.Int[1] = as->I2 ;
    rs_l.Int[2] = as->Btl;
    for(int i=0; i<6; i++)
        rs_l.tau_i[i] = tau[i];
    // The search starts from a point where p_lambda^2 > 0. At a turning point (p_lambda = 0, or
    // rounded slightly below) the current lambda would bracket both roots, so step to the side
    // where the orbit moves; if there is none, the orbit is circular.
    // p_lambda^2 is a difference of terms ~ |B_lambda|, so values below ~1e-16 of that are
    // round-off: a point on the axis inside the foci (lambda = -alpha) or at a turning point has
    // p_lambda^2 = 0 up to noise of either sign, and starting there lets the root finder lock on
    // to a noise sign change next to it. Only a clearly positive value counts as inside.
    double F_noise  = 1.e-14*(fabs(as->Btl)+fabs(as->E*(lambda+gamma)));  // ~50 eps
    double lam_star = lambda;
    if(!(ptau2Root_StackelFudge(lambda,&rs_l)>F_noise)){
        lam_star = NAN;
        double scale = lambda+gamma;
        for(int k=0; k<60 && isnan(lam_star); k++){
            double d = 1.e-12*scale*pow(2.,k);
            if(lambda-d>-alpha && ptau2Root_StackelFudge(lambda-d,&rs_l)>F_noise)
                lam_star = lambda-d;
            else if(ptau2Root_StackelFudge(lambda+d,&rs_l)>F_noise)
                lam_star = lambda+d;
            if(lambda-d<=-alpha && d>scale) break;
        }
    }
    if(!isnan(lam_star)){
        double laminner = lam_star, lamouter = lam_star;
        while(ptau2Root_StackelFudge(laminner,&rs_l)>=0.0 && (laminner+alpha)>tiny)
            laminner -= .1*(laminner+alpha);
        for(int iter=0; ptau2Root_StackelFudge(lamouter,&rs_l)>=0. && iter<1000; iter++)
            lamouter *= 1.1;
        // an orbit with Lz = 0 can reach the axis, lambda = -alpha
        limits[0] = ((laminner+alpha)>tiny) ? TurningPoint(laminner,lam_star,&rs_l) : -alpha;
        limits[1] = TurningPoint(lam_star,lamouter,&rs_l);
    }else{
        // circular orbit
        limits[0] = lambda-tiny;
        limits[1] = lambda+tiny;
    }

    // root of p^2(nu); the orbit crosses the plane z = 0, nu = -gamma, and nu <= -alpha.
    // p_nu ~ (nu+gamma)^(-1/2) there, which the sin substitution of the J integral handles;
    // an offset (TACT uses -gamma+TINY) would drop a fraction ~ sqrt(offset/range) of Jz,
    // i.e. per cent errors for vertical amplitudes of a few pc.
    limits[2] = -gamma;
    StructActionStackelFudge rs_n = *as;
    rs_n.swit   = 1;
    rs_n.Int[0] = as->E  ;
    rs_n.Int[1] = as->I2 ;
    rs_n.Int[2] = as->Btn;
    for(int i=0; i<6; i++)
        rs_n.tau_i[i] = tau[i];
    if(ptau2Root_StackelFudge(nu,&rs_n)<=0.0){
        double nuouter = nu;
        while(ptau2Root_StackelFudge(nuouter,&rs_n)<=0. && -(nuouter+alpha)>tiny)
            nuouter += .1*(-alpha-nuouter);
        limits[3] = (-(nuouter+alpha)>tiny) ? TurningPoint(nu,nuouter,&rs_n) : -alpha;
    }else{
        limits[3] = nu+tiny;
    }
    return ;
}

static double J_integrand_StackelFudge(double theta, void *params){
    // tau = tau_lo + Deltagl*(1+sin(theta)); tau+alpha and tau+gamma are formed from the offset
    // w = tau - tau_lo, so that they cannot round to zero next to a coordinate boundary
    StructActionStackelFudge *p = (StructActionStackelFudge *)params;
    double half = sin(0.5*(theta+0.5*PI));
    double w    = 2.*p->Deltagl*SQ(half);   // = Deltagl*(1+sin(theta))
    double tau  = p->tau_lo + w;
    double tpa  = p->lo_pa + w, tpg = p->lo_pg + w;
    double chi = 0.e0;
    if(p->swit==0){
        double t[] = {tau,0.,p->tau_i[2]};
        chi = chil(t,&(p->cs));
    }
    if(p->swit==1){
        double t[] = {p->tau_i[0],0.,tau};
        chi = chin(t,&(p->cs));
    }
    double cent  = (p->Int[1]>0.) ? p->Int[1]*tpg/tpa : 0.e0;
    if(tpa*tpg==0.) return 0.e0;    // only at the end point of a zero-width interval
    double ptau2 = (p->Int[0]*tpg-cent-p->Int[2]+chi)/(2.*tpa*tpg);
    return sqrt(MAX(0.,ptau2))*cos(theta);
}

// int_{-pi/2}^{pi/2} J_integrand dtheta by adaptive Gauss-Kronrod quadrature. A fixed 20-point
// rule loses per cents for orbits with a large ratio of apo- to pericentre (near escape).
static double ActionIntegral(StructActionStackelFudge *as){
    gsl_integration_workspace *work = gsl_integration_workspace_alloc(200);
    gsl_function F;
    F.function = &J_integrand_StackelFudge;
    F.params   = as;
    double result = 0.e0, abserr;
    // a tolerance that cannot be met because of round-off still leaves the best estimate
    gsl_error_handler_t *handler = gsl_set_error_handler_off();
    gsl_integration_qag(&F,-0.5*PI,0.5*PI,0.,1.e-8,200,GSL_INTEG_GAUSS21,work,&result,&abserr);
    gsl_set_error_handler(handler);
    gsl_integration_workspace_free(work);
    return result;
}

static double dJdE_integrand_StackelFudge(double theta, void *params){
    // need to set taubargl and Deltagl
    StructActionStackelFudge *p = (StructActionStackelFudge *)params;
    double tau = p->taubargl + p->Deltagl*sin(theta);
    double chi = 0.e0;
    if(p->swit==0){
        double t[] = {tau,0.,p->tau_i[2]};
        chi = chil(t,&(p->cs));
    }
    if(p->swit==1){
        double t[] = {p->tau_i[0],0.,tau};
        chi = chin(t,&(p->cs));
    }
    double ptau2 = p->Int[0]*(tau+p->cs.gamma)-p->Int[1]*(tau+p->cs.gamma)/(tau+p->cs.alpha)-p->Int[2]+chi;
    ptau2 /= (tau+p->cs.alpha)*(tau+p->cs.gamma)*2.;
    return 0.25*cos(theta)/(sqrt(MAX(TINY,ptau2))*(tau+p->cs.alpha)); 
}

static double dJdI2_integrand_StackelFudge(double theta, void *params){
    // need to set taubargl and Deltagl
    StructActionStackelFudge *p = (StructActionStackelFudge *)params;
    double tau = p->taubargl + p->Deltagl*sin(theta);
    double chi = 0.e0;
    if(p->swit==0){
        double t[] = {tau,0.,p->tau_i[2]};
        chi = chil(t,&(p->cs));
    }
    if(p->swit==1){
        double t[] = {p->tau_i[0],0.,tau};
        chi = chin(t,&(p->cs));
    }
    double ptau2 = p->Int[0]*(tau+p->cs.gamma)-p->Int[1]*(tau+p->cs.gamma)/(tau+p->cs.alpha)-p->Int[2]+chi;
    ptau2 /= (tau+p->cs.alpha)*(tau+p->cs.gamma)*2.;
    return -0.25*cos(theta)/(sqrt(MAX(TINY,ptau2))*(tau+p->cs.alpha)*(tau+p->cs.alpha));
}

static double dJdI3_integrand_StackelFudge(double theta, void *params){
    // need to set taubargl and Deltagl
    StructActionStackelFudge *p = (StructActionStackelFudge *)params;
    double tau = p->taubargl + p->Deltagl*sin(theta);
    double chi = 0.e0;
    if(p->swit==0){
        double t[] = {tau,0.,p->tau_i[2]};
        chi = chil(t,&(p->cs));
    }
    if(p->swit==1){
        double t[] = {p->tau_i[0],0.,tau};
        chi = chin(t,&(p->cs));
    }
    double ptau2 = p->Int[0]*(tau+p->cs.gamma)-p->Int[1]*(tau+p->cs.gamma)/(tau+p->cs.alpha)-p->Int[2]+chi;
    ptau2 /= (tau+p->cs.alpha)*(tau+p->cs.gamma)*2.;
    return -0.25*cos(theta)/(sqrt(MAX(TINY,ptau2))*(tau+p->cs.alpha)*(tau+p->cs.gamma));
}

static void StackelActions(double x[], double v[], double *Jr, double *Jphi, double *Jz,
                           bool estimate_focus, double Delta2_fudge){
    // see  VecDoub Actions_AxisymmetricStackel_Fudge::actions(const VecDoub& x, void *params) in stackel_aa.cpp of TACT
    
    if(MWModelID==-1){
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr,"ERROR\n");
        exit(1);
    }

    *Jr = *Jphi = *Jz = 0.e0;

    /// coordinate transformation
    // Only Delta^2 = gamma - alpha matters; internally gamma = 0, so that nu = nu + gamma keeps
    // its full relative precision next to the plane.
    StructActionStackelFudge as;
    StructCoodinateSystem cs;
    if(estimate_focus)
        Delta2_fudge = DeltaGuess(x);
    if(!(Delta2_fudge>0.))  Delta2_fudge = 0.1*SQ(MWPOT_KPC);
    as.cs.gamma = cs.gamma = 0.e0;
    as.cs.alpha = cs.alpha = -Delta2_fudge;
    as.cs.delta = cs.delta = sqrt(cs.gamma-cs.alpha);   // eq.(15) of Sanders & Binney (2016)
#ifdef DEBUG_STACKEL_FUDGE
    fprintf(stderr,"alpha,gamma = %e,%e delta = %e\n",cs.alpha,cs.gamma,cs.delta);
#endif

    // At a focal point (R = 0, |z| = Delta) lambda = nu and the coordinate rates are 0/0;
    // the actions are continuous there, so use a point 1e-8 Delta off the axis.
    // The step is along the in-plane velocity, so that Lz = 0 stays exactly 0.
    double Lz_input = x[0]*v[1]-x[1]*v[0];
    double xs[3] = {x[0],x[1],x[2]};
    {
        double D2f = cs.gamma-cs.alpha, R2f = SQ(x[0])+SQ(x[1]), sf = R2f+SQ(x[2])-D2f;
        if(SQ(sf)+4.*D2f*R2f < SQ(1.e-8*D2f)){
            double vxy = hypot(v[0],v[1]), step = 1.e-8*sqrt(D2f);
            if(vxy>0.){
                xs[0] += step*v[0]/vxy;
                xs[1] += step*v[1]/vxy;
            }else
                xs[0] += step;
        }
    }
    x = xs;

    // x,v -> lam,nu,dlam,dnu
    double tau[6];  // {lamb,mu,nu,dlamb,dmu,dnu};
    double qc[6];   // {lamb+alpha, nu+alpha, lamb+gamma, nu+gamma, lamb-nu, dR/dt}
    xv2tau(x,v,tau,qc,&cs);
#ifdef DEBUG_STACKEL_FUDGE
    fprintf(stderr,"x = %e,%e,%e v = %e,%e,%e\n",x[0],x[1],x[2],v[0],v[1],v[2]);
    fprintf(stderr,"-> l,m,n = %e,%e,%e ldot,mdot,ndot = %e,%e,%e\n",tau[0],tau[1],tau[2],tau[3],tau[4],tau[5]);
#endif

    /// integrals of motion
    // E > 0 does not mean unbound for potentials that do not vanish at infinity (e.g. a
    // logarithmic halo); an unbound orbit shows up as a missing outer turning point instead
    as.E   = 0.5*NORM2(v) + Potential_tau(tau,&cs);
    as.Lz  = x[0]*v[1]-x[1]*v[0];
    as.I2  = 0.5*SQ(as.Lz);
    // T_tau = 2*(tau+alpha)*(tau+gamma)*p_tau^2 = (lamb-nu)^2*(dtau/dt)^2/(8*(tau+alpha)*(tau+gamma)).
    // p_nu diverges like 1/z at the plane and like 1/R at the axis (as p_lamb does on the axis
    // inside the foci), but T stays finite; there it is written with the identities of xv2tau()
    // so that no 0/0 is left.
    double A = qc[0], N = qc[1], G = qc[2], M = qc[3], D = qc[4], Rdot = qc[5];
    double D2 = cs.gamma-cs.alpha, R = sqrt(SQ(x[0])+SQ(x[1]));
    double sdot = 2.*(x[0]*v[0]+x[1]*v[1]+x[2]*v[2]);
    double Adot = tau[3], Ndot = tau[5];
    double Tl, Tn;
    if(A>=-N)   // away from the focal segment of the axis
        Tl = SQ(D*Adot)/(8.*A*G);
    else        // A = -Delta^2 R^2/N
        Tl = -N*D2*SQ(2.*Rdot-R*sdot/N)/(8.*G);
    // M + |N| = Delta^2 and max(A,|N|) >= D/2, so one of the three forms has no small divisor
    if(M<=-N)       // nearer the plane: M = Delta^2 z^2/G, |N| >= Delta^2/2
        Tn = SQ(D)*D2*SQ(2.*v[2]*G-x[2]*Adot)/(8.*N*CUBE(G));
    else if(A>=-N)  // nearer the axis outside the foci: N = -Delta^2 R^2/A
        Tn = -SQ(D)*D2*SQ(2.*Rdot*A-R*Adot)/(8.*CUBE(A)*M);
    else            // on/near the focal segment, where nu itself is regular
        Tn = SQ(D*Ndot)/(8.*N*M);
    // Lz = 0 whenever R = 0, so the centrifugal terms vanish there
    double cent_l = (as.I2>0.) ? as.I2*G/A : 0.e0;
    double cent_n = (as.I2>0.) ? as.I2*M/N : 0.e0;
    // eq(36) of Sanders & Binney (2016)
    as.Btl  = -Tl + as.E*G - cent_l + chil(tau,&cs);
    as.Btn  = -Tn + as.E*M - cent_n + chin(tau,&cs);
#ifdef DEBUG_STACKEL_FUDGE
    fprintf(stderr,"Integrals: E,Lz,I2,Bt_lam,Bt_nu = %e,%e,%e,%e,%e\n",as.E,as.Lz,as.I2,as.Btl,as.Btn);
#endif
    
    /// determine lower & upper limits of tau
    double limits[4];
    as.cs = cs;
    find_limits(tau,limits,&as);
#ifdef DEBUG_STACKEL_FUDGE
    fprintf(stderr,"limits (offsets/Delta^2): lam-(-alpha) = %e, %e  nu-(-gamma) = %e, %e\n",
            (limits[0]+cs.alpha)/(cs.gamma-cs.alpha),(limits[1]+cs.alpha)/(cs.gamma-cs.alpha),
            (limits[2]+cs.gamma)/(cs.gamma-cs.alpha),(limits[3]+cs.gamma)/(cs.gamma-cs.alpha));
#endif
    if(isnan(limits[0])||isnan(limits[1])||isnan(limits[3])){
        *Jr = *Jz = NAN;
        *Jphi = Lz_input;
        return ;
    }

    /// action estimation
    double taubar, Delta;
    // J_r
    as.swit   = 0;
    for(int dim=0;dim<6;dim++)
        as.tau_i[dim] = tau[dim];
    as.Int[0] = as.E;
    as.Int[1] = as.I2;
    as.Int[2] = as.Btl;
    as.taubargl = taubar = 0.5*(limits[0]+limits[1]);
    as.Deltagl  = Delta  = 0.5*(limits[1]-limits[0]);
    as.tau_lo   = limits[0];
    as.lo_pa    = limits[0]+cs.alpha;   // exactly 0 when the orbit reaches the axis
    as.lo_pg    = limits[0]+cs.gamma;
    // a zero-width interval: the motion is below what double precision resolves (J ~ 0)
    *Jr   = (Delta>0.) ? Delta*ActionIntegral(&as)/PI : 0.e0;
    
    // J-phi
    *Jphi = Lz_input;
    
    // J_z
    as.swit   = 1;
    as.Int[0] = as.E;
    as.Int[1] = as.I2;
    as.Int[2] = as.Btn;
    as.taubargl = taubar = 0.5*(limits[2]+limits[3]);
    as.Deltagl  = Delta  = 0.5*(limits[3]-limits[2]);
    as.tau_lo   = limits[2];            // = -gamma, the plane
    as.lo_pa    = cs.alpha-cs.gamma;
    as.lo_pg    = 0.e0;
    *Jz   = (Delta>0.) ? Delta*ActionIntegral(&as)*2./PI : 0.e0;
    if(x[2]==0.&&v[2]==0.)  *Jz = 0.e0;
    
#ifdef DEBUG_STACKEL_FUDGE
    fprintf(stderr,"--> Jr,Jphi,Jz = %e,%e,%e\n",*Jr,*Jphi,*Jz);
#endif

    return ;
}

void CalcActionWithStackelFudge(double x[], double v[], double *Jr, double *Jphi, double *Jz, void *params){
    // A fixed legacy alpha is relative to gamma = -1 kpc^2.
    const double *alpha = params;
    bool estimate_focus = !alpha || !(*alpha<=0.);
    double Delta2 = estimate_focus ? 0. : -SQ(MWPOT_KPC)-*alpha;
    StackelActions(x,v,Jr,Jphi,Jz,estimate_focus,Delta2);
}

int MWPotActionsInUnits(const MWPotUnits *units, const double position[3], const double velocity[3],
                       const double *focal_distance, double actions[3]){
    if(MWModelID==-1 || !MWPotUnitsAreValid(units) || !position || !velocity || !actions)
        return EXIT_FAILURE;

    double x[3], v[3], result[3];
    double length_unit = units->length_kpc;
    double velocity_unit = units->velocity_kms;
    double action_unit = length_unit*velocity_unit;
    if(!(action_unit>0.) || !isfinite(action_unit))
        return EXIT_FAILURE;
    for(int dim=0; dim<3; dim++){
        x[dim] = position[dim]*length_unit;
        v[dim] = velocity[dim]*velocity_unit;
        if(!isfinite(x[dim]) || !isfinite(v[dim]))
            return EXIT_FAILURE;
    }

    double Delta2 = 0.;
    if(focal_distance){
        double Delta = *focal_distance*length_unit;
        Delta2 = SQ(Delta);
        if(!(Delta>0.) || !(Delta2>0.) || !isfinite(Delta2))
            return EXIT_FAILURE;
    }
    StackelActions(x,v,&result[0],&result[1],&result[2],!focal_distance,Delta2);
    for(int dim=0; dim<3; dim++){
        result[dim] /= action_unit;
        if(!isfinite(result[dim]))
            return EXIT_FAILURE;
    }
    memcpy(actions,result,sizeof result);
    return EXIT_SUCCESS;
}

void CalcAngleWithStackelFudge(double x[], double v[], double *Jr, double *Jphi, double *Jz, void *params){

    return ;
}

#endif

///////////////////////
