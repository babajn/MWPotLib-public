// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

#include "config.h"
#include "MilkyWayPotential.h"
#include "MilkyWayPotentialInternal.h"
#include "SpiralPotential.h"
#include <gsl/gsl_sf_erf.h>

#define SKWED_SPIRAL_LIFETIME

//#define SPIRAL_NUMB    (2)
#define SPIRAL_NUMB    (3)
//#define SPIRAL_NUMB    (5)

static StructCoxGomes2002 SpiralParam[SPIRAL_NUMB]; 
// Rigid pitch angles change only through SetSpiralPitchAngle().
static struct {
    double sine, tangent;
} RigidSpiralPitch[SPIRAL_NUMB];
static struct {
    double sigma, zeta0;
} JunqueiraParam[SPIRAL_NUMB];
static double f_arm_damp = 0.e0;
static double t_arm_max  = 0.e0;
static double t_arm_damp = 0.e0;

// The pattern speed of a non-rigid arm follows the circular velocity of the
// background model, which costs a full ForceRTotal() per call. Tabulate Vc on a
// uniform grid in ln R when the spiral is initialized and use a natural cubic
// spline. Outside the table, or if it could not be built, Vc is computed directly.
#define SPIRAL_VCIRC_TABLE
#define VCIRC_TABLE_N       (4096)
#define VCIRC_TABLE_MARGIN  (16)    // nodes kept clear of the natural end conditions
static struct {
    bool valid;
    double u0, inv_du, h2_6;    // ln R of node 0, 1/du, du^2/6
    double u_lo, u_hi;          // range of ln R served by the table
    double y[VCIRC_TABLE_N];    // Vc
    double y2[VCIRC_TABLE_N];   // d^2 Vc/d(ln R)^2
} VcircTable[SPIRAL_NUMB];

static void BuildVcircTable(const int SpiralIndex){
    VcircTable[SpiralIndex].valid = false;
#ifdef SPIRAL_VCIRC_TABLE
    const int n = VCIRC_TABLE_N;
    const int model = SpiralParam[SpiralIndex].MWModelID;
    const double u0 = log(1.e-2*MWPOT_KPC), u1 = log(1.e3*MWPOT_KPC);
    const double du = (u1-u0)/(n-1);
    double *y = VcircTable[SpiralIndex].y, *y2 = VcircTable[SpiralIndex].y2;
    for(int i=0; i<n; i++){
        y[i] = MWPotCircularVelocity(exp(u0+i*du),model);
        if(!isfinite(y[i])){
            if(MPIGetMyID() == MPI_ROOT_RANK)
                fprintf(stderr," #%s(): Vc is not finite at R = %e kpc; the spiral pattern speed is computed directly\n",
                        __func__,exp(u0+i*du)/MWPOT_KPC);
            return;
        }
    }
    // natural spline on a uniform grid: y2[i-1]+4y2[i]+y2[i+1] = 6(y[i+1]-2y[i]+y[i-1])/du^2
    static double c[VCIRC_TABLE_N];
    y2[0] = y2[n-1] = 0.;
    c[0] = 0.;
    for(int i=1; i<n-1; i++){
        double rhs = 6.*(y[i+1]-2.*y[i]+y[i-1])/SQ(du);
        double w = 4.-c[i-1];
        c[i] = 1./w;
        y2[i] = (rhs-y2[i-1])/w;
    }
    for(int i=n-2; i>0; i--)
        y2[i] -= c[i]*y2[i+1];
    VcircTable[SpiralIndex].u0     = u0;
    VcircTable[SpiralIndex].inv_du = 1./du;
    VcircTable[SpiralIndex].h2_6   = SQ(du)/6.;
    // These curves lose digits near the origin. Evaluate there directly to avoid interpolating roundoff.
    bool direct_inner = model==MWModelDierickxLoeb2017 || model==MWModelAthanassoula1992 ||
                        model==MWModelMaciejewski2000ModelII;
    VcircTable[SpiralIndex].u_lo   = direct_inner ? log(0.1*MWPOT_KPC) : u0+VCIRC_TABLE_MARGIN*du;
    VcircTable[SpiralIndex].u_hi   = u0+(n-1-VCIRC_TABLE_MARGIN)*du;
    VcircTable[SpiralIndex].valid  = true;
#endif
    return ;
}

#ifdef SPIRAL_VCIRC_TABLE
// These model IDs refer to shared mutable parameter storage.
static int VcircModelFamily(int model){
    switch(model){
    case MWModelIrrgang2013ModelI:
    case MWModelIrrgang2013ModelII:
    case MWModelIrrgang2013ModelIII:
        return MWModelIrrgang2013ModelIII;
    case MWModelPouliasis2017ModelI:
    case MWModelPouliasis2017ModelII:
        return MWModelPouliasis2017ModelI;
    case MWModelAthanassoula1992:
    case MWModelMaciejewski2000ModelII:
        return MWModelAthanassoula1992;
    case MWModelBaba2018:
    case MWModelBaba2018PureDisk:
    case MWModelBaba2018LiveDisk:
    case MWModelBaba2018LiveThinThickDisks:
    case MWModelBaba2018LiveThinThickDisksBulge:
    case MWModelBaba2018UserInput:
        return MWModelBaba2018;
    default:
        return model;
    }
}
#endif

void RefreshSpiralCircularVelocityTables(int model){
#ifdef SPIRAL_VCIRC_TABLE
    int family = VcircModelFamily(model);
    // Refresh during model updates so field evaluations can keep reading the spline directly.
    for(int i=0; i<SPIRAL_NUMB; i++){
        const StructCoxGomes2002 *spiral = &SpiralParam[i];
        if(spiral->SpiralModelID!=NoSpiralModel &&
           (spiral->mode==TransientSpiral || spiral->mode==KinematicSpiral) &&
           (model==MWPotAllModels || VcircModelFamily(spiral->MWModelID)==family))
            BuildVcircTable(i);
    }
#else
    (void)model;
#endif
}

static double SpiralCircularVelocity(const int SpiralIndex, double R){
#ifdef SPIRAL_VCIRC_TABLE
    if(VcircTable[SpiralIndex].valid && R>0.){
        double u = log(R);
        if(u>=VcircTable[SpiralIndex].u_lo && u<=VcircTable[SpiralIndex].u_hi){
            const double *y = VcircTable[SpiralIndex].y, *y2 = VcircTable[SpiralIndex].y2;
            double s = (u-VcircTable[SpiralIndex].u0)*VcircTable[SpiralIndex].inv_du;
            int i = (int)s;
            double b = s-i, a = 1.-b;
            return a*y[i]+b*y[i+1] + ((a*a-1.)*a*y2[i]+(b*b-1.)*b*y2[i+1])*VcircTable[SpiralIndex].h2_6;
        }
    }
#endif
    return MWPotCircularVelocity(R,SpiralParam[SpiralIndex].MWModelID);
}

static double sech(double x){
    double value = 1.e0/cosh(x);
    return MAX(TINY,value);
}
static double cot(double x){
    return 1./tan(x);
}

int GetNumberOfSpirals(void){
    return SPIRAL_NUMB;
}

void GetSpiralModelName(int ModelID, char *fname){
       
    char label[100] = "";
    //if(SpiralParam.mode==RigidSpiral)       sprintf(label,"(Rigid)");
    //if(SpiralParam.mode==TransientSpiral)   sprintf(label,"(Transient)");
    //if(SpiralParam.mode==KinematicSpiral)   sprintf(label,"(Kinematic)");
    
    if(ModelID==NoSpiralModel){
        sprintf(fname,"No Spiral");
    }else if(ModelID==CoxGomezSpiral){
        sprintf(fname,"Cox & Gomez 2002 %s",label);
    }else if(ModelID==CosineSpiral){
        sprintf(fname,"Cosine Cox & Gomez 2002 %s",label);
    }else if(ModelID==JunqueiraSpiral){
        sprintf(fname,"Junqueira+2013 %s",label);
    }else{
        fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr,"Spiral Model Error\n");
        exit(1);
    }
    return ; 
}

void ResetSpiralModel(void){
    for(int is=0;is<GetNumberOfSpirals();is++){
        SpiralParam[is].SpiralModelID = NoSpiralModel;
        VcircTable[is].valid = false;
    }
    return ;
}

int GetSpiralModelID(const int SpiralIndex){
    return SpiralParam[SpiralIndex].SpiralModelID; 
}

int GetSpiralWsModelID(const int SpiralIndex){
    return SpiralParam[SpiralIndex].mode;
}

//static double GetSpiralAmp(double xi){
//    // eq.(4) of Dehnen (2000)
//    if(xi<0.0)  return 0.e0;
//    if(xi>1.0)  return 1.e0;
//    double xi2 = SQ(xi);
//    return ((3.0*xi2/16.0 - 5.0/8.0)*xi2 + 15.0/16.0)*xi + 0.5;
//}

static double lf_alpha = 0.e0;
void SetPowerIndexForSpiralLifetime(double alpha){
    lf_alpha = alpha;
    return ;
}
double SpiralLifeTime(const int SpiralIndex, double R){
    if(SpiralParam[SpiralIndex].mode==RigidSpiral){
        // Preserve the finite sentinel for a rigid spiral in native time units.
        return 3.2407764868054617e13;
    }else if(SpiralParam[SpiralIndex].mode==TransientSpiral){
        //return 2.*PI/RotationalFrequency(R,SpiralParam.MWModelID); 
        if(lf_alpha==0.0)   return SpiralParam[SpiralIndex].t_lf; 
        else                return SpiralParam[SpiralIndex].t_lf*pow(R/(8.*MWPOT_KPC),lf_alpha);
    }
    fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
    fprintf(stderr,"ERROR: spiral mode %d has no lifetime\n",SpiralParam[SpiralIndex].mode);
    exit(1);
}

void SetSpiralDampingParameters(double fdamp, double tdamp, double tmax){
    f_arm_damp = fdamp;
    t_arm_damp = tdamp;
    t_arm_max  = tmax;
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr,"  spiral damping params: (fdamp,tdamp,tmax) = (%f,%f,%f)\n",f_arm_damp,t_arm_damp/MWPOT_GYR,t_arm_max/MWPOT_GYR);
    }
    return ;
}
static double GetSpiralDamp(double t){
    if(t_arm_damp==0.||f_arm_damp==0.)
        return 1.e0;
    else{
        if(t<=t_arm_max)    return 1.e0;
        else                return f_arm_damp*exp(-(t-t_arm_max)/t_arm_damp)+1.0-f_arm_damp;
    }
}
static double xi_t(const int SpiralIndex, double t){
    if(SpiralParam[SpiralIndex].t1<0.)
        return 1.0;
    else
        return 2.0*(t-SpiralParam[SpiralIndex].t0)/(SpiralParam[SpiralIndex].t1-SpiralParam[SpiralIndex].t0) - 1.0;
        //return 2.0*t/SpiralParam[SpiralIndex].t1 - 1.0;
}
        
static double skew(double a, double x){
    if(a==0.)   return 1.;
    else        return 1.+gsl_sf_erf(a*x/SQRT_2);
}
static double t_peak(const int SpiralIndex, double t, double lifetime){
    const double sn = 2.;
    //double t_int = SpiralParam.tpeak;
    //double tpeak = SpiralParam.tpeak+sn*t_int*(int)(t/(sn*t_int));
    int t_int = t/(sn*SpiralParam[SpiralIndex].tpeak);
    double tpeak = SpiralParam[SpiralIndex].tpeak*(1+sn*t_int);
#ifdef SKWED_SPIRAL_LIFETIME
    tpeak -= 0.7*lifetime;
#endif
    return tpeak;
}
double SpiralAmplitude(const int SpiralIndex,double t, double R){
    if(SpiralParam[SpiralIndex].SpiralModelID==NoSpiralModel)
        return 0.0;

    double amp = 0.e0;
    if(SpiralParam[SpiralIndex].mode==RigidSpiral){
        // eq.(4) of Dehnen (2000)
        double xi = xi_t(SpiralIndex,t);
        if(xi<-1.0)  return 0.e0;    // t = t1/2
        if(xi>+1.0){
            amp = 1.e0;              // t = t1
        }else{
            double xi2 = SQ(xi);
            amp = ((3.0*xi2/16.0 - 5.0/8.0)*xi2 + 15.0/16.0)*xi + 0.5;
        }
        // The damping applies both during and after the growth phase.
        return amp*GetSpiralDamp(t);
    }else if(SpiralParam[SpiralIndex].mode==TransientSpiral){
        double t_lf = SpiralLifeTime(SpiralIndex,R);
        // eq.(14) of Hunt et al. (2018)
        t = t - SpiralParam[SpiralIndex].t1;
        double tpeak = t_peak(SpiralIndex,t,t_lf);
        double x = (t-tpeak)/t_lf;
#ifdef SKWED_SPIRAL_LIFETIME
        if(x<0.) x *= 2.;  // Half the lifetime on the rising side of the peak.
#endif
        amp = exp(-0.5*SQ(x));
        return amp*GetSpiralDamp(t+SpiralParam[SpiralIndex].t1);
    }else{
        fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr,"ERROR: spiral mode %d is not supported for the amplitude\n",SpiralParam[SpiralIndex].mode);
        exit(1);
    }
}

double SpiralPatternSpeedRigid(const int SpiralIndex, double t){
    return SpiralParam[SpiralIndex].Ws;
}

double SpiralPatternSpeed(const int SpiralIndex, double t, double R){
#if 0 
    return SpiralParam.Ws;
#else
    if(SpiralParam[SpiralIndex].mode==RigidSpiral){
        return SpiralPatternSpeedRigid(SpiralIndex,t);
    }else if(SpiralParam[SpiralIndex].mode==TransientSpiral){
        return -SpiralCircularVelocity(SpiralIndex,R)/R;
        //return -pow(12.*MWPOT_KPC/R,0.3)*MWPotCircularVelocity(R,SpiralParam.MWModelID)/R;
    }else if(SpiralParam[SpiralIndex].mode==KinematicSpiral){
        return -0.3*SpiralCircularVelocity(SpiralIndex,R)/R;
    }else{
        fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        exit(1);
    }
#endif
}

double SpiralPositionRadius(const int SpiralIndex,double t, double phi){
    // Inverse of SpiralPositionAngle() for a rigidly rotating arm.
    double tan_pitch = SpiralParam[SpiralIndex].mode==RigidSpiral ?
        RigidSpiralPitch[SpiralIndex].tangent : tan(SpiralParam[SpiralIndex].pi);
    return SpiralParam[SpiralIndex].R0*exp((phi-SpiralParam[SpiralIndex].phi0-t*SpiralParam[SpiralIndex].Ws)*tan_pitch);
}
double SpiralPositionAngleFinal(const int SpiralIndex, double R){
    if(SpiralParam[SpiralIndex].mode==RigidSpiral){
        return SpiralParam[SpiralIndex].phi0_final+log(R/SpiralParam[SpiralIndex].R0)/RigidSpiralPitch[SpiralIndex].tangent;
    }else{
        //return SpiralParam.phi0_final+log(R/SpiralParam.R0)/tan(SpiralParam.p);
        return SpiralParam[SpiralIndex].phi0_final+log(R/SpiralParam[SpiralIndex].R0)/tan(SpiralParam[SpiralIndex].pi);
    }
}
double SpiralPositionAngle(const int SpiralIndex, double t, double R){
#if 0    
    return SpiralParam.phi0+t*SpiralParam.Ws+log(R/SpiralParam.R0)/tan(SpiralParam.p);
#else
    double Ws = SpiralPatternSpeed(SpiralIndex,t,R);
    //return SpiralParam.phi0+t*Ws+log(R/SpiralParam.R0)/tan(SpiralParam.p);
    if(SpiralParam[SpiralIndex].mode==RigidSpiral){
        return SpiralParam[SpiralIndex].phi0+Ws*t+log(R/SpiralParam[SpiralIndex].R0)/RigidSpiralPitch[SpiralIndex].tangent;
    }else if(SpiralParam[SpiralIndex].mode==TransientSpiral){
        t = t - SpiralParam[SpiralIndex].t1;
        double tpeak = t_peak(SpiralIndex,t,SpiralLifeTime(SpiralIndex,R)) - 0.5*SpiralParam[SpiralIndex].tpeak;
        return SpiralParam[SpiralIndex].phi0+Ws*(t-tpeak)+log(R/SpiralParam[SpiralIndex].R0)/tan(SpiralParam[SpiralIndex].pi);
    }else{
        fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        exit(1);
    }
#endif
}

double SpiralPitchAngleRigid(const int SpiralIndex){
    return SpiralParam[SpiralIndex].p; 
}
double SpiralPitchAngle(const int SpiralIndex, double t, double R){
#if 0
    return SpiralParam.p; 
#else
    if(SpiralParam[SpiralIndex].mode==RigidSpiral){
        return SpiralPitchAngleRigid(SpiralIndex);
    }else if(SpiralParam[SpiralIndex].mode==TransientSpiral){
        double R1 = MAX(10.*MWPOT_PC,R-10.0*MWPOT_PC);
        double R2 = R+10*MWPOT_PC;
        double phi_1 = SpiralPositionAngle(SpiralIndex,t,R1);
        double phi_2 = SpiralPositionAngle(SpiralIndex,t,R2);
        double cot_i = R*(phi_2-phi_1)/(R2-R1);
        double i_p = atan(1./cot_i);
        if(i_p<0.)  return PI+i_p;
        else        return i_p;
    }else{
        fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        exit(1);
    }
#endif
}
void SetSpiralPitchAngle(const int SpiralIndex, double p){
    SpiralParam[SpiralIndex].p = p;
    if(SpiralParam[SpiralIndex].mode==RigidSpiral){
        RigidSpiralPitch[SpiralIndex].sine = sin(p);
        RigidSpiralPitch[SpiralIndex].tangent = tan(p);
    }
}

static void UpdateSpiralPitchAngle(const int SpiralIndex, double t, double R){
    if(SpiralParam[SpiralIndex].mode!=RigidSpiral)
        SetSpiralPitchAngle(SpiralIndex,SpiralPitchAngle(SpiralIndex,t,R));
}

static double SpiralPitchSine(const int SpiralIndex){
    if(SpiralParam[SpiralIndex].mode==RigidSpiral)
        return RigidSpiralPitch[SpiralIndex].sine;
    return sin(SpiralParam[SpiralIndex].p);
}

double SpiralPhase(const int SpiralIndex, double t, double R, double phi){
    // gamma
    // eq.(3) of Cox & Gomez (2002)
    // eq.(12) of Cox & Gomez (2002)
#if 0
    return SpiralParam.m*(phi-SpiralParam.phi0-t*SpiralParam.Ws-log(R/SpiralParam.R0)/tan(SpiralParam.p));
#else 
    return SpiralParam[SpiralIndex].m*(phi-SpiralPositionAngle(SpiralIndex,t,R));
#endif
}
static double Cn(const int SpiralIndex, int n){
    if(SpiralParam[SpiralIndex].SpiralModelID==CoxGomezSpiral){
        // eq.(4) of Cox & Gomez (2002)
        if(n==1)        return 0.85; // 8/3/PI;
        else if(n==2)   return 0.50; // 1/2
        else if(n==3)   return 0.17; // 8/15/PI;
        else            return 0.e0;
    }else if(SpiralParam[SpiralIndex].SpiralModelID==CosineSpiral){
        if(n==1)        return 1.e0;
        else            return 0.e0;
    }else{
        return 0.e0;
    }
}
static double Kn(const int SpiralIndex, int n, double R){
    // eq.(5) of Cox & Gomez (2002)
    return n*SpiralParam[SpiralIndex].m/R/SpiralPitchSine(SpiralIndex);
}
static double CoxGomezBeta(const int SpiralIndex, int n, double R, double K){
    // eq.(6) of Cox & Gomez (2002)
    double Kh = K*SpiralParam[SpiralIndex].hs;
    if(Kh==0.e0){
        fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr,"ERROR: b == 0.e0!; Kh == 0.e0 (Cox & Gomez 2002)\n");
        fprintf(stderr," n = %d R = %f SpiralParam.p = %f Kn = %e\n",n,R/MWPOT_KPC,SpiralParam[SpiralIndex].p,K);
        exit(1);
    }
    if(1+0.4*Kh==0.e0){
        fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr,"ERROR: b == 0.e0!; 1+0.4*Kh == 0.e0 (Cox & Gomez 2002)\n");
        exit(1);
    }
    return Kh*(1+0.4*Kh);
}
static double bn(const int SpiralIndex, int n, double R){
    return CoxGomezBeta(SpiralIndex,n,R,Kn(SpiralIndex,n,R));
}
static double CoxGomezD(double Kh){
    // eq.(7) of Cox & Gomez (2002)
    if(1+0.3*Kh==0.e0){
        fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr,"ERROR: Dn -> infty!; 1+0.3*Kh == 0.e0 (Cox & Gomez 2002)\n");
        exit(1);
    }
    if(1+Kh+0.3*SQ(Kh)==0.e0){
        fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr,"ERROR: Dn = 0.e0!; 1+Kh+0.3*Kh**2 == 0.e0 (Cox & Gomez 2002)\n");
        exit(1);
    }
    return (1+Kh+0.3*SQ(Kh))/(1+0.3*Kh);
}
static double Dn(const int SpiralIndex, int n, double R){
    return CoxGomezD(Kn(SpiralIndex,n,R)*SpiralParam[SpiralIndex].hs);
}

static double rad_drop(const int SpiralIndex, double R){
    return exp(-(R-SpiralParam[SpiralIndex].R0)/SpiralParam[SpiralIndex].Rs);
}
static double RhoCoxGomez_n(const int SpiralIndex, int n, double t, double R, double phi, double z){
    // eq.(10) of Cox & Gomez (2002)
    /// m: number of arms
    /// p: pitch angle
    double K    = Kn(SpiralIndex,n,R);
    double Kh   = K*SpiralParam[SpiralIndex].hs;
    double b    = bn(SpiralIndex,n,R);
    double invb = 1.0/b;
    double D    = Dn(SpiralIndex,n,R);
    double gamm = SpiralPhase(SpiralIndex,t,R,phi); 
    double sech_x = sech(K*z*invb);
    return Cn(SpiralIndex,n)*(Kh*(b+1)*invb/D)*cos(n*gamm)*pow(sech_x,2+b);
}

static double PotCoxGomez_n(const int SpiralIndex, int n, double R, double z, double gamm, double sin_pitch){
    // eq.(8) of Cox & Gomez (2002)
    double K    = n*SpiralParam[SpiralIndex].m/R/sin_pitch;
    double b    = CoxGomezBeta(SpiralIndex,n,R,K);
    double invb = 1.0/b;
    double D    = CoxGomezD(K*SpiralParam[SpiralIndex].hs);
    double val  = sech(K*z*invb);
    return (Cn(SpiralIndex,n)/K/D)*cos(n*gamm)*pow(val,b);
}

static void PotAccCoxGomez_n(const int SpiralIndex, int n, double t, double R, double phi, double z,
                             double gamm, double dgamm_dR, double drop, double ddrop_dR, double sin_pitch,
                             double *Pot, double *a_R, double *a_phi, double *a_z){
    double C        = Cn(SpiralIndex,n);
    double K        = n*SpiralParam[SpiralIndex].m/R/sin_pitch;
    double b        = CoxGomezBeta(SpiralIndex,n,R,K);
    double hs       = SpiralParam[SpiralIndex].hs;
    double Kh       = K*hs;
    double D        = CoxGomezD(Kh);
    double f_R      = C/(K*D);

    double dgamm_dA = SpiralParam[SpiralIndex].m;
    double x        = K*z/b;
    double dxdz     = K/b;

    double sech_x   = sech(x);
    double sech_x_b = pow(sech_x,b); 
    double dsech_dx = -tanh(x)*sech_x;  // dsech(x)/dx
    double dsech_dz = dsech_dx*dxdz;    // dsech(x)/dx * dx/dz

    double dsech_b_dz = b*pow(sech_x,b-1)*dsech_dz;
    double cos_phase = cos(n*gamm), sin_phase = sin(n*gamm);
    double pot     = f_R*cos_phase*sech_x_b;
    double dpot_dA = f_R*(-n*sin_phase*dgamm_dA)*sech_x_b;
    double dpot_dZ = f_R*cos_phase*dsech_b_dz;

    double df_R = 0., dpot_dR = 0., dsech_dR = 0., dsech_b_dR = 0.;
    if(a_R){
        // Reuse K and Kh from the potential in the radial derivatives of beta and D.
        double dK_dR = -n*SpiralParam[SpiralIndex].m/SQ(R)/sin_pitch;
        double dKh_dR = dK_dR*hs;
        double db_dR = (1+0.8*K*hs)*dK_dR*hs;
        double denom = 1+0.3*Kh;
        double dD_dR = (dKh_dR*(1+0.6*Kh)*denom - (1+Kh+0.3*SQ(Kh))*0.3*dKh_dR)/SQ(denom);
        df_R = -C*(dK_dR*D+K*dD_dR)/SQ(K*D);
        double dxdR = dK_dR*z/b - K*z*db_dR/SQ(b);
        dsech_dR = dsech_dx*dxdR;
        dsech_b_dR = sech_x_b*(b*dsech_dR/sech_x + log(sech_x)*db_dR);
        dpot_dR = df_R*cos_phase*sech_x_b + f_R*(-n*sin_phase*dgamm_dR)*sech_x_b + f_R*cos_phase*dsech_b_dR;
        *a_R = -(ddrop_dR*pot + drop*dpot_dR);
    }

    *Pot   =  drop*pot;
    *a_phi = -drop*dpot_dA/R;
    *a_z   = -drop*dpot_dZ;

    if(isnan(*Pot)||(a_R && isnan(*a_R))||isnan(*a_phi)||isnan(*a_z)){
        dprintlmpi(n);
        eprintlmpi(t);
        eprintlmpi(R);
        eprintlmpi(phi);
        eprintlmpi(z);
        eprintlmpi(pot);
        eprintlmpi(ddrop_dR);
        eprintlmpi(dpot_dR);
        eprintlmpi(dpot_dA);
        eprintlmpi(dpot_dZ);
        eprintlmpi(f_R);
        eprintlmpi(df_R);
        eprintlmpi(x);
        eprintlmpi(K);
        eprintlmpi(C);
        eprintlmpi(D);
        eprintlmpi(b);
        eprintlmpi(sech_x);
        eprintlmpi(dsech_dR);
        eprintlmpi(dsech_dz);
        eprintlmpi(sech_x_b);
        eprintlmpi(dsech_b_dR);
        eprintlmpi(dsech_b_dz);
        fflush(NULL);
        exit(1);
    }

    return ;
}
            

void InitializeSpiralPotentialCoxGomez2002(const int SpiralIndex, StructCoxGomes2002 InputSpiralParam){ 
    
    SpiralParam[SpiralIndex].SpiralModelID = InputSpiralParam.SpiralModelID;
    SpiralParam[SpiralIndex].MWModelID     = InputSpiralParam.MWModelID;
    SpiralParam[SpiralIndex].mode          = InputSpiralParam.mode         ;
    if(SpiralParam[SpiralIndex].mode==RigidSpiral)
        VcircTable[SpiralIndex].valid = false;
    else
        BuildVcircTable(SpiralIndex);   // needs MWModelID; used for phi0 below
    SpiralParam[SpiralIndex].t0            = InputSpiralParam.t0           ;
    SpiralParam[SpiralIndex].t1            = InputSpiralParam.t1           ;  // full amplitude time
#ifdef SKWED_SPIRAL_LIFETIME
    if(SpiralParam[SpiralIndex].mode==TransientSpiral)
        //SpiralParam[SpiralIndex].t1            = 0.7*InputSpiralParam.t_lf;
        SpiralParam[SpiralIndex].t1       += 0.7*InputSpiralParam.t_lf;
#endif
    SpiralParam[SpiralIndex].te            = InputSpiralParam.te           ;  // end time
    SpiralParam[SpiralIndex].m             = InputSpiralParam.m            ;          
    SetSpiralPitchAngle(SpiralIndex,InputSpiralParam.p);
    SpiralParam[SpiralIndex].pi            = InputSpiralParam.pi           ;
    SpiralParam[SpiralIndex].Ws            = InputSpiralParam.Ws           ;
    SpiralParam[SpiralIndex].Rs            = InputSpiralParam.Rs           ;
    SpiralParam[SpiralIndex].R0            = InputSpiralParam.R0           ;
    SpiralParam[SpiralIndex].phi0_final    = InputSpiralParam.phi0         ;
    SpiralParam[SpiralIndex].phi0          = InputSpiralParam.phi0         ;
    if(SpiralParam[SpiralIndex].mode==RigidSpiral)
        SpiralParam[SpiralIndex].phi0      = InputSpiralParam.phi0 - InputSpiralParam.Ws*InputSpiralParam.te;    // azimuth angle at R = R0
    if(SpiralParam[SpiralIndex].mode==TransientSpiral)
        SpiralParam[SpiralIndex].phi0      = InputSpiralParam.phi0 - SpiralPatternSpeed(SpiralIndex,0.0,SpiralParam[SpiralIndex].R0)*InputSpiralParam.te;
    SpiralParam[SpiralIndex].hs            = InputSpiralParam.hs           ;
    SpiralParam[SpiralIndex].rho0          = InputSpiralParam.rho0         ;

    SpiralParam[SpiralIndex].tpeak         = InputSpiralParam.tpeak;
    SpiralParam[SpiralIndex].t_lf          = InputSpiralParam.t_lf;

#if 0
    double te = 5.0*MWPOT_GYR;
    //BarParam.t1         = 1.0*MWPOT_GYR;  // full amplitude time

    ////// Monari et al., MNRAS, 461, 3835, (2016)
    //double A = 341.8*SQ(MWPOT_KMS);
    //SpiralParam.SpiralModelID = CoxGomezSpiral;
    //SpiralParam.m        = 2;          
    //SpiralParam.p        = 9.9*DegToRad;
    //SpiralParam.Ws       = 18.9*MWPOT_KMS/MWPOT_KPC;
    //SpiralParam.Rs       = 1.0*MWPOT_KPC;
    //SpiralParam.R0       = 8.0*MWPOT_KPC;
    //SpiralParam.phi0     = 270.0*DegToRad - SpiralParam.Ws*te;    // azimuth angle at R = R0
    //SpiralParam.hs       = 300*MWPOT_PC;
    //SpiralParam.rho0     = A/(4.0*PI*MWPOT_G*SpiralParam.Rs*SpiralParam.hs);
    //SpiralParam.t1       = 1.0*MWPOT_GYR;  // full amplitude time
    
    //// Monari et al., MNRAS, 461, 3835, (2016)
    //double A = 341.8*SQ(MWPOT_KMS);
    //double A = 2800.0*SQ(MWPOT_KMS);
    double AFact = 1.e0;
    double A= AFact*1.14e+5*SQ(MWPOT_KMS);
    SpiralParam.SpiralModelID = CoxGomezSpiral;
    SpiralParam.m        = 2;          
    SpiralParam.p        = 9.9*DegToRad;
    SpiralParam.Ws       = 18.9*MWPOT_KMS/MWPOT_KPC;
    SpiralParam.Rs       = 7.0*MWPOT_KPC; // <- differ from Monari+2016
    SpiralParam.R0       = 8.0*MWPOT_KPC;
    SpiralParam.phi0     = 270.0*DegToRad - SpiralParam.Ws*te;    // azimuth angle at R = R0
    SpiralParam.hs       = 300*MWPOT_PC;
    SpiralParam.rho0     = A/(4.0*PI*MWPOT_G*SpiralParam.Rs*SpiralParam.hs);
    SpiralParam.t1       = 1.0*MWPOT_GYR;  // full amplitude time
   
    //// Cox & Gomez (2002)
    //SpiralParam.m        = 2;          
    //SpiralParam.p        = 15.0*DegToRad;
    //SpiralParam.Ws       = 18.9*MWPOT_KMS/MWPOT_KPC;
    //SpiralParam.Rs       = 7.0*MWPOT_KPC;
    //SpiralParam.R0       = 8.0*MWPOT_KPC;
    //SpiralParam.phi0     = 270.0*DegToRad - SpiralParam.Ws*te;    // azimuth angle at R = R0
    //SpiralParam.hs       = 180*MWPOT_PC;
    //SpiralParam.rho0     = A/(4.0*PI*MWPOT_G*SpiralParam.Rs*SpiralParam.hs);
#endif

    if(MPIGetMyID() == MPI_ROOT_RANK){
        //fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        char SpiralModelName[100];
        GetSpiralModelName(CoxGomezSpiral,SpiralModelName);
        //double A = SpiralParam.rho0*(4.0*PI*MWPOT_G*SpiralParam.Rs*SpiralParam.hs);
        double A = 0.e0;
        if(SpiralParam[SpiralIndex].mode==RigidSpiral)
            A = PotCoxGomezSpiralAmplitude(SpiralIndex,SpiralParam[SpiralIndex].te,SpiralParam[SpiralIndex].R0);
        if(SpiralParam[SpiralIndex].mode==TransientSpiral)
            A = PotCoxGomezSpiralAmplitude(SpiralIndex,SpiralParam[SpiralIndex].tpeak,SpiralParam[SpiralIndex].R0);
        A = fabs(A);
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr,"  Spiral: %s\n",SpiralModelName);
        fprintf(stderr,"  m = %d\n",SpiralParam[SpiralIndex].m);
        fprintf(stderr,"  ip = %f deg\n",SpiralParam[SpiralIndex].p*RadToDeg);
        fprintf(stderr,"  t0 = %f Myr\n",SpiralParam[SpiralIndex].t0/MWPOT_MYR);
        fprintf(stderr,"  t1 = %f Myr\n",SpiralParam[SpiralIndex].t1/MWPOT_MYR);
        fprintf(stderr,"  te = %f Myr\n",SpiralParam[SpiralIndex].te/MWPOT_MYR);
        fprintf(stderr,"  Ws = %f km/s\n",SpiralParam[SpiralIndex].Ws*MWPOT_KPC/MWPOT_KMS);
        fprintf(stderr,"  hs = %f pc\n",SpiralParam[SpiralIndex].hs/MWPOT_PC);
        fprintf(stderr,"  rho0 = %f Msun/pc3 A = %e (km/s)^2\n",
                SpiralParam[SpiralIndex].rho0*CUBE(MWPOT_PC)/MWPOT_MSUN,A/SQ(MWPOT_KMS));
        fprintf(stderr,"  Rs = %f kpc\n",SpiralParam[SpiralIndex].Rs/MWPOT_KPC);
        fprintf(stderr,"  R0 = %f kpc\n",SpiralParam[SpiralIndex].R0/MWPOT_KPC);
        fprintf(stderr,"  phi0 = %f deg\n",SpiralParam[SpiralIndex].phi0*RadToDeg);
        fprintf(stderr,"  phi0 + Ws*te = %f deg\n",(SpiralParam[SpiralIndex].phi0+SpiralParam[SpiralIndex].Ws*SpiralParam[SpiralIndex].te)*RadToDeg);
        if(SpiralParam[SpiralIndex].mode==TransientSpiral){
            fprintf(stderr,"  ip    = %f deg (initial)\n",SpiralParam[SpiralIndex].pi*RadToDeg);
            fprintf(stderr,"  tpeak = %f Myr\n",SpiralParam[SpiralIndex].tpeak/MWPOT_MYR);
            fprintf(stderr,"  t_lf  = %f Myr\n",SpiralParam[SpiralIndex].t_lf /MWPOT_MYR);
        }
        fprintf(stderr,"  spiral damping params: (fdamp,tdamp,tmax) = (%f,%f,%f)\n",f_arm_damp,t_arm_damp/MWPOT_GYR,t_arm_max/MWPOT_GYR);

#if 0 
        for(int it=0; it<=100; it++){
            double t = te*it/100;
            char fname[100];
            sprintf(fname,"out/SpiralPotential_t%04.2fGyr.dat",t/MWPOT_GYR);
            FILE *output = fopen(fname,"w");
            for(int ir=0; ir<500; ir++){
                double R = (3.0 + 0.1*ir)*MWPOT_KPC;
                if(R>25.0*MWPOT_KPC)  break;
                double z = 0.e0;
                for(int ia=0; ia<360; ia++){
                    double phi = ia*DegToRad;
                    double rho = RhoCoxGomezSpiral(t,R,phi,z);
                    double pot, a_R, a_phi, a_z;
                    PotAccCoxGomezSpiral(t,R,phi,z,&pot,&a_R,&a_phi,&a_z);
                    fprintf(output,"%f ",R/MWPOT_KPC);
                    fprintf(output,"%f ",phi*RadToDeg);
                    fprintf(output,"%e ",rho);
                    fprintf(output,"%e ",pot);
                    fprintf(output,"%e ",a_R);
                    fprintf(output,"%e ",a_phi);
                    fprintf(output,"%e ",a_z);
                    fprintf(output,"\n");
                }
            }
        }
#endif
    }

    return ;
}

int InitializeSpiralPotentialCoxGomez2002InUnits(const MWPotUnits *units, int SpiralIndex, StructCoxGomes2002 input){
    if(!MWPotUnitsAreValid(units) || SpiralIndex<0 || SpiralIndex>=SPIRAL_NUMB || input.m<=0 ||
       (input.SpiralModelID!=CoxGomezSpiral && input.SpiralModelID!=CosineSpiral))
        return EXIT_FAILURE;

    double length = units->length_kpc;
    double time = units->time_myr*MWPOT_MYR;
    double mass = units->mass_msun;
    double velocity = units->velocity_kms;
    double density_unit = ((mass/length)/length)/length;
    if(!isfinite(density_unit) || !(density_unit>0.))
        return EXIT_FAILURE;
    input.Ws *= velocity/length;
    input.Rs *= length;
    input.R0 *= length;
    input.hs *= length;
    input.rho0 *= density_unit;
    input.t0 *= time;
    input.t1 *= time;
    input.te *= time;
    input.t_lf *= time;
    input.tpeak *= time;

    if(!(input.Rs>0.) || !isfinite(input.Rs) || !(input.R0>0.) || !isfinite(input.R0) ||
       !(input.hs>0.) || !isfinite(input.hs) || !isfinite(input.rho0) || !isfinite(input.Ws) ||
       !isfinite(input.phi0) || !isfinite(input.p) || !isfinite(input.pi) ||
       !isfinite(input.t0) || !isfinite(input.t1) || !isfinite(input.te) ||
       !isfinite(input.t_lf) || !isfinite(input.tpeak))
        return EXIT_FAILURE;

    if(input.mode==RigidSpiral){
        if(tan(input.p)==0. || !(input.t1<0. || input.t1>input.t0) || !isfinite(input.phi0-input.Ws*input.te))
            return EXIT_FAILURE;
    }else if(input.mode==TransientSpiral){
        if(tan(input.pi)==0. || !(input.t_lf>0.) || !(input.tpeak>0.) ||
           !isfinite(input.t1+0.7*input.t_lf) || input.MWModelID<0 ||
           input.MWModelID>MWModelIrrgang2013ModelII || input.MWModelID==NumberOfMWModel)
            return EXIT_FAILURE;
    }else{
        return EXIT_FAILURE;
    }
    InitializeSpiralPotentialCoxGomez2002(SpiralIndex,input);
    return EXIT_SUCCESS;
}

double DensitySpiralTotal(double t, double R, double phi, double z, int *SpiralModelID){
    double rho = 0.e0;
    for(int is=0;is<SPIRAL_NUMB;is++)
        rho += DensitySpiral(is,t,R,phi,z,SpiralModelID[is]);
    return rho;
}

double DensitySpiral(const int SpiralIndex, double t, double R, double phi, double z, int SpiralModelID){
    if(SpiralModelID==NoSpiralModel)
        return 0.e0;
    else if(SpiralModelID==CoxGomezSpiral)
        return RhoCoxGomezSpiral(SpiralIndex,t,R,phi,z);
    else if(SpiralModelID==CosineSpiral)
        return RhoCoxGomezSpiral(SpiralIndex,t,R,phi,z);
    else if(SpiralModelID==JunqueiraSpiral)
        return RhoJunqueiraSpiral(SpiralIndex,t,R,phi,z);
    else{
        fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr,"Spiral Model Error\n");
        exit(1);
    }
}

static void UnsupportedSpiralModel(const char *function, int SpiralModelID){
    fprintf(stderr,"#%s(): ERROR: spiral model %d is not implemented\n",function,SpiralModelID);
    exit(1);
}

double PotSpiralAmplitude(const int SpiralIndex, double t, double R, int SpiralModelID){
    if(SpiralModelID==NoSpiralModel )   return 0.e0;
    if(SpiralModelID==CoxGomezSpiral)   return PotCoxGomezSpiralAmplitude(SpiralIndex,t,R);
    if(SpiralModelID==CosineSpiral)     return PotCoxGomezSpiralAmplitude(SpiralIndex,t,R);
    if(SpiralModelID==JunqueiraSpiral)  return PotJunqueiraSpiralAmplitude(SpiralIndex,t,R);
    UnsupportedSpiralModel(__func__,SpiralModelID);
    return 0.e0;
}

double PotSpiral(const int SpiralIndex, double t, double R, double phi, double z, int SpiralModelID){
    if(SpiralModelID==NoSpiralModel )   return 0.e0;
    if(SpiralModelID==CoxGomezSpiral)   return PotCoxGomezSpiral(SpiralIndex,t,R,phi,z);
    if(SpiralModelID==CosineSpiral)     return PotCoxGomezSpiral(SpiralIndex,t,R,phi,z);
    if(SpiralModelID==JunqueiraSpiral)  return PotJunqueiraSpiral(SpiralIndex,t,R,phi,z);
    UnsupportedSpiralModel(__func__,SpiralModelID);
    return 0.e0;
}

double SpiralStrengthParameter(const int SpiralIndex, double t, double R, double Vcir, int SpiralModelID){
    if(SpiralModelID==NoSpiralModel )
        return 0.e0;
    if(SpiralModelID==CoxGomezSpiral){
        // eq.(4) of Lepine et al. 2003, ApJ, 589, 210
        double A = PotCoxGomezSpiralAmplitude(SpiralIndex,t,R);
        return SpiralParam[SpiralIndex].m*cot(SpiralParam[SpiralIndex].p)*A/SQ(Vcir);
    }
    UnsupportedSpiralModel(__func__,SpiralModelID);
    return 0.e0;
}

double PotSpiralTotal(double t, double R, double phi, double z, int *SpiralModelID){
    double pot = 0.e0;
    for(int is=0;is<SPIRAL_NUMB;is++)
        pot += PotSpiral(is,t,R,phi,z,SpiralModelID[is]);
    return pot;
}
double ForceSpiralTotalR(double t, double R, double phi, double z, int *SpiralModelID){
    double acc = 0.e0;
    for(int is=0;is<SPIRAL_NUMB;is++)
        acc += ForceSpiralR(is,t,R,phi,z,SpiralModelID[is]);
    return acc;   
}
double ForceSpiralTotalA(double t, double R, double phi, double z, int *SpiralModelID){
    double acc = 0.e0;
    for(int is=0;is<SPIRAL_NUMB;is++)
        acc += ForceSpiralA(is,t,R,phi,z,SpiralModelID[is]);
    return acc;   
}
double ForceSpiralTotalZ(double t, double R, double phi, double z, int *SpiralModelID){
    double acc = 0.e0;
    for(int is=0;is<SPIRAL_NUMB;is++)
        acc += ForceSpiralZ(is,t,R,phi,z,SpiralModelID[is]);
    return acc;   
}

double ForceSpiralR(const int SpiralIndex, double t, double R, double phi, double z, int SpiralModelID){
    if(SpiralModelID==NoSpiralModel )   return 0.e0;
    if(SpiralModelID==CoxGomezSpiral)   return ForceRCoxGomezSpiral(SpiralIndex, t,R,phi,z);
    if(SpiralModelID==CosineSpiral)     return ForceRCoxGomezSpiral(SpiralIndex, t,R,phi,z);
    if(SpiralModelID==JunqueiraSpiral)  return ForceRJunqueiraSpiral(SpiralIndex,t,R,phi,z);
    UnsupportedSpiralModel(__func__,SpiralModelID);
    return 0.e0;
}

double ForceSpiralA(const int SpiralIndex, double t, double R, double phi, double z, int SpiralModelID){
    if(SpiralModelID==NoSpiralModel )   return 0.e0;
    if(SpiralModelID==CoxGomezSpiral)   return ForceACoxGomezSpiral(SpiralIndex, t,R,phi,z);
    if(SpiralModelID==CosineSpiral)     return ForceACoxGomezSpiral(SpiralIndex, t,R,phi,z);
    if(SpiralModelID==JunqueiraSpiral)  return ForceAJunqueiraSpiral(SpiralIndex,t,R,phi,z);
    UnsupportedSpiralModel(__func__,SpiralModelID);
    return 0.e0;
}

double ForceSpiralZ(const int SpiralIndex, double t, double R, double phi, double z, int SpiralModelID){
    if(SpiralModelID==NoSpiralModel )   return 0.e0;
    if(SpiralModelID==CoxGomezSpiral)   return ForceZCoxGomezSpiral(SpiralIndex, t,R,phi,z);
    if(SpiralModelID==CosineSpiral)     return ForceZCoxGomezSpiral(SpiralIndex, t,R,phi,z);
    if(SpiralModelID==JunqueiraSpiral)  return ForceZJunqueiraSpiral(SpiralIndex,t,R,phi,z);
    UnsupportedSpiralModel(__func__,SpiralModelID);
    return 0.e0;
}

double TorqueSpiral(const int SpiralIndex, double t, double R, double phi, double z, int SpiralModelID){
    return R*ForceSpiralA(SpiralIndex,t,R,phi,z,SpiralModelID);
}

double RhoCoxGomezSpiral(const int SpiralIndex, double t, double R, double phi, double z){
    // eq.(10) of Cox & Gomez (2002)
    if(R<=0.e0)     return 0.e0;    // the arm phase is undefined on the rotation axis
    double cnst = SpiralParam[SpiralIndex].rho0*SpiralAmplitude(SpiralIndex,t,R);
    if(cnst==0.e0)   return 0.e0;
    double rho  = 0.e0;
    UpdateSpiralPitchAngle(SpiralIndex,t,R);
    if(SpiralParam[SpiralIndex].SpiralModelID==CoxGomezSpiral){
        for(int n=1; n<=3; n++)
            rho += RhoCoxGomez_n(SpiralIndex,n,t,R,phi,z);
    }else{
        int n = 1;
        rho = RhoCoxGomez_n(SpiralIndex,n,t,R,phi,z);
    }
    return cnst*rad_drop(SpiralIndex,R)*rho;
}

double RhoCoxGomezSpiralAmplitude(const int SpiralIndex, double t, double R){
    double cnst = SpiralParam[SpiralIndex].rho0*SpiralAmplitude(SpiralIndex,t,R);
    if(cnst==0.e0)   return 0.e0;
    UpdateSpiralPitchAngle(SpiralIndex,t,R);
    double rho  = 0.e0;
    if(SpiralParam[SpiralIndex].SpiralModelID==CoxGomezSpiral){
        for(int n=1; n<=3; n++){
            //rho += RhoCoxGomez_n(n,t,R,phi,z);
            double b = bn(SpiralIndex,n,R);
            rho += Cn(SpiralIndex,n)*(Kn(SpiralIndex,n,R)*SpiralParam[SpiralIndex].hs*(b+1)/b/Dn(SpiralIndex,n,R)); //*cos(n*gamm)*pow(sech_x,2+b);
        }
    }else{
        int n = 1; 
        double b = bn(SpiralIndex,n,R);
        rho += Cn(SpiralIndex,n)*(Kn(SpiralIndex,n,R)*SpiralParam[SpiralIndex].hs*(b+1)/b/Dn(SpiralIndex,n,R)); //*cos(n*gamm)*pow(sech_x,2+b);
    }
    return cnst*rad_drop(SpiralIndex,R)*rho;
}

double PotCoxGomezSpiral(const int SpiralIndex, double t, double R, double phi, double z){
    // eq.(8) of Cox & Gomez (2002)
    // The potential vanishes as R -> 0 because K_n diverges there.
    if(R<=0.e0)     return 0.e0;
    double rho  = SpiralParam[SpiralIndex].rho0*SpiralAmplitude(SpiralIndex,t,R);
    if(rho==0.e0)   return 0.e0;
    UpdateSpiralPitchAngle(SpiralIndex,t,R);
    double sin_pitch = SpiralPitchSine(SpiralIndex);
    double cnst = -4.0*PI*MWPOT_G*SpiralParam[SpiralIndex].hs*rho;
    double gamm = SpiralPhase(SpiralIndex,t,R,phi);
    double pot  = 0.e0;
    if(SpiralParam[SpiralIndex].SpiralModelID==CoxGomezSpiral){
        for(int n=1; n<=3; n++)
            pot += PotCoxGomez_n(SpiralIndex,n,R,z,gamm,sin_pitch);
    }else{
        int n = 1;
        pot = PotCoxGomez_n(SpiralIndex,n,R,z,gamm,sin_pitch);
    }
    return cnst*rad_drop(SpiralIndex,R)*pot;
}

double PotCoxGomezSpiralAmplitude(const int SpiralIndex, double t, double R){
    double rho  = SpiralParam[SpiralIndex].rho0*SpiralAmplitude(SpiralIndex,t,R);
    if(rho==0.e0)   return 0.e0;
    UpdateSpiralPitchAngle(SpiralIndex,t,R);
    double cnst = -4.0*PI*MWPOT_G*SpiralParam[SpiralIndex].hs*rho;
    double pot  = 0.e0;
    if(SpiralParam[SpiralIndex].SpiralModelID==CoxGomezSpiral){
        for(int n=1; n<=3; n++){
            // pot += PotCoxGomez_n(n,t,R,phi,z) with cos(n*gamm) = 1 sech(**) = 1 (i.e. z = 0)
            pot += (Cn(SpiralIndex,n)/Kn(SpiralIndex,n,R)/Dn(SpiralIndex,n,R));
        }
    }else{
        int n = 1;
        pot = (Cn(SpiralIndex,n)/Kn(SpiralIndex,n,R)/Dn(SpiralIndex,n,R));
    }
    return cnst*rad_drop(SpiralIndex,R)*pot;
}

void PotAccCoxGomezSpiral(const int SpiralIndex, double t, double R, double phi, double z, double *Pot, double *a_R, double *a_phi, double *a_z){
    double rho = R>0.e0 ? SpiralParam[SpiralIndex].rho0*SpiralAmplitude(SpiralIndex,t,R) : 0.e0;
    if(rho==0.e0){
        *Pot   = 
        *a_R   = 
        *a_phi = 
        *a_z   = 0.e0;
        return;
    }
    UpdateSpiralPitchAngle(SpiralIndex,t,R);
    const double pitch = SpiralParam[SpiralIndex].p;
    const double sin_pitch = SpiralPitchSine(SpiralIndex);
    const bool analytic_radial = SpiralParam[SpiralIndex].mode==RigidSpiral;
    double cnst = -4.0*PI*MWPOT_G*SpiralParam[SpiralIndex].hs*rho;
    double gamm = SpiralPhase(SpiralIndex,t,R,phi);
    double dgamm_dR = analytic_radial ? SpiralParam[SpiralIndex].m/(-R*RigidSpiralPitch[SpiralIndex].tangent) : 0.;
    double drop = rad_drop(SpiralIndex,R);
    double ddrop_dR = analytic_radial ? -drop/SpiralParam[SpiralIndex].Rs : 0.;
    double pot  = 0.e0;
    double accR = 0.e0;
    double accA = 0.e0;
    double accZ = 0.e0;
    double p = 0.e0, aR = 0.e0, aA = 0.e0, aZ = 0.e0;
    int harmonics = SpiralParam[SpiralIndex].SpiralModelID==CoxGomezSpiral ? 3 : 1;
    for(int n=1; n<=harmonics; n++){
        PotAccCoxGomez_n(SpiralIndex,n,t,R,phi,z,gamm,dgamm_dR,drop,ddrop_dR,sin_pitch,
                         &p,analytic_radial ? &aR : NULL,&aA,&aZ);
        pot  += p;
        accR += aR;
        accA += aA;
        accZ += aZ;
    }
    *Pot   = cnst*pot;
    *a_R   = cnst*accR;
    *a_phi = cnst*accA;
    *a_z   = cnst*accZ;

    if(!analytic_radial){
        // For a transient arm the amplitude, the lifetime and the local pitch
        // angle all depend on R, and the analytic derivative above treats them
        // as constants. Use the total derivative of the potential instead.
        double h = 1.e-5*R;
        double pot_p = PotCoxGomezSpiral(SpiralIndex,t,R+h,phi,z);
        double pot_m = PotCoxGomezSpiral(SpiralIndex,t,R-h,phi,z);
        SetSpiralPitchAngle(SpiralIndex,pitch);     // restore the pitch angle at R
        *a_R = -(pot_p-pot_m)/(2.*h);
    }
    return ; 
}

double ForceRCoxGomezSpiral(const int SpiralIndex, double t, double R, double phi, double z){
    double pot, a_R, a_phi, a_z;
    PotAccCoxGomezSpiral(SpiralIndex,t,R,phi,z,&pot,&a_R,&a_phi,&a_z);
    return a_R;
}

double ForceACoxGomezSpiral(const int SpiralIndex, double t, double R, double phi, double z){
    double pot, a_R, a_phi, a_z;
    PotAccCoxGomezSpiral(SpiralIndex,t,R,phi,z,&pot,&a_R,&a_phi,&a_z);
    return a_phi;
}

double ForceZCoxGomezSpiral(const int SpiralIndex, double t, double R, double phi, double z){
    double pot, a_R, a_phi, a_z;
    PotAccCoxGomezSpiral(SpiralIndex,t,R,phi,z,&pot,&a_R,&a_phi,&a_z);
    return a_z;
}

static bool StoreJunqueiraSpiral(int SpiralIndex, StructJunqueira2013 input){
    if(SpiralIndex<0 || SpiralIndex>=SPIRAL_NUMB || input.m<=0 ||
       !isfinite(input.p) || tan(input.p)==0. || !isfinite(input.m/tan(input.p)) ||
       !isfinite(input.Rs) || !(input.Rs>0.) || !isfinite(input.R0) || !(input.R0>0.) ||
       !isfinite(input.sigma) || !(input.sigma>0.) || !isfinite(input.zeta0) ||
       !isfinite(input.Ws) || !isfinite(input.te) || !isfinite(input.phi0-input.Ws*input.te) ||
       !isfinite(input.t0) || !isfinite(input.t1) || !(input.t1<0. || input.t1>input.t0))
        return false;

    SpiralParam[SpiralIndex] = (StructCoxGomes2002){
        .SpiralModelID = JunqueiraSpiral, .mode = RigidSpiral, .m = input.m,
        .pi = input.p, .Ws = input.Ws, .Rs = input.Rs, .R0 = input.R0,
        .phi0 = input.phi0-input.Ws*input.te, .phi0_final = input.phi0,
        .t0 = input.t0, .t1 = input.t1, .te = input.te
    };
    SetSpiralPitchAngle(SpiralIndex,input.p);
    VcircTable[SpiralIndex].valid = false;
    JunqueiraParam[SpiralIndex].sigma = input.sigma;
    JunqueiraParam[SpiralIndex].zeta0 = input.zeta0;
    return true;
}

void InitializeSpiralPotentialJunqueira2013(int SpiralIndex, StructJunqueira2013 input){
    if(!StoreJunqueiraSpiral(SpiralIndex,input)){
        fprintf(stderr,"%s: invalid Junqueira spiral parameters or slot %d\n",__func__,SpiralIndex);
        exit(EXIT_FAILURE);
    }
}

int InitializeSpiralPotentialJunqueira2013InUnits(const MWPotUnits *units, int SpiralIndex, StructJunqueira2013 input){
    if(!MWPotUnitsAreValid(units))
        return EXIT_FAILURE;
    double length = units->length_kpc;
    double time = units->time_myr*MWPOT_MYR;
    double velocity = units->velocity_kms;
    double omega_unit = velocity/length;
    double strength_unit = velocity*omega_unit;
    if(!isfinite(omega_unit) || !(omega_unit>0.) || !isfinite(strength_unit) || !(strength_unit>0.))
        return EXIT_FAILURE;
    input.Ws *= omega_unit;
    input.Rs *= length;
    input.R0 *= length;
    input.sigma *= length;
    input.zeta0 *= strength_unit;
    input.t0 *= time;
    if(input.t1>=0.)  // Negative t1 selects constant amplitude.
        input.t1 *= time;
    input.te *= time;
    return StoreJunqueiraSpiral(SpiralIndex,input) ? EXIT_SUCCESS : EXIT_FAILURE;
}

static double JunqueiraStrength(int SpiralIndex, double t, double R){
    if(R<=0. || SpiralParam[SpiralIndex].SpiralModelID!=JunqueiraSpiral)
        return 0.;
    return JunqueiraParam[SpiralIndex].zeta0*SpiralAmplitude(SpiralIndex,t,R);
}

double PotJunqueiraSpiralAmplitude(int SpiralIndex, double t, double R){
    double zeta = JunqueiraStrength(SpiralIndex,t,R);
    return zeta==0. ? 0. : -R*(zeta*exp(-R/SpiralParam[SpiralIndex].Rs));
}

// Eq. (6) of Junqueira et al. (2013), with optional derivatives of the potential.
static double JunqueiraField(int SpiralIndex, double t, double R, double phi, double z,
                            double *a_R, double *a_phi, double *a_z, double *rho){
    if(a_R)
        *a_R = *a_phi = *a_z = 0.;
    if(rho)
        *rho = 0.;
    double zeta = JunqueiraStrength(SpiralIndex,t,R);
    if(zeta==0.)
        return 0.;

    double m = SpiralParam[SpiralIndex].m;
    double beta = m*cot(SpiralParam[SpiralIndex].p);
    double radial = R/SpiralParam[SpiralIndex].Rs;
    double vertical = fabs(beta)*(fabs(z)/R);
    if(isinf(radial+vertical))
        return 0.;
    double phase = SpiralPhase(SpiralIndex,t,R,phi);
    double sigma = JunqueiraParam[SpiralIndex].sigma;
    double half_sine = R*sin(0.5*phase)/sigma;
    double groove = 2.*SQ(half_sine);
    double depth = zeta*exp(-(groove+radial+vertical));
    if(depth==0. || (!a_R && !rho))
        return -R*depth;

    // Let S be the positive attenuation exponent. Use derivatives scaled by R.
    double scaled_sine = (R/sigma)*(R*sin(phase)/sigma);
    double R_dS_dR = 2.*groove-beta*scaled_sine+radial-vertical;
    double dS_dphi = m*scaled_sine;
    if(a_R){
        *a_R = depth*(1.-R_dS_dR);
        *a_phi = -depth*dS_dphi;
        // The force has a jump at the sheet. At z=0 use the symmetric value.
        if(z!=0.)
            *a_z = -depth*copysign(fabs(beta),z);
    }
    if(rho){
        double scaled_cosine = SQ(R/sigma)*cos(phase);
        double curvature = 4.*groove-4.*beta*scaled_sine+(SQ(beta)+SQ(m))*scaled_cosine+radial+vertical;
        double laplacian = SQ(1.-R_dS_dR)+SQ(dS_dphi)+SQ(beta)-curvature;
        *rho = -(depth/R)*laplacian/(4.*PI*MWPOT_G);
    }
    return -R*depth;
}

double PotJunqueiraSpiral(int SpiralIndex, double t, double R, double phi, double z){
    return JunqueiraField(SpiralIndex,t,R,phi,z,NULL,NULL,NULL,NULL);
}

void PotAccJunqueiraSpiral(int SpiralIndex, double t, double R, double phi, double z,
                          double *pot, double *a_R, double *a_phi, double *a_z){
    *pot = JunqueiraField(SpiralIndex,t,R,phi,z,a_R,a_phi,a_z,NULL);
}

double ForceRJunqueiraSpiral(int SpiralIndex, double t, double R, double phi, double z){
    double a_R, a_phi, a_z;
    JunqueiraField(SpiralIndex,t,R,phi,z,&a_R,&a_phi,&a_z,NULL);
    return a_R;
}

double ForceAJunqueiraSpiral(int SpiralIndex, double t, double R, double phi, double z){
    double a_R, a_phi, a_z;
    JunqueiraField(SpiralIndex,t,R,phi,z,&a_R,&a_phi,&a_z,NULL);
    return a_phi;
}

double ForceZJunqueiraSpiral(int SpiralIndex, double t, double R, double phi, double z){
    double a_R, a_phi, a_z;
    JunqueiraField(SpiralIndex,t,R,phi,z,&a_R,&a_phi,&a_z,NULL);
    return a_z;
}

double RhoJunqueiraSpiral(int SpiralIndex, double t, double R, double phi, double z){
    double rho;
    JunqueiraField(SpiralIndex,t,R,phi,z,NULL,NULL,NULL,&rho);
    return rho;
}

double SurfaceDensityJunqueiraSpiral(int SpiralIndex, double t, double R, double phi){
    double pot = PotJunqueiraSpiral(SpiralIndex,t,R,phi,0.);
    if(pot==0.)
        return 0.;
    // Integrate Poisson's equation across the jump in the vertical force.
    double beta = SpiralParam[SpiralIndex].m*cot(SpiralParam[SpiralIndex].p);
    return -(pot/R)*fabs(beta)/(2.*PI*MWPOT_G);
}
