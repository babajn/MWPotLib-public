// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

#include "config.h"
#include "SpecialFunctions.h"
#include "SCF.h"
#include <float.h>
#include <stdint.h>

static double sqrt_PI = 0.e0;
static double inv_PI  = 0.e0;

static double phi0 = 0.e0;  // position anlge at final time
static double Wb   = 0.e0;  // pattern speed

///// Hernquist & Ostriker (1992) //////
// spherical coordinate 
//#define HO92_N_MAX  (22)   // radial
//#define HO92_L_MAX  (10)   // polar
//#define HO92_M_MAX  (0)    // azimuthal
static int HO92_N_MAX = 22; // radial
static int HO92_L_MAX = 10; // polar
static int HO92_M_MAX =  4; // azimuthal
typedef struct {
    double cosine;
    double sine;
} HO92Coefficient;
static HO92Coefficient *HO92_coefficients;
static double *HO92_radial_normalizations;
static double *HO92_angular_normalizations;
static int first_HO92 = true;
static double M_HO92  = 1.e+4*MWPOT_MSUN;
static double R_HO92  = 10.0*MWPOT_KPC;
//static double R_HO92  = 1.e-2*MWPOT_KPC;
static double R2_HO92; // = SQ(0.01*MWPOT_KPC);
static double R3_HO92; // = CUBE(0.01*MWPOT_KPC);

static inline HO92Coefficient *HO92CoefficientAt(int n, int l, int m){
    size_t l_count = (size_t)HO92_L_MAX+1, m_count = (size_t)HO92_M_MAX+1;
    return &HO92_coefficients[((size_t)n*l_count+l)*m_count+m];
}

static double CoeffHO92_Knl(int n, int l){
    // eq.(2.23) of HO92
    return 0.5*n*(n+4.*l+3.) + (l+1.)*(2.*l+1.);
}

static double CoeffHO92_Nlm(int l, int m){
    // eq.(3.15) of HO92
    return ((2.*l+1.)/(4.*PI))*(2.-KroneckerDelt(m,0))*Factorial(l-m)/Factorial(l+m);
}

static double CoeffHO92_Anl(int n, int l){
    // eq.(2.31)(2.33)(3.11) of HO92
    // eq.(11) of Shin et al. (2017)
    return -(pow(2,8.*l+6.)/CoeffHO92_Knl(n,l)/4./PI)*Factorial(n)*(n+2.*l+1.5)*pow(GammaFunc(2.*l+1.5),2)/GammaFunc(n+4.*l+3.);
}

void InitializeMultipoleCoefficientsHernquistOstriker1992(int n, int l, int m){
    if(MPIGetMyID() == MPI_ROOT_RANK)
        fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);

    if(n<0 || l<0 || m<0){
        fprintf(stderr,"Hernquist-Ostriker expansion orders must be nonnegative.\n");
        exit(EXIT_FAILURE);
    }
    size_t n_count = (size_t)n+1, l_count = (size_t)l+1, m_count = (size_t)m+1;
    HO92Coefficient *coefficients = NULL;
    double *normalizations = NULL;
    if(n_count<=SIZE_MAX/l_count && n_count*l_count<=SIZE_MAX/m_count){
        size_t radial_count = n_count*l_count, angular_count = l_count*m_count;
        coefficients = calloc(radial_count*m_count,sizeof *coefficients);
        if(coefficients && radial_count<=SIZE_MAX-angular_count)
            normalizations = calloc(radial_count+angular_count,sizeof *normalizations);
    }
    if(!coefficients || !normalizations){
        free(coefficients);
        free(normalizations);
        fprintf(stderr,"Could not allocate Hernquist-Ostriker coefficients for orders (%d,%d,%d).\n",n,l,m);
        exit(EXIT_FAILURE);
    }
    double *angular_normalizations = normalizations+n_count*l_count;
    for(int degree=0; degree<=l; degree++){
        // This bound keeps the intermediate Gamma product in double precision range.
        // Larger orders retain evaluation-time handling, including skipped zero coefficients.
        for(int order=0; order<=n; order++)
            normalizations[(size_t)degree*n_count+order] = order+4.*degree+3.<=128.
                                                         ? CoeffHO92_Anl(order,degree) : NAN;
        for(int order=0; order<=MIN(degree,m); order++){
            // Multiplying the largest factorial by the angular prefactor can overflow.
            bool safe = (size_t)degree+order<=GSL_SF_FACT_NMAX && degree-order<GSL_SF_FACT_NMAX;
            angular_normalizations[(size_t)degree*m_count+order] = safe ? CoeffHO92_Nlm(degree,order) : NAN;
        }
    }
    free(HO92_coefficients);
    free(HO92_radial_normalizations);
    HO92_coefficients = coefficients;
    HO92_radial_normalizations = normalizations;
    HO92_angular_normalizations = angular_normalizations;

    phi0 = 0.e0*DegToRad;                   // negative for clockwise
    Wb   = 0.e0*MWPOT_KMS/MWPOT_KPC;   // negative for clockwise

    HO92_N_MAX = n; // radial
    HO92_L_MAX = l; // polar
    HO92_M_MAX = m; // azimuthal

    fprintf(stderr," M_HO92 = %e R_HO92 = %e\n",M_HO92,R_HO92);
    R2_HO92 = SQ(R_HO92);
    R3_HO92 = CUBE(R_HO92);
    fprintf(stderr," M_HO92/R_HO92 = %e \n",M_HO92/R_HO92);
    fprintf(stderr," M_HO92/SQ(R_HO92) = %e \n",M_HO92/R2_HO92);
    fprintf(stderr," M_HO92/CUBE(R_HO92) = %e\n",M_HO92/R3_HO92);
    
    inv_PI  = 1./PI;
    sqrt_PI = sqrt(PI);

    first_HO92 = false;
    ResetMultipoleCoefficientsHernquistOstriker1992();

    return ;
}

// P_l^m(cos(theta))/sin(theta) for m >= 1, with the sine factored out
// before the degree recurrence so the result also holds at the poles.
static double HO92LegendreOverSin(int l, int m, double cos_theta, double sin_theta){
    double previous = 0.;
    double scaled = -1.;
    double abs_sin = fabs(sin_theta);
    for(int k=2; k<=m; k++)
        scaled *= -(2.*k-1.)*abs_sin;
    for(int degree=m+1; degree<=l; degree++){
        double next = ((2.*degree-1.)*cos_theta*scaled-(degree+m-1.)*previous)/(degree-m);
        previous = scaled;
        scaled = next;
    }
    return sin_theta<0. ? -scaled : scaled;
}

static void RhoPotBasisSetHernquistOstriker1992_Body(int n, int l, double r,
                                                     double *rho_nl, double *pot_nl, double *dpot_nl,
                                                     double *rho_cusp_nl){
    double one_plus_r = 1.+r;
    double xi   = (r-1.)/one_plus_r;
    double Cn   = GegenbauerFunc(n  ,2.*l+1.5,xi);
    double Cnm1 = GegenbauerFunc(n-1,2.*l+2.5,xi);
    double dCn = (8.*l+6.)*Cnm1/SQ(one_plus_r);
    double r_power_minus_one = rho_cusp_nl ? 0. : pow(r,l-1.);
    double r_power = pow(r,l);
    double envelope = pow(one_plus_r,-2.*l-1.);

    // eq.(2.25)(3.9) of HO92
    double Knl = CoeffHO92_Knl(n,l);
    if(rho_cusp_nl){
        // At r=0 for l=0, keep the 1/r coefficient and the finite term separately.
        *rho_cusp_nl = Knl*Cn/sqrt_PI;
        *rho_nl = Knl*(dCn-3.*Cn)/sqrt_PI;
    }else{
        *rho_nl = Knl*r_power_minus_one*pow(one_plus_r,-2.*l-3.)*Cn/sqrt_PI;
    }
    // eq.(2.25)(3.10) of HO92
    *pot_nl  = -2.*sqrt_PI*r_power*envelope*Cn;
    // Differentiate the product so Gegenbauer nodes and r=0 are regular.
    double radial = r_power*envelope;
    double d_radial = -(2.*l+1.)*radial/one_plus_r;
    if(l>0)
        d_radial += l*r_power_minus_one*envelope;
    *dpot_nl = -2.*sqrt_PI*(d_radial*Cn+radial*dCn);

    return ;
}

static double RhoBasisSetHernquistOstriker1992_Body(int n, int l, double r){
    // eq.(2.25)(3.9) of HO92
    double xi = (r-1.)/(r+1.);
    return CoeffHO92_Knl(n,l)*pow(r,l-1.)*pow(1.+r,-2.*l-3.)*GegenbauerFunc(n,2.*l+1.5,xi)/sqrt_PI;
}
double RhoBasisSetHernquistOstriker1992_cos(int n, int l, int m, double r, double theta, double phi){
    // eq.(2.24) of HO92; Table 1 of Shin et al. 2017
    return RhoBasisSetHernquistOstriker1992_Body(n,l,r)*SphecialHarmonicsFuncYlm_cos(l,m,theta,phi);
}
double RhoBasisSetHernquistOstriker1992_sin(int n, int l, int m, double r, double theta, double phi){
    // eq.(2.24) of HO92; Table 1 of Shin et al. 2017
    return RhoBasisSetHernquistOstriker1992_Body(n,l,r)*SphecialHarmonicsFuncYlm_sin(l,m,theta,phi);
}

static double PotBasisSetHernquistOstriker1992_Body(int n, int l, double r){
    // eq.(2.25)(3.10) of HO92
    double xi = (r-1.)/(r+1.);
    return -2.*sqrt_PI*pow(r,l)*pow(1.+r,-2.*l-1.)*GegenbauerFunc(n,2.*l+1.5,xi);
}
double PotBasisSetHernquistOstriker1992_cos(int n, int l, int m, double r, double theta, double phi){
    // eq.(2.25) of HO92; Table 1 of Shin et al. 2017
    return PotBasisSetHernquistOstriker1992_Body(n,l,r)*SphecialHarmonicsFuncYlm_cos(l,m,theta,phi);
}
double PotBasisSetHernquistOstriker1992_sin(int n, int l, int m, double r, double theta, double phi){
    // eq.(2.25) of HO92; Table 1 of Shin et al. 2017
    return PotBasisSetHernquistOstriker1992_Body(n,l,r)*SphecialHarmonicsFuncYlm_sin(l,m,theta,phi);
}

static int calc_coeff_HO92 = true;
void ResetMultipoleCoefficientsHernquistOstriker1992(void){
    calc_coeff_HO92 = true;
    return ;
}
void CalcMultipoleCoefficientsHernquistOstriker1992(int Npar, double *mass, double *r, double *phi, double *theta){
    
    if(first_HO92==true){
        fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        exit(1);
        //InitializeMultipoleCoefficientsHernquistOstriker1992();
    }

    if(calc_coeff_HO92==true){
        if(MPIGetMyID() == MPI_ROOT_RANK){
            fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
            fprintf(stderr," Hernquist & Ostrike 1992: (n,l,m) = (%d,%d,%d)\n",HO92_N_MAX,HO92_L_MAX,HO92_M_MAX);
        }
        // eq.(3.17) of HO92
        // see also eq.(13) of Shin+2017 
        int count = 0;
        for(int n=0; n<=HO92_N_MAX; n++){
        for(int l=0; l<=HO92_L_MAX; l++){
        for(int m=0; m<=HO92_M_MAX; m++){
            HO92Coefficient *coefficient = HO92CoefficientAt(n,l,m);
            *coefficient = (HO92Coefficient){0.};
            if(fabs(m)>l||l<0)   continue;
            for(int k=0; k<Npar; k++){
                double Plm    = AssociatedLegendreFunc(l,m,cos(theta[k]));
                double pot_nl = PotBasisSetHernquistOstriker1992_Body(n,l,r[k]/R_HO92);
                coefficient->cosine += (mass[k]/M_HO92)*pot_nl*Plm*cos(m*phi[k]);
                coefficient->sine += (mass[k]/M_HO92)*pot_nl*Plm*sin(m*phi[k]);
            }
            count ++;
#if 0 
            fprintf(stderr,"Npar = %d (m,l,n) = (%d,%d,%d) Sig_(cos,sin) = (%e,%e)\n",
                    Npar,m,l,n,coefficient->cosine,coefficient->sine);
#endif
        }}}
        
        if(MPIGetMyID() == MPI_ROOT_RANK){
            fprintf(stderr," Hernquist & Ostrike 1992: (n,l,m) = (%d,%d,%d)\n",HO92_N_MAX,HO92_L_MAX,HO92_M_MAX);
            fprintf(stderr," a total number of coefficient (Hernquist & Ostrike 1992) = %d\n",count);
        }

        calc_coeff_HO92 = false;
    }

    return ;
}

void RhoPotAccHernquistOstriker1992(double t, double r, double phi, double theta, 
                                    double *rho, double *pot, double *a_rad, double *a_phi, double *a_theta){
    
    // Normalize coordinates to the basis length.
    double ra        = r/R_HO92;
    bool at_origin   = (ra==0.);
    double inv_r     = at_origin ? 0. : 1./ra;
    double cos_theta = cos(theta);
    double sin_theta = sin(theta);
    double polar_sin = theta==PI ? 0. : sin_theta;
    double abs_polar_sin = fabs(polar_sin);
    double gamm      = phi - (phi0 + Wb*t); //BarPhaseWang2012(t,phi);
    
    // calc. in dimensionless
    *rho     = 
    *pot     = 
    *a_rad   = 
    *a_phi   =
    *a_theta = 0.e0;
    double cusp_sum = 0., cusp_scale = 0.;
    double A_nl, rho_nl, pot_nl, dpot_nl;
    for(int l=0; l<=HO92_L_MAX; l++){
        const double *radial_normalizations = HO92_radial_normalizations+(size_t)l*((size_t)HO92_N_MAX+1);
        const double *angular_normalizations = HO92_angular_normalizations+(size_t)l*((size_t)HO92_M_MAX+1);
        double rho_cusp_nl;
        double *rho_cusp = at_origin && l==0 ? &rho_cusp_nl : NULL;
        double Plm_over_sin = 0.;
        //for(int m=0; m<=MIN(l,HO92_M_MAX); m++){
        for(int m=0; m<=HO92_M_MAX; m++){
            if(m>l)   continue;
            double Alm_r = 0.e0;
            double Blm_r = 0.e0;
            double Clm_r = 0.e0;
            double Dlm_r = 0.e0;
            double Elm_r = 0.e0;
            double Flm_r = 0.e0;
            for(int n=0; n<=HO92_N_MAX; n++){
                HO92Coefficient coefficient = *HO92CoefficientAt(n,l,m);
                if(coefficient.cosine==0.e0 && coefficient.sine==0.e0)    continue;
                A_nl = radial_normalizations[n];
                if(isnan(A_nl))
                    A_nl = CoeffHO92_Anl(n,l);
                RhoPotBasisSetHernquistOstriker1992_Body(n,l,ra,&rho_nl,&pot_nl,&dpot_nl,rho_cusp);
                if(rho_cusp){
                    double term = A_nl*rho_cusp_nl*coefficient.cosine;
                    cusp_sum += term;
                    cusp_scale += fabs(term);
                }
                // rho; eq.(3.17) of HO92; eq.(10) of Shin+2017 
                Alm_r += A_nl*rho_nl *coefficient.cosine;
                Blm_r += A_nl*rho_nl *coefficient.sine;
                // pot; eq.(3.17) of HO92; eq.(10) of Shin+2017 
                Clm_r += A_nl*pot_nl *coefficient.cosine;
                Dlm_r += A_nl*pot_nl *coefficient.sine;
                // acc; eq.(3.25) of HO92; eq.(15) of Shin+2017
                Elm_r += A_nl*dpot_nl*coefficient.cosine;
                Flm_r += A_nl*dpot_nl*coefficient.sine;
            }
            double Plm      = at_origin && l==1 ? (m==0 ? cos_theta : -sin_theta)
                                                : AssociatedLegendreFunc(l,m,cos_theta);
            double cos_mphi = cos(m*gamm);
            double sin_mphi = sin(m*gamm);
            double Nlm      = angular_normalizations[m];
            if(isnan(Nlm))
                Nlm = CoeffHO92_Nlm(l,m);
            // eq.(3.12) of HO92; eq.(9) of Shin+2017
            *rho     +=  Plm  *Nlm*(Alm_r*cos_mphi + Blm_r*sin_mphi);
            // eq.(3.13) of HO92; eq.(9) of Shin+2017
            *pot     +=  Plm  *Nlm*(Clm_r*cos_mphi + Dlm_r*sin_mphi);
            // eq.(3.21)-(3.23) of HO92; eq.(14) of Shin+2017
            *a_rad   += -Plm  *Nlm*(Elm_r*cos_mphi + Flm_r*sin_mphi);
            if(!at_origin){
                double Plmp1_over_sin = m<l ? HO92LegendreOverSin(l,m+1,cos_theta,polar_sin) : 0.;
                // dP_l^m/dtheta = m*cos(theta)*P_l^m/sin(theta) + P_l^(m+1)
                // on [0, pi]. The next scaled term also serves the following m.
                double dPlm = m*cos_theta*Plm_over_sin+abs_polar_sin*Plmp1_over_sin;
                *a_theta += -dPlm *Nlm*(Clm_r*cos_mphi + Dlm_r*sin_mphi)*inv_r;
                if(m>0)
                    *a_phi += -m*Plm_over_sin*Nlm*(Dlm_r*cos_mphi - Clm_r*sin_mphi)*inv_r;
                Plm_over_sin = Plmp1_over_sin;
            }else if(l==1){
                // Only l=1 contributes to the angular force in the limit r -> 0.
                // Its potential divided by r tends to the radial derivative.
                double dPlm = m==0 ? -sin_theta : -cos_theta;
                *a_theta += -dPlm*Nlm*(Elm_r*cos_mphi + Flm_r*sin_mphi);
                if(m==1)
                    *a_phi += Nlm*(Flm_r*cos_mphi - Elm_r*sin_mphi);
            }
        }
    }

    // A residual cusp above the roundoff of the l=0 sum gives a divergent density.
    if(at_origin && fabs(cusp_sum)>(HO92_N_MAX+8.)*DBL_EPSILON*cusp_scale)
        *rho = copysign(INFINITY,cusp_sum);

    // Restore native units.
    *rho     *= (M_HO92/R3_HO92);
    *pot     *= (MWPOT_G*M_HO92/R_HO92 );
    *a_rad   *= (MWPOT_G*M_HO92/R2_HO92);
    *a_theta *= (MWPOT_G*M_HO92/R2_HO92);
    *a_phi   *= (MWPOT_G*M_HO92/R2_HO92);

    return ;
}


///// Aoki & Iye (1978) //////
// cylindrical coordinate
//#define AI78_N_MAX  (22)    // radial
#define AI78_N_MAX  (44)    // radial
#define AI78_M_MAX  (10)    // azimuthal
static double AI78_Sigma_nm_cos[AI78_N_MAX+1][AI78_M_MAX+1];
static double AI78_Sigma_nm_sin[AI78_N_MAX+1][AI78_M_MAX+1];
static int first_AI78 = true;
static double M_AI78  = MWPOT_MSUN;
static double a_AI78  = MWPOT_KPC;
static double a2_AI78; // = SQ(0.01*MWPOT_KPC);
static double a3_AI78;
static double hz_AI78; 
void InitializeMultipoleCoefficientsAokiIye1978(void){
    
    if(MPIGetMyID() == MPI_ROOT_RANK)
        fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
   
    phi0 = 0.e0*DegToRad;                   // negative for clockwise
    Wb   = 0.e0*MWPOT_KMS/MWPOT_KPC;   // negative for clockwise

    a2_AI78 = SQ(a_AI78);
    a3_AI78 = CUBE(a_AI78);

    hz_AI78 = 0.3*MWPOT_KPC;
    
    inv_PI  = 1./PI;
    sqrt_PI = sqrt(PI);

    first_AI78 = false;
    memset(AI78_Sigma_nm_cos,0,sizeof AI78_Sigma_nm_cos);
    memset(AI78_Sigma_nm_sin,0,sizeof AI78_Sigma_nm_sin);
    ResetMultipoleCoefficientsAokiIye1978();
        
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," a_AI78  = %f kpc\n",a_AI78 /MWPOT_KPC);
        fprintf(stderr," hz_AI78 = %f kpc\n",hz_AI78/MWPOT_KPC);
    }

    return ;
}

static double CoeffAI78_Nnm(int n, int m){
    // eq.(18) of Shin et al. 2017
    return -2.*(2.-KroneckerDelt(m,0))*Factorial(n-m)/Factorial(n+m);
}

static void RhoPotBasisSetAokiIye1978_Body(int n, int m, double Ra, double *rho_nm, double *pot_nm, double *dpot_nm){
    double Ra2  = SQ(Ra);
    double xi   = (Ra2-1.)/(Ra2+1.);
    double dxi  = (1.-xi)*2*Ra/(Ra2+1.);  // dxi/dRa;
    double Pnm  = AssociatedLegendreFunc(n,m,xi);
    double dPnm = dxi*AssociatedLegendreFunc_deriv(n,m,xi); // dPnm(xi)/dRa = dPnm(xi)/dxi * dxi/dRa

    // eq.(3.9) of AI78; eq.(18) of Shin et al. 2017
    //*rho_nm  = (2*n+1)*AssociatedLegendreFunc(n,m,xi)*pow(1./(Ra2+1.),1.5)*0.5/PI;
    *rho_nm  = (n+0.5)*Pnm*pow(Ra2+1.,-1.5)*inv_PI;
    
    // eq.(3.13) of AI78; eq.(18) of Shin et al. 2017
    //*pot_nm  =  -AssociatedLegendreFunc(n,m,xi)*sqrt(1./(Ra2+1.));
    *pot_nm  = -Pnm*sqrt(1./(Ra2+1.));

    // Radial derivative of pot_nm with respect to Ra.
    *dpot_nm = Ra*pow(Ra2+1.,-1.5)*Pnm - pow(Ra2+1.,-0.5)*dPnm;

    return ;
}

static double RhoBasisSetAokiIye1978_Body(int n, int m, double Ra){
    // eq.(3.9) of AI78; eq.(18) of Shin et al. 2017
    double Ra2 = SQ(Ra);
    double xi  = (Ra2-1.)/(Ra2+1.);
    return (2*n+1)*AssociatedLegendreFunc(n,m,xi)*pow(1./(Ra2+1.),1.5)*0.5/PI;
}
static double RhoBasisSetAokiIye1978_BodyNative(int n, int m, double R){
    // eq.(3.9) of AI78; eq.(18) of Shin et al. 2017
    return (M_AI78/SQ(a_AI78))*RhoBasisSetAokiIye1978_Body(n,m,R);
}
double RhoBasisSetAokiIye1978_cos(int n, int m, double R, double phi){
    // eq.(3.9) of AI78
    return RhoBasisSetAokiIye1978_Body(n,m,R)*cos(m*phi);
}
double RhoBasisSetAokiIye1978_sin(int n, int m, double R, double phi){
    // eq.(3.9) of AI78
    return RhoBasisSetAokiIye1978_Body(n,m,R)*sin(m*phi);
}

static double PotBasisSetAokiIye1978_Body(int n, int m, double Ra){
    // eq.(3.13) of AI78; eq.(18) of Shin et al. 2017
    double Ra2 = SQ(Ra);
    double xi  = (Ra2-1.)/(Ra2+1.);
    return -AssociatedLegendreFunc(n,m,xi)*sqrt(1./(Ra2+1.));
}
static double PotBasisSetAokiIye1978_BodyNative(int n, int m, double R){
    // eq.(3.13) of AI78; eq.(18) of Shin et al. 2017
    return -(MWPOT_G*M_AI78/a_AI78)*PotBasisSetAokiIye1978_Body(n,m,R);
}
double PotBasisSetAokiIye1978_cos(int n, int m, double R, double phi){
    // eq.(3.13) of AI78
    return PotBasisSetAokiIye1978_Body(n,m,R)*cos(m*phi);
}
double PotBasisSetAokiIye1978_sin(int n, int m, double R, double phi){
    // eq.(3.13) of AI78
    return PotBasisSetAokiIye1978_Body(n,m,R)*sin(m*phi);
}

static double dPotBasisSetAokiIye1978_Body(int n, int m, double R){
    fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
    exit(1);
    return 0.e0;
}

static int calc_coeff_AI78 = true;
void ResetMultipoleCoefficientsAokiIye1978(void){
    calc_coeff_AI78 = true;
    return ;
}
void CalcMultipoleCoefficientsAokiIye1978(int Npar, double *mass, double *R, double *phi, double *z){
    
    if(first_AI78==true)
        InitializeMultipoleCoefficientsAokiIye1978();
    
    if(calc_coeff_AI78==true){
        if(MPIGetMyID() == MPI_ROOT_RANK)
            fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        // dimensionless
        int count = 0;
        for(int n=0; n<=AI78_N_MAX; n++){
        for(int m=0; m<=AI78_M_MAX; m++){
            AI78_Sigma_nm_cos[n][m] = 
            AI78_Sigma_nm_sin[n][m] = 0.e0;
            for(int k=0; k<Npar; k++){
                double pot_nm = PotBasisSetAokiIye1978_Body(n,m,R[k]/a_AI78);  // dimensionless
                AI78_Sigma_nm_cos[n][m] += (mass[k]/M_AI78)*pot_nm*cos(m*phi[k]);
                AI78_Sigma_nm_sin[n][m] += (mass[k]/M_AI78)*pot_nm*sin(m*phi[k]);
            }
            count ++;
            //fprintf(stderr,"(m,n) = (%d,%d) Sig_(cos,sin) = (%e,%e)\n",m,n,AI78_Sigma_nm_cos[n][m],AI78_Sigma_nm_sin[n][m]);
        }}
        if(MPIGetMyID() == MPI_ROOT_RANK){
            fprintf(stderr," Aoki & Iye 1978: (n,m) = (%d,%d)\n",AI78_N_MAX,AI78_M_MAX);
            fprintf(stderr," a total number of coefficient (Aoki & Iye 1978) = %d\n",count);
        }
        
        calc_coeff_AI78 = false;
    }

    return ;
}

void RhoPotAccAokiIye1978(double t, double R, double phi, double z, 
                          double *rho, double *pot, double *a_R, double *a_phi, double *a_z){

    // Normalize coordinates to the basis length.
    double Ra = R/a_AI78;
    double za = z/a_AI78;
    double gamm  = phi - (phi0 + Wb*t); //BarPhaseWang2012(t,phi);

    // calc. in dimensionless
    *rho   = 
    *pot   = 
    *a_R   = 
    *a_phi =
    *a_z   = 0.e0;
    double rho_nm, pot_nm, dpot_nm;
    for(int n=0; n<=AI78_N_MAX; n++){
        //for(int m=0; m<=AI78_M_MAX; m++){
        for(int m=0; m<=MIN(n,AI78_M_MAX); m++){
            if(AI78_Sigma_nm_cos[n][m]==0.e0&&AI78_Sigma_nm_sin[n][m]==0.e0)    continue;
            double cos_mphi = cos(m*gamm);
            double sin_mphi = sin(m*gamm);
            double Nnm      = CoeffAI78_Nnm(n,m);
            RhoPotBasisSetAokiIye1978_Body(n,m,Ra,&rho_nm,&pot_nm,&dpot_nm);
            double Anm_r    = rho_nm *AI78_Sigma_nm_cos[n][m];
            double Bnm_r    = rho_nm *AI78_Sigma_nm_sin[n][m];
            double Cnm_r    = pot_nm *AI78_Sigma_nm_cos[n][m];
            double Dnm_r    = pot_nm *AI78_Sigma_nm_sin[n][m]; 
            double Enm_r    = dpot_nm*AI78_Sigma_nm_cos[n][m]; 
            double Fnm_r    = dpot_nm*AI78_Sigma_nm_sin[n][m]; 
            // eq.(16) of Shin et al. 2017
            *rho   +=  Nnm*(Anm_r*cos_mphi + Bnm_r*sin_mphi);
            *pot   +=  Nnm*(Cnm_r*cos_mphi + Dnm_r*sin_mphi);
            // eq.(20) of Shin et al. 2017
            *a_R   += -Nnm*(Enm_r*cos_mphi + Fnm_r*sin_mphi);
            *a_phi += -Nnm*(Dnm_r*cos_mphi - Cnm_r*sin_mphi)*m/Ra;
#if 0 
            fprintf(stderr,"(m,n) = (%d,%d) Sig_(cos,sin) = (%e,%e)\n",m,n,AI78_Sigma_nm_cos[n][m],AI78_Sigma_nm_sin[n][m]);
            fprintf(stderr,"  (Anm,Bnm,Cnm,Dnm) = (%e,%e,%e,%e)\n",Anm_r,Bnm_r,Cnm_r,Dnm_r);
            fprintf(stderr,"  (Nnm,rho_nm,pot_nm,dpot_nm) = (%e,%e,%e,%e)\n",Nnm,rho_nm,pot_nm,dpot_nm);
#endif
        }
    }

    // Restore native units.
    *rho   *= (M_AI78/a3_AI78);
    *pot   *= (MWPOT_G*M_AI78/a_AI78 );
    *a_R   *= (MWPOT_G*M_AI78/a2_AI78);
    *a_phi *= (MWPOT_G*M_AI78/a2_AI78);
    //*a_z   *= (MWPOT_G*M_AI78/a2_AI78);

#if 0 
    *rho   *= 1./16.;
    *pot   *= 1.;
    *a_R   *= 1.;
    *a_phi *= 1.;
    *a_z   *= 1.;
#endif
                
    return ;
}

void RhoPotAccAokiIye1978ThickDisk(double t, double R, double phi, double z, 
                          double *rho, double *pot, double *a_R, double *a_phi, double *a_z){
    // Normalize coordinates to the basis length.
    double Ra = R/a_AI78;
    double za = z/a_AI78;
    double gamm  = phi - (phi0 + Wb*t); //BarPhaseWang2012(t,phi);

    // calc. in dimensionless
    *rho   = 
    *pot   = 
    *a_R   = 
    *a_phi =
    *a_z   = 0.e0;
    double rho_nm, pot_nm, dpot_nm;
    for(int n=0; n<=AI78_N_MAX; n++){
        //for(int m=0; m<=AI78_M_MAX; m++){
        for(int m=0; m<=MIN(n,AI78_M_MAX); m++){
            if(AI78_Sigma_nm_cos[n][m]==0.e0&&AI78_Sigma_nm_sin[n][m]==0.e0)    continue;
            double cos_mphi = cos(m*gamm);
            double sin_mphi = sin(m*gamm);
            double Nnm      = CoeffAI78_Nnm(n,m);
            RhoPotBasisSetAokiIye1978_Body(n,m,Ra,&rho_nm,&pot_nm,&dpot_nm);
            double Anm_r    = rho_nm *AI78_Sigma_nm_cos[n][m];
            double Bnm_r    = rho_nm *AI78_Sigma_nm_sin[n][m];
            double Cnm_r    = pot_nm *AI78_Sigma_nm_cos[n][m];
            double Dnm_r    = pot_nm *AI78_Sigma_nm_sin[n][m]; 
            double Enm_r    = dpot_nm*AI78_Sigma_nm_cos[n][m]; 
            double Fnm_r    = dpot_nm*AI78_Sigma_nm_sin[n][m]; 
            // eq.(16) of Shin et al. 2017
            *rho   +=  Nnm*(Anm_r*cos_mphi + Bnm_r*sin_mphi);
            *pot   +=  Nnm*(Cnm_r*cos_mphi + Dnm_r*sin_mphi);
            // eq.(20) of Shin et al. 2017
            *a_R   += -Nnm*(Enm_r*cos_mphi + Fnm_r*sin_mphi);
            *a_phi += -Nnm*(Dnm_r*cos_mphi - Cnm_r*sin_mphi)*m/Ra;
#if 0 
            fprintf(stderr,"(m,n) = (%d,%d) Sig_(cos,sin) = (%e,%e)\n",m,n,AI78_Sigma_nm_cos[n][m],AI78_Sigma_nm_sin[n][m]);
            fprintf(stderr,"  (Anm,Bnm,Cnm,Dnm) = (%e,%e,%e,%e)\n",Anm_r,Bnm_r,Cnm_r,Dnm_r);
            fprintf(stderr,"  (Nnm,rho_nm,pot_nm,dpot_nm) = (%e,%e,%e,%e)\n",Nnm,rho_nm,pot_nm,dpot_nm);
#endif
        }
    }

#if 1   // thick disk approximation
    double func_z = 0.5*exp(-fabs(z)/hz_AI78)*(a_AI78/hz_AI78);
    double da_R = 0.e0; // eq.(5) of Shin+2017
    double da_z = 0.e0; // eq.(6) of Shin+2017 
    *rho   *= func_z;
    *pot   += 0.e0; // eq.(3) of Shin+2017 
    *a_R   += da_R; // eq.(5) of Shin+2017
    *a_z    = da_z; // eq.(6) of Shin+2017 
#endif

    // Restore native units.
    *rho   *= (M_AI78/a3_AI78);
    *pot   *= (MWPOT_G*M_AI78/a_AI78 );
    *a_R   *= (MWPOT_G*M_AI78/a2_AI78);
    *a_phi *= (MWPOT_G*M_AI78/a2_AI78);
    //*a_z   *= (MWPOT_G*M_AI78/a2_AI78);

#if 1 
    *rho   *= 1./16.;
    *pot   *= 1.;
    *a_R   *= 1.;
    *a_phi *= 1.;
    *a_z   *= 1.;
#endif
                
    return ;
}

void RhoPotAccAokiIye1978ThickDiskMPI(double t, double R, double phi, double z, 
                          double *rho, double *pot, double *a_R, double *a_phi, double *a_z){
    // Normalize coordinates to the basis length.
    double Ra = R/a_AI78;
    double za = z/a_AI78;
    double gamm  = phi - (phi0 + Wb*t); //BarPhaseWang2012(t,phi);

    // calc. in dimensionless
    *rho   = 
    *pot   = 
    *a_R   = 
    *a_phi =
    *a_z   = 0.e0;
    double rho_nm, pot_nm, dpot_nm;
    double rho_local = 0.e0, pot_local = 0.e0, a_R_local = 0.e0, a_phi_local = 0.e0, a_z_local = 0.e0;
    int rank, numprocs;
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    MPI_Comm_size(MPI_COMM_WORLD,&numprocs);
    for(int n=0; n<=AI78_N_MAX; n++){
        for(int m=rank; m<=MIN(n,AI78_M_MAX); m+=numprocs){
            if(AI78_Sigma_nm_cos[n][m]==0.e0&&AI78_Sigma_nm_sin[n][m]==0.e0)    continue;
            double cos_mphi = cos(m*gamm);
            double sin_mphi = sin(m*gamm);
            double Nnm      = CoeffAI78_Nnm(n,m);
            RhoPotBasisSetAokiIye1978_Body(n,m,Ra,&rho_nm,&pot_nm,&dpot_nm);
            double Anm_r    = rho_nm *AI78_Sigma_nm_cos[n][m];
            double Bnm_r    = rho_nm *AI78_Sigma_nm_sin[n][m];
            double Cnm_r    = pot_nm *AI78_Sigma_nm_cos[n][m];
            double Dnm_r    = pot_nm *AI78_Sigma_nm_sin[n][m]; 
            double Enm_r    = dpot_nm*AI78_Sigma_nm_cos[n][m]; 
            double Fnm_r    = dpot_nm*AI78_Sigma_nm_sin[n][m]; 
            // eq.(16) of Shin et al. 2017
            rho_local   +=  Nnm*(Anm_r*cos_mphi + Bnm_r*sin_mphi);
            pot_local   +=  Nnm*(Cnm_r*cos_mphi + Dnm_r*sin_mphi);
            // eq.(20) of Shin et al. 2017
            a_R_local   += -Nnm*(Enm_r*cos_mphi + Fnm_r*sin_mphi);
            a_phi_local += -Nnm*(Dnm_r*cos_mphi - Cnm_r*sin_mphi)*m/Ra;
        }
    }
#ifdef USE_MPI
    MPI_Barrier(MPI_COMM_WORLD);
#endif

    double rho_global = 0.e0, pot_global = 0.e0, a_R_global = 0.e0, a_phi_global = 0.e0, a_z_global = 0.e0;
    MPI_Allreduce(&rho_local  ,&rho_global  ,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    MPI_Allreduce(&pot_local  ,&pot_global  ,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    MPI_Allreduce(&a_R_local  ,&a_R_global  ,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    MPI_Allreduce(&a_phi_local,&a_phi_global,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    MPI_Allreduce(&a_z_local  ,&a_z_global  ,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    *rho   = rho_global;
    *pot   = pot_global;
    *a_R   = a_R_global;
    *a_phi = a_phi_global;
    *a_z   = a_z_global;

#if 1   // thick disk approximation
    double func_z = 0.5*exp(-fabs(z)/hz_AI78)*(a_AI78/hz_AI78);
    double da_R = 0.e0; // eq.(5) of Shin+2017
    double da_z = 0.e0; // eq.(6) of Shin+2017 
    *rho   *= func_z;
    *pot   += 0.e0; // eq.(3) of Shin+2017 
    *a_R   += da_R; // eq.(5) of Shin+2017
    *a_z    = da_z; // eq.(6) of Shin+2017 
#endif

    // Restore native units.
    *rho   *= (M_AI78/a3_AI78);
    *pot   *= (MWPOT_G*M_AI78/a_AI78 );
    *a_R   *= (MWPOT_G*M_AI78/a2_AI78);
    *a_phi *= (MWPOT_G*M_AI78/a2_AI78);
    //*a_z   *= (MWPOT_G*M_AI78/a2_AI78);

#if 1 
    *rho   *= 1./16.;
    *pot   *= 1.;
    *a_R   *= 1.;
    *a_phi *= 1.;
    *a_z   *= 1.;
#endif
                
    return ;
}

