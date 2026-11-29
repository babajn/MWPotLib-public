#include "config.h"
#include "MilkyWayPotentialLibrary.h"
#include <gsl/gsl_integration.h>

static int failures;

static void CheckClose(const char *label, double actual, double expected, double tolerance){
    if(!isfinite(actual) || !isfinite(expected) || fabs(actual-expected)>tolerance){
        fprintf(stderr,"%s: got %.16g, expected %.16g (tolerance %.3g)\n",
                label,actual,expected,tolerance);
        failures++;
    }
}

static void CheckRelative(const char *label, double actual, double expected, double relative_tolerance){
    CheckClose(label,actual,expected,relative_tolerance*fabs(expected));
}

static void CheckSphericalPotentials(void){
    double mass = 1.e10*MWPOT_MSUN;
    double gm = MWPOT_G*mass;
    double R = 3.*MWPOT_KPC, z = -4.*MWPOT_KPC, r = 5.*MWPOT_KPC;
    CheckRelative("Kepler vertical force",ForceZKepler(R,z,mass),-gm*z/CUBE(r),1.e-12);
    CheckClose("Kepler vertical force at z=0",ForceZKepler(R,0.,mass),0.,0.);

    double E = -gm/(2.*r), L = sqrt(gm*r), Lz = -0.8*L;
    double wr, wp, wt;
    FrequencyKepler(E,L,Lz,mass,&wr,&wp,&wt);
    CheckRelative("Kepler radial frequency",wr,FrequencyRadialKepler(E,L,Lz,mass),1.e-12);
    CheckRelative("Kepler retrograde frequency",wp,FrequencyAzimuthalKepler(E,L,Lz,mass),1.e-12);
    CheckRelative("Kepler latitudinal frequency",wt,FrequencyLatitudinalKepler(E,L,Lz,mass),1.e-12);
    CheckRelative("homogeneous sphere central frequency",FrequencyHomogeneous(0.,mass,r),
                  FrequencyHomogeneous(0.5*r,mass,r),1.e-12);

    double scale = 12.*MWPOT_KPC;
    CheckRelative("NFW central potential",PotNFW(0.,mass,10.*scale,10.),
                  PotNFW(1.e-8*scale,mass,10.*scale,10.),1.e-8);
    CheckRelative("NFW central force limit",ForceNFW_Rs(1.e-10*scale,mass,scale),
                  -gm/(2.*SQ(scale)),1.e-8);
    CheckRelative("NFW scale-radius central potential",PotNFW_Rs(0.,mass,scale),
                  PotNFW_Rs(1.e-8*scale,mass,scale),1.e-8);
}

static void CheckThickExponentialDisk(void){
    const double mass = 1.e10*MWPOT_MSUN, scale = 2.5*MWPOT_KPC;
    const double potential_unit = MWPOT_G*mass/scale;
    // Direct Newtonian integration at the origin for hz=Rd.
    CheckRelative("thick exponential disk at the origin",
                  PotExpDiskThick(0.,0.,mass,scale,scale)/potential_unit,
                  -asinh(1.)/SQRT_2,5.e-4);

    const double radius = 0.8*scale, height = 0.3*scale, thickness = 0.1*scale;
    // Independent Hankel-transform references for the same double-exponential density.
    CheckRelative("thick exponential disk on the vertical axis",
                  PotExpDiskThick(0.,height,mass,scale,thickness)/potential_unit,
                  -0.7934337057345492,5.e-4);
    CheckRelative("thick exponential disk in the plane",
                  PotExpDiskThick(radius,0.,mass,scale,thickness)/potential_unit,
                  -0.7764057334497337,5.e-4);
    double above = PotExpDiskThick(radius,height,mass,scale,thickness)/potential_unit;
    double below = PotExpDiskThick(radius,-height,mass,scale,thickness)/potential_unit;
    CheckRelative("thick exponential disk off the plane",above,-0.6985634755613307,5.e-4);
    CheckRelative("thick exponential disk reflection symmetry",below,above,1.e-13);
}

static void CheckLegendreDerivative(void){
    double x = 0.4, h = 1.e-5;
    double diff = (AssociatedLegendreFunc(4,2,x+h)-AssociatedLegendreFunc(4,2,x-h))/(2.*h);
    CheckRelative("associated Legendre derivative",AssociatedLegendreFunc_deriv(4,2,x),diff,1.e-8);
    diff = (AssociatedLegendreFuncNormalized(4,2,x+h)-AssociatedLegendreFuncNormalized(4,2,x-h))/(2.*h);
    CheckRelative("normalized associated Legendre derivative",
                  AssociatedLegendreFuncNormalized_deriv(4,2,x),diff,1.e-8);
}

static void CheckHernquistOstriker(void){
    const double scale = 10.*MWPOT_KPC, phi = 0.8, theta = 1.1;
    const double mass = 1.e10*MWPOT_MSUN;
    // Equal particles on opposite poles give a pure l=0 expansion through l=1.
    double masses[] = {0.5*mass,0.5*mass};
    double particle_r[] = {3.*scale,3.*scale};
    double particle_phi[] = {0.3,0.3}, particle_theta[] = {0.,PI};
    double rho, pot, a_rad, a_phi, a_theta;
    const double acceleration_unit = MWPOT_G*mass/SQ(scale);
    InitializeMultipoleCoefficientsHernquistOstriker1992(1,1,1);
    CalcMultipoleCoefficientsHernquistOstriker1992(2,masses,particle_r,particle_phi,particle_theta);

    // At r = scale, C_1 vanishes but its radial derivative is nonzero.
    double plus, minus, unused, h = 1.e-5*scale;
    RhoPotAccHernquistOstriker1992(0.,scale,phi,theta,&rho,&pot,&a_rad,&a_phi,&a_theta);
    RhoPotAccHernquistOstriker1992(0.,scale+h,phi,theta,&rho,&plus,&unused,&a_phi,&a_theta);
    RhoPotAccHernquistOstriker1992(0.,scale-h,phi,theta,&rho,&minus,&unused,&a_phi,&a_theta);
    CheckRelative("Hernquist-Ostriker radial force at the Gegenbauer node",a_rad,-acceleration_unit/32.,1.e-12);
    CheckRelative("Hernquist-Ostriker radial potential derivative at the node",a_rad,(minus-plus)/(2.*h),1.e-8);

    // At this particle radius the l=0 cusp cancels between n=0 and n=1.
    particle_r[0] = particle_r[1] = 1.5*scale;
    ResetMultipoleCoefficientsHernquistOstriker1992();
    CalcMultipoleCoefficientsHernquistOstriker1992(2,masses,particle_r,particle_phi,particle_theta);
    const double polar_angles[] = {0.,theta,PI};
    for(size_t i=0; i<sizeof polar_angles/sizeof polar_angles[0]; i++){
        RhoPotAccHernquistOstriker1992(0.,0.,phi,polar_angles[i],&rho,&pot,&a_rad,&a_phi,&a_theta);
        CheckRelative("Hernquist-Ostriker density at the origin of a cored expansion",rho,
                      1.2*mass/(PI*CUBE(scale)),1.e-12);
        CheckRelative("Hernquist-Ostriker potential at the origin of a cored expansion",pot,
                      -0.8*MWPOT_G*mass/scale,1.e-12);
        CheckClose("Hernquist-Ostriker radial force at the origin of a cored expansion",a_rad,0.,1.e-14*acceleration_unit);
        CheckClose("Hernquist-Ostriker azimuthal force at the origin of a cored expansion",a_phi,0.,0.);
        CheckClose("Hernquist-Ostriker polar force at the origin of a cored expansion",a_theta,0.,0.);
    }

    // A monopole cusp and an equatorial dipole, approached along the north pole.
    masses[0] = mass;
    particle_r[0] = scale;
    particle_theta[0] = 0.5*PI;
    ResetMultipoleCoefficientsHernquistOstriker1992();
    CalcMultipoleCoefficientsHernquistOstriker1992(1,masses,particle_r,particle_phi,particle_theta);
    RhoPotAccHernquistOstriker1992(0.,0.,particle_phi[0]+0.25*PI,0.,&rho,&pot,&a_rad,&a_phi,&a_theta);
    double dipole_component = (35./8.)*acceleration_unit/sqrt(2.);
    CheckRelative("Hernquist-Ostriker dipole azimuthal force at the origin",a_phi,-dipole_component,1.e-12);
    CheckRelative("Hernquist-Ostriker dipole polar force at the origin",a_theta,dipole_component,1.e-12);
    if(!isinf(rho) || rho<0.){
        fprintf(stderr,"Hernquist-Ostriker cusp density at the origin: got %.16g, expected +inf\n",rho);
        failures++;
    }

    // The dipole azimuthal force is independent of theta and scales as (1+r/scale)^-3.
    const double near_poles[] = {0.,1.e-9,PI-1.e-9,PI};
    for(size_t i=0; i<sizeof near_poles/sizeof near_poles[0]; i++){
        RhoPotAccHernquistOstriker1992(0.,scale,particle_phi[0]+0.25*PI,near_poles[i],
                                     &rho,&pot,&a_rad,&a_phi,&a_theta);
        CheckRelative("Hernquist-Ostriker dipole azimuthal force on and near the polar axis",a_phi,
                      -dipole_component/8.,1.e-12);
        CheckRelative("Hernquist-Ostriker dipole polar force on and near the polar axis",a_theta,
                      dipole_component*cos(near_poles[i])/8.,1.e-12);
    }
}

static void CheckAokiIyeKuzmin(void){
    enum { RADIAL_POINTS = 64, AZIMUTH_POINTS = 32, PARTICLES = RADIAL_POINTS*AZIMUTH_POINTS };
    const double mass = 1.e10*MWPOT_MSUN, a = MWPOT_KPC;
    double masses[PARTICLES], radii[PARTICLES], azimuths[PARTICLES], heights[PARTICLES];
    gsl_integration_glfixed_table *table = gsl_integration_glfixed_table_alloc(RADIAL_POINTS);
    if(!table){
        fputs("Could not allocate the Kuzmin disk quadrature table.\n",stderr);
        failures++;
        return;
    }
    // The Kuzmin mass measure is uniform in u = a/sqrt(R^2+a^2).
    for(int j=0; j<RADIAL_POINTS; j++){
        double u, weight;
        gsl_integration_glfixed_point(0.,1.,j,&u,&weight,table);
        for(int k=0; k<AZIMUTH_POINTS; k++){
            int i = j*AZIMUTH_POINTS+k;
            masses[i] = mass*weight/AZIMUTH_POINTS;
            radii[i] = a*sqrt(1.-u*u)/u;
            azimuths[i] = 2.*PI*k/AZIMUTH_POINTS;
            heights[i] = 0.;
        }
    }
    gsl_integration_glfixed_table_free(table);
    ResetMultipoleCoefficientsAokiIye1978();
    CalcMultipoleCoefficientsAokiIye1978(PARTICLES,masses,radii,azimuths,heights);

    const struct {
        const char *name;
        void (*evaluate)(double,double,double,double,double*,double*,double*,double*,double*);
    } disks[] = {{"thin",RhoPotAccAokiIye1978}, {"thick",RhoPotAccAokiIye1978ThickDisk}};
    const double phi = 0.3, h = 1.e-5*a;
    const double exact = -MWPOT_G*mass*a/CUBE(hypot(a,a));
    for(size_t i=0; i<sizeof disks/sizeof disks[0]; i++){
        double rho, pot, a_R, a_phi, a_z, plus, minus, unused;
        char label[96];
        disks[i].evaluate(0.,a,phi,0.,&rho,&pot,&a_R,&a_phi,&a_z);
        disks[i].evaluate(0.,a+h,phi,0.,&rho,&plus,&unused,&a_phi,&a_z);
        disks[i].evaluate(0.,a-h,phi,0.,&rho,&minus,&unused,&a_phi,&a_z);
        snprintf(label,sizeof label,"Aoki-Iye %s disk: Kuzmin radial acceleration",disks[i].name);
        CheckRelative(label,a_R,exact,1.e-10);
        snprintf(label,sizeof label,"Aoki-Iye %s disk: negative radial potential derivative",disks[i].name);
        CheckRelative(label,a_R,(minus-plus)/(2.*h),1.e-8);
    }
}

static void CheckSCFReinitialization(void){
    double mass = 1.e10*MWPOT_MSUN, r = 0.5*MWPOT_KPC, phi = 0.4, theta = 1., z = 0.;
    double hernquist[2][5], disk[2][5];
    ResetMultipoleCoefficientsHernquistOstriker1992();
    ResetMultipoleCoefficientsAokiIye1978();
    for(int run=0; run<2; run++){
        double *ho = hernquist[run], *ai = disk[run];
        InitializeMultipoleCoefficientsHernquistOstriker1992(0,0,0);
        CalcMultipoleCoefficientsHernquistOstriker1992(1,&mass,&r,&phi,&theta);
        RhoPotAccHernquistOstriker1992(0.,8.*MWPOT_KPC,0.7,1.,ho,ho+1,ho+2,ho+3,ho+4);

        InitializeMultipoleCoefficientsAokiIye1978();
        CalcMultipoleCoefficientsAokiIye1978(1,&mass,&r,&phi,&z);
        RhoPotAccAokiIye1978(0.,0.9*MWPOT_KPC,0.7,0.,ai,ai+1,ai+2,ai+3,ai+4);
        mass *= 2.;
    }

    const char *fields[] = {"density", "potential", "radial acceleration", "azimuthal acceleration", "last acceleration component"};
    for(size_t i=0; i<sizeof fields/sizeof fields[0]; i++){
        char label[96];
        snprintf(label,sizeof label,"Hernquist-Ostriker reinitialization: %s",fields[i]);
        CheckRelative(label,hernquist[1][i],2.*hernquist[0][i],1.e-12);
        snprintf(label,sizeof label,"Aoki-Iye reinitialization: %s",fields[i]);
        CheckRelative(label,disk[1][i],2.*disk[0][i],1.e-12);
    }
}

static void CheckModelGradient(int model, const double position_kpc[3], int *spirals, int *bars){
    double t = 5.2*MWPOT_GYR, h = 1.e-5*MWPOT_KPC;
    double pos[3], acc[3], combined_acc[3], potential, combined_potential;
    char model_name[100], label[256];
    GetMilkyWayModelName(model,model_name);
    for(int dim=0; dim<3; dim++)
        pos[dim] = position_kpc[dim]*MWPOT_KPC;

    GravitationalForcePotentialTotal(t,pos,acc,&potential,model);
    GravitationalForcePotentialTotalBarSpiral(t,pos,combined_acc,&combined_potential,model,spirals,bars);
    double R = hypot(pos[0],pos[1]), phi = atan2(pos[1],pos[0]);
    snprintf(label,sizeof label,"%s Cartesian and cylindrical potential",model_name);
    CheckRelative(label,potential,Potential2DTotal(t,R,phi,pos[2],model,spirals,bars),1.e-12);
    snprintf(label,sizeof label,"%s combined potential without extra perturbations",model_name);
    CheckRelative(label,combined_potential,potential,1.e-12);

    for(int dim=0; dim<3; dim++){
        double ref = pos[dim], plus, minus, scratch[3];
        pos[dim] = ref+h;
        GravitationalForcePotentialTotal(t,pos,scratch,&plus,model);
        pos[dim] = ref-h;
        GravitationalForcePotentialTotal(t,pos,scratch,&minus,model);
        pos[dim] = ref;
        double expected = (minus-plus)/(2.*h);
        snprintf(label,sizeof label,"%s force component %d at (%g, %g, %g) kpc",
                 model_name,dim,position_kpc[0],position_kpc[1],position_kpc[2]);
        CheckClose(label,acc[dim],expected,0.0062+2.e-6*fabs(expected));
        CheckClose("combined force without extra perturbations",combined_acc[dim],acc[dim],0.);
    }
}

// The bulge, disk and halo rotation curves add up to the total one.
static void CheckRotationCurveComponents(int model){
    char name[100], label[256];
    GetMilkyWayModelName(model,name);
    for(int k=0; k<3; k++){
        double R = (2.+6.*k)*MWPOT_KPC;
        double sum = SQ(CircularVelocityBulge(R,model))+SQ(CircularVelocityDisk(R,model))
                    +SQ(CircularVelocityDarkHalo(R,model));
        snprintf(label,sizeof label,"%s rotation curve components at R = %g kpc",name,R/MWPOT_KPC);
        CheckRelative(label,sum,SQ(CircularVelocity(R,model)),1.e-10);
    }
}

static void CheckGalacticModels(void){
    int spirals[GetNumberOfSpirals()], bars[GetNumberOfBars()];
    for(int i=0; i<GetNumberOfSpirals(); i++)
        spirals[i] = NoSpiralModel;
    for(int i=0; i<GetNumberOfBars(); i++)
        bars[i] = NoBarModel;

    const double samples[][3] = {{5.1,2.3,0.7}, {-1.4,-0.8,-0.4}, {0.,0.,1.}};
    for(int model=0; model<=MWModelIrrgang2013ModelII; model++){
        if(model==NumberOfMWModel || model==MWModelBaba2018UserInput)
            continue;
        if(model==MWModelBinneyLogarithmic)
            InitializeMilkyWayPotentialBinneyLogarithmic(220.*MWPOT_KMS,0.5*MWPOT_KPC,0.9);
        else
            InitializeMilkyWayPotential(model);
        for(size_t i=0; i<sizeof samples/sizeof samples[0]; i++)
            CheckModelGradient(model,samples[i],spirals,bars);
        CheckRotationCurveComponents(model);
    }
}

static void CheckBovyParameterChanges(void){
    const int model = MWModelBovy2015;
    const double radius_factor = 0.8, bulge_scale = (1.9*MWPOT_KPC)*radius_factor;
    const double bulge_slope = 1.8;
    double smbh_mass = GetSMBHMass(), smbh_radius = GetSMBHRadius();
    InitializeMilkyWayPotential(model);
    SetBulgeMass(1.2,model);
    SetBulgeRadius(radius_factor,model);
    SetSMBHMass(4.2e+6*MWPOT_MSUN);
    SetSMBHRadius(0.5*MWPOT_PC);

    double q[] = {0.2*MWPOT_KPC,-0.15*MWPOT_KPC,0.1*MWPOT_KPC}, a[3], pot;
    double R = hypot(q[0],q[1]), z = q[2];
    GravitationalForcePotentialTotal(0.,q,a,&pot,model);
    double fR = ForceRTotal(R,z,model);
    CheckRelative("Bovy2015 potential after parameter changes",pot,PotentialTotal(R,z,model),1.e-14);
    CheckRelative("Bovy2015 x acceleration after parameter changes",a[0],fR*(q[0]/R),1.e-14);
    CheckRelative("Bovy2015 y acceleration after parameter changes",a[1],fR*(q[1]/R),1.e-14);
    CheckRelative("Bovy2015 z acceleration after parameter changes",a[2],ForceZTotal(R,z,model),1.e-14);

    // Removing the bulge isolates its contribution at the changed mass and scale.
    double r = sqrt(SQ(R)+SQ(z)), bulge_mass = GetBulgeMass(model);
    double density = DensityTotal(R,z,model), fZ = ForceZTotal(R,z,model);
    SetBulgeMass(0.,model);
    CheckRelative("Bovy2015 bulge potential",pot-PotentialTotal(R,z,model),
                  PotTruncatedPowerLaw(r,bulge_mass,bulge_scale,bulge_slope),1.e-12);
    CheckRelative("Bovy2015 bulge density",density-DensityTotal(R,z,model),
                  RhoTruncatedPowerLaw(r,bulge_mass,bulge_scale,bulge_slope),1.e-12);
    CheckRelative("Bovy2015 bulge radial force",fR-ForceRTotal(R,z,model),
                  ForceRTruncatedPowerLaw(R,z,bulge_mass,bulge_scale,bulge_slope),1.e-12);
    CheckRelative("Bovy2015 bulge vertical force",fZ-ForceZTotal(R,z,model),
                  ForceZTruncatedPowerLaw(R,z,bulge_mass,bulge_scale,bulge_slope),1.e-12);

    InitializeMilkyWayPotential(model);
    SetSMBHMass(smbh_mass);
    SetSMBHRadius(smbh_radius);
}

static void CheckGuidingRadius(void){
    const int model = MWModelBovy2015;
    InitializeMilkyWayPotential(model);
    const double radius = 8.*MWPOT_KPC;
    const double momentum = radius*CircularVelocity(radius,model);
    CheckRelative("guiding radius with central singularity",
                  GuidingRadiusFromLz(momentum,0.,30.*MWPOT_KPC,model),radius,1.e-6);
    CheckRelative("retrograde guiding radius in a narrow interval",
                  GuidingRadiusFromLz(-momentum,7.9*MWPOT_KPC,8.1*MWPOT_KPC,model),radius,1.e-6);

    const double near_lower = 6.01*MWPOT_KPC;
    const double near_momentum = near_lower*CircularVelocity(near_lower,model);
    CheckRelative("guiding radius near the lower bound",
                  GuidingRadiusFromLz(near_momentum,6.*MWPOT_KPC,20.*MWPOT_KPC,model),near_lower,1.e-6);
    CheckRelative("guiding radius at the upper bound",
                  GuidingRadiusFromLz(momentum,1.*MWPOT_KPC,5.*MWPOT_KPC,model),5.*MWPOT_KPC,1.e-12);
    CheckRelative("guiding radius at the lower bound",
                  GuidingRadiusFromLz(momentum,10.*MWPOT_KPC,20.*MWPOT_KPC,model),10.*MWPOT_KPC,1.e-12);
}

typedef double (*Integrator)(double,double,double *,double *,double *,double *,
                             void (*)(double,double *,double *,double *));

static void HarmonicForce(double t, double *q, double *a, double *pot){
    (void)t;
    *pot = 0.;
    for(int dim=0; dim<3; dim++){
        a[dim] = -q[dim];
        *pot += 0.5*SQ(q[dim]);
    }
}

static double HarmonicOrbitError(Integrator step, int n){
    double q[3] = {1.,-0.5,0.25}, p[3] = {0.,0.,0.}, a[3], pot;
    double t = 0., end = 2., dt = end/n;
    HarmonicForce(t,q,a,&pot);
    for(int i=0; i<n; i++)
        t = step(t,dt,q,p,a,&pot,HarmonicForce);
    CheckClose("integration final time",t,end,1.e-14);
    for(int dim=0; dim<3; dim++)
        CheckClose("force at final integrator position",a[dim],-q[dim],0.);
    CheckClose("potential at final integrator position",pot,0.5*(SQ(q[0])+SQ(q[1])+SQ(q[2])),0.);
    return hypot(q[0]-cos(end),p[0]+sin(end));
}

// Hermite with the jerk carried between steps
static double HarmonicOrbitErrorHermite(int n){
    double q[3] = {1.,-0.5,0.25}, p[3] = {0.,0.,0.}, a[3], jk[3], pot;
    double t = 0., end = 2., dt = end/n;
    HarmonicForce(t,q,a,&pot);
    MWPotHermite4thInitialJerk(t,dt,q,p,jk,HarmonicForce);
    for(int i=0; i<n; i++)
        t = MWPotIntegratorHermite4th(t,dt,q,p,a,jk,&pot,HarmonicForce);
    CheckClose("Hermite final time",t,end,1.e-14);
    return hypot(q[0]-cos(end),p[0]+sin(end));
}

// Bridge: the unit harmonic force split into an internal and an external part
static double bridge_internal;
static void BridgeInternal(double t, double *q, double *a){
    (void)t;
    for(int dim=0; dim<3; dim++) a[dim] = -bridge_internal*q[dim];
}
static void BridgeExternal(double t, double *q, double *a){
    (void)t;
    for(int dim=0; dim<3; dim++) a[dim] = -(1.-bridge_internal)*q[dim];
}
static double HarmonicOrbitErrorBridge(int n, double internal){
    bridge_internal = internal;
    double q[3] = {1.,-0.5,0.25}, p[3] = {0.,0.,0.}, a_ext[3];
    double t = 0., end = 2., dt = end/n;
    BridgeExternal(t,q,a_ext);
    for(int i=0; i<n; i++)
        t = MWPotIntegratorBridge(t,dt,q,p,a_ext,BridgeExternal,BridgeInternal);
    CheckClose("Bridge final time",t,end,1.e-14);
    return hypot(q[0]-cos(end),p[0]+sin(end));
}

static void CheckIntegrators(void){
    // the jerk is differentiated along the orbit, so the Hermite scheme keeps fourth order
    double h_coarse = HarmonicOrbitErrorHermite(20), h_fine = HarmonicOrbitErrorHermite(40);
    CheckClose("Hermite fourth-order convergence ratio",h_coarse/h_fine,16.,1.5);
    // all force internal: a 4th-order Hermite step; split force: second-order Bridge
    double b_coarse = HarmonicOrbitErrorBridge(20,1.), b_fine = HarmonicOrbitErrorBridge(40,1.);
    CheckClose("Bridge with internal force only, fourth order",b_coarse/b_fine,16.,1.5);
    b_coarse = HarmonicOrbitErrorBridge(20,0.6); b_fine = HarmonicOrbitErrorBridge(40,0.6);
    CheckClose("Bridge second-order convergence ratio",b_coarse/b_fine,4.,0.3);

    double coarse = HarmonicOrbitError(MWPotIntegratorSymplectic4th,10);
    double fine = HarmonicOrbitError(MWPotIntegratorSymplectic4th,20);
    CheckClose("fourth-order convergence ratio",coarse/fine,16.,1.);

    coarse = HarmonicOrbitError(MWPotIntegratorSymplectic6th,10);
    fine = HarmonicOrbitError(MWPotIntegratorSymplectic6th,20);
    CheckClose("sixth-order convergence ratio",coarse/fine,64.,2.);
}

/// Stackel fudge actions
static int action_model;
static void ActionModelForce(double t, double *q, double *a, double *pot){
    GravitationalForcePotentialTotal(t,q,a,pot,action_model);
}
// rms/mean of Jr and Jz sampled along an orbit
static void ActionSpreadAlongOrbit(int model, double q[3], double p[3], double spread[2]){
    action_model = model;
    double a[3], pot, t = 0., dt = 0.2*MWPOT_MYR;
    double sum[2] = {0.,0.}, sum2[2] = {0.,0.};
    int n = 0;
    ActionModelForce(t,q,a,&pot);
    for(int i=0; i<15000; i++){
        t = MWPotIntegratorSymplectic4th(t,dt,q,p,a,&pot,ActionModelForce);
        if(i%150!=0) continue;
        double J[3];
        CalcActionWithStackelFudge(q,p,&J[0],&J[1],&J[2],NULL);
        sum[0] += J[0]; sum2[0] += SQ(J[0]);
        sum[1] += J[2]; sum2[1] += SQ(J[2]);
        n++;
    }
    for(int k=0; k<2; k++){
        double mean = sum[k]/n;
        spread[k] = sqrt(fabs(sum2[k]/n-SQ(mean)))/fabs(mean);
    }
}

// (1/pi) int_{x0}^{x1} sqrt(max(0, p2(x))) dx with x = mid + half*sin(theta), midpoint rule in theta
static double ActionQuadrature(double (*p2)(double), double x0, double x1, int n){
    double sum = 0., mid = 0.5*(x0+x1), half = 0.5*(x1-x0);
    for(int i=0; i<n; i++){
        double th = -0.5*PI+(i+0.5)*PI/n;
        sum += sqrt(MAX(0.,p2(mid+half*sin(th))))*half*cos(th);
    }
    return sum/n;
}
static double radial_E, radial_Lz, axial_E;
static double RadialMomentum2(double R){        // planar orbit, R
    return 2.*(radial_E-PotentialTotal(R,0.,action_model))-SQ(radial_Lz/R);
}
static double AxialMomentum2(double z){         // orbit along the rotation axis, z
    return 2.*(axial_E-PotentialTotal(0.,z,action_model));
}
// root of p2 between a (p2 > 0) and b (p2 <= 0) by bisection
static double Bisect(double (*p2)(double), double a, double b){
    for(int i=0; i<200; i++){
        double m = 0.5*(a+b);
        if(p2(m)>0.) a = m; else b = m;
    }
    return 0.5*(a+b);
}

static void CheckStackelFudgeBoundaries(void){
    action_model = MWModelBatsleer1994;
    InitializeMilkyWayPotential(MWModelBatsleer1994);
    InitializeActionForStackelPotential(MWModelBatsleer1994);
    double Delta = sqrt(SQ(2.6)-SQ(0.052))*MWPOT_KPC;    // focal distance of the model
    double alpha = -SQ(MWPOT_KPC)-SQ(Delta);
    char label[256];

    // tiny vertical amplitude: the nu interval is ~1e-13 of Delta^2 wide
    double R = 8.*MWPOT_KPC, vz = 1.e-4*MWPOT_KMS, Jr, Jphi, Jz;
    double x[3] = {R,0.,0.}, v[3] = {0.,CircularVelocity(R,MWModelBatsleer1994),vz};
    for(int estimate=0; estimate<2; estimate++){
        CalcActionWithStackelFudge(x,v,&Jr,&Jphi,&Jz,estimate ? NULL : (void *)&alpha);
        snprintf(label,sizeof label,"Stackel fudge Jz for vz = 1e-4 km/s (%s Delta)",estimate ? "estimated" : "fixed");
        CheckRelative(label,Jz,0.5*SQ(vz)/VerticalFrequency(R,MWModelBatsleer1994),2.e-2);
        // below the resolution of double precision (Jz ~ 1e-15 kpc km/s) the interval has zero
        // width; the action is then 0, not NaN
        for(int k=6; k<=7; k++){
            double vt[3] = {0.,v[1],pow(10.,-k)*MWPOT_KMS};
            CalcActionWithStackelFudge(x,vt,&Jr,&Jphi,&Jz,estimate ? NULL : (void *)&alpha);
            snprintf(label,sizeof label,"Stackel fudge Jz for vz = 1e-%d km/s (%s Delta)",k,estimate ? "estimated" : "fixed");
            CheckClose(label,Jz,0.5*SQ(vt[2])/VerticalFrequency(R,MWModelBatsleer1994),1.e-12*MWPOT_KPC*MWPOT_KMS);
        }
    }

    // planar orbit close to the escape speed (apocentre ~1e6 kpc): adaptive quadrature
    {
        double xe[3] = {R,0.,0.}, ve[3] = {549.79274*MWPOT_KMS,35.*MWPOT_KMS,0.};
        radial_E  = 0.5*(SQ(ve[0])+SQ(ve[1]))+PotentialTotal(R,0.,MWModelBatsleer1994);
        radial_Lz = R*ve[1];
        double lo = R, hi = R;
        while(RadialMomentum2(lo)>0.) lo *= 0.5;
        while(RadialMomentum2(hi)>0.) hi *= 2.;
        double Rperi = Bisect(RadialMomentum2,R,lo), Rapo = Bisect(RadialMomentum2,R,hi);
        CalcActionWithStackelFudge(xe,ve,&Jr,&Jphi,&Jz,NULL);
        CheckRelative("Stackel fudge Jr near the escape speed",Jr,ActionQuadrature(RadialMomentum2,Rperi,Rapo,200000),1.e-5);
    }

    // orbit along the axis turning just beyond the focus (1e-3 Delta): Jr from the excursion
    // beyond the focus, (1/pi) int_Delta^zmax p_z dz, at every phase
    {
        double zmax = Delta*(1.+1.e-3);
        axial_E = PotentialTotal(0.,zmax,MWModelBatsleer1994);
        double Jr_axis = ActionQuadrature(AxialMomentum2,Delta,zmax,20000);
        double q[3] = {0.,0.,zmax}, p[3] = {0.,0.,0.}, a[3], pot, t = 0., dt = 0.01*MWPOT_MYR;
        ActionModelForce(t,q,a,&pot);
        double worst = 0.;
        for(int i=0; i<4000; i++){
            t = MWPotIntegratorSymplectic4th(t,dt,q,p,a,&pot,ActionModelForce);
            if(i%200) continue;
            CalcActionWithStackelFudge(q,p,&Jr,&Jphi,&Jz,&alpha);
            worst = MAX(worst,fabs(Jr/Jr_axis-1.));
        }
        CheckClose("Stackel fudge Jr along the axis, all phases",worst,0.,1.e-3);
    }
}

static void CheckStackelFudgeActions(void){
    char name[100], label[256];
    // epicycle limit: Jr = vR^2/(2 kappa), Jz = vz^2/(2 nu) at the guiding radius;
    // a circular orbit has Jr = Jz = 0
    const int models[] = {MWModelBovy2015, MWModelIrrgang2013ModelII, MWModelBatsleer1994};
    for(size_t k=0; k<sizeof models/sizeof models[0]; k++){
        int model = models[k];
        InitializeMilkyWayPotential(model);
        InitializeActionForStackelPotential(model);
        GetMilkyWayModelName(model,name);
        double R = 8.*MWPOT_KPC, vR = 2.*MWPOT_KMS, vz = 1.*MWPOT_KMS, Jr, Jphi, Jz;
        double x[3] = {R,0.,0.}, v[3] = {vR,CircularVelocity(R,model),vz};
        CalcActionWithStackelFudge(x,v,&Jr,&Jphi,&Jz,NULL);
        snprintf(label,sizeof label,"%s Stackel fudge Jr in the epicycle limit",name);
        CheckRelative(label,Jr,0.5*SQ(vR)/EpicyclicFrequency(R,model),2.e-3);
        snprintf(label,sizeof label,"%s Stackel fudge Jz in the epicycle limit",name);
        CheckRelative(label,Jz,0.5*SQ(vz)/VerticalFrequency(R,model),2.e-3);
        snprintf(label,sizeof label,"%s Stackel fudge Jphi",name);
        CheckRelative(label,Jphi,R*v[1],1.e-14);
        v[0] = v[2] = 0.;
        CalcActionWithStackelFudge(x,v,&Jr,&Jphi,&Jz,NULL);
        snprintf(label,sizeof label,"%s Stackel fudge circular orbit",name);
        CheckClose(label,fabs(Jr)+fabs(Jz),0.,1.e-8*Jphi);

        // at a turning point (v_R = 0, apocentre or pericentre; v_z = 0 above the plane)
        // the actions are those of the neighbouring phase-space point
        for(int side=0; side<2; side++){
            double xt[3] = {R,0.,0.5*MWPOT_KPC}, vt[3] = {0.,(side==0 ? 0.8 : 1.2)*CircularVelocity(R,model),0.};
            double Jr0, Jz0, Jr1, Jz1;
            CalcActionWithStackelFudge(xt,vt,&Jr0,&Jphi,&Jz0,NULL);
            vt[0] = vt[2] = 1.e-3*MWPOT_KMS;
            CalcActionWithStackelFudge(xt,vt,&Jr1,&Jphi,&Jz1,NULL);
            snprintf(label,sizeof label,"%s Stackel fudge Jr at the %s",name,side==0 ? "apocentre" : "pericentre");
            CheckRelative(label,Jr0,Jr1,1.e-6);
            snprintf(label,sizeof label,"%s Stackel fudge Jz at the turning point",name);
            CheckRelative(label,Jz0,Jz1,1.e-6);
        }
    }

    // on the rotation axis (Lz = 0): continuous in R near the plane, on the focal segment
    // (including Delta/sqrt(2) < |z| < Delta), at the focal point and outside the foci,
    // with a fixed focal distance (Delta = 2 kpc) and with the local estimate of Delta
    InitializeMilkyWayPotential(MWModelBatsleer1994);
    InitializeActionForStackelPotential(MWModelBatsleer1994);
    double alpha = -SQ(MWPOT_KPC)-4.*SQ(MWPOT_KPC);
    const double heights[] = {0.3,1.7,2.,-2.,5.};
    for(int estimate=0; estimate<2; estimate++){
        for(size_t i=0; i<sizeof heights/sizeof heights[0]; i++){
            double Jr0, Jz0, Jr1, Jz1, Jphi;
            double xa[3] = {0.,0.,heights[i]*MWPOT_KPC}, va[3] = {60.*MWPOT_KMS,0.,40.*MWPOT_KMS};
            void *par = estimate ? NULL : (void *)&alpha;
            CalcActionWithStackelFudge(xa,va,&Jr0,&Jphi,&Jz0,par);
            xa[0] = 1.e-3*MWPOT_PC;
            CalcActionWithStackelFudge(xa,va,&Jr1,&Jphi,&Jz1,par);
            if(estimate){
                // the local estimate of Delta must not lose precision just off the axis
                double Jr2, Jz2;
                xa[0] = 1.e-6*MWPOT_PC;
                CalcActionWithStackelFudge(xa,va,&Jr2,&Jphi,&Jz2,par);
                snprintf(label,sizeof label,"Stackel fudge Jr at R = 1e-6 pc, z = %g kpc (estimated Delta)",heights[i]);
                CheckRelative(label,Jr2,Jr0,1.e-5);
                snprintf(label,sizeof label,"Stackel fudge Jz at R = 1e-6 pc, z = %g kpc (estimated Delta)",heights[i]);
                CheckRelative(label,Jz2,Jz0,1.e-5);
            }
            const char *how = estimate ? "estimated" : "fixed";
            snprintf(label,sizeof label,"Stackel fudge Jr on the axis at z = %g kpc (%s Delta)",heights[i],how);
            CheckRelative(label,Jr0,Jr1,1.e-4);
            snprintf(label,sizeof label,"Stackel fudge Jz on the axis at z = %g kpc (%s Delta)",heights[i],how);
            CheckRelative(label,Jz0,Jz1,1.e-4);
        }
    }
    // at the focal point the result does not depend on the direction of the in-plane velocity
    // and Lz = 0 is kept exactly
    {
        double xf[3] = {0.,0.,2.*MWPOT_KPC}, vx[3] = {60.*MWPOT_KMS,0.,40.*MWPOT_KMS}, vy[3] = {0.,60.*MWPOT_KMS,40.*MWPOT_KMS};
        double Jr0, Jz0, Jp0, Jr1, Jz1, Jp1;
        CalcActionWithStackelFudge(xf,vx,&Jr0,&Jp0,&Jz0,&alpha);
        CalcActionWithStackelFudge(xf,vy,&Jr1,&Jp1,&Jz1,&alpha);
        CheckClose("Stackel fudge Jphi at the focal point",fabs(Jp0)+fabs(Jp1),0.,0.);
        CheckRelative("Stackel fudge Jr at the focal point, rotated velocity",Jr1,Jr0,1.e-8);
        CheckRelative("Stackel fudge Jz at the focal point, rotated velocity",Jz1,Jz0,1.e-8);
    }

    // conserved along an orbit: exactly (up to quadrature) in a Stackel potential,
    // to the accuracy of the fudge (< 1%) in a realistic one
    double spread[2];
    double q[3] = {8.*MWPOT_KPC,0.,0.3*MWPOT_KPC}, p[3] = {30.*MWPOT_KMS,200.*MWPOT_KMS,20.*MWPOT_KMS};
    InitializeMilkyWayPotential(MWModelBatsleer1994);
    InitializeActionForStackelPotential(MWModelBatsleer1994);
    ActionSpreadAlongOrbit(MWModelBatsleer1994,q,p,spread);
    CheckClose("Stackel potential: Jr conserved along the orbit",spread[0],0.,3.e-5);
    CheckClose("Stackel potential: Jz conserved along the orbit",spread[1],0.,3.e-5);

    double q2[3] = {8.*MWPOT_KPC,0.,0.3*MWPOT_KPC}, p2[3] = {30.*MWPOT_KMS,200.*MWPOT_KMS,20.*MWPOT_KMS};
    InitializeMilkyWayPotential(MWModelBovy2015);
    InitializeActionForStackelPotential(MWModelBovy2015);
    ActionSpreadAlongOrbit(MWModelBovy2015,q2,p2,spread);
    CheckClose("MWPotential2014: Jr nearly conserved along the orbit",spread[0],0.,1.e-2);
    CheckClose("MWPotential2014: Jz nearly conserved along the orbit",spread[1],0.,1.e-2);
}

static void UnitTestForce(double t, double *position, double *acceleration, double *potential){
    GravitationalForcePotentialTotal(t,position,acceleration,potential,MWModelBovy2015);
}

static void CheckUnitAPI(void){
    const int model = MWModelBovy2015;
    const double t = 300.*MWPOT_MYR, dt = 0.02*MWPOT_MYR;
    double position[] = {8.*MWPOT_KPC,0.,0.3*MWPOT_KPC}, velocity[] = {30.*MWPOT_KMS,220.*MWPOT_KMS,20.*MWPOT_KMS};
    const double focus = 2.3*MWPOT_KPC;
    double alpha = -SQ(MWPOT_KPC)-SQ(focus);
    const MWPotUnits systems[] = {
        MWPotUnitsGalactic(), MWPotUnitsNative(),
        {.length_kpc=2., .velocity_kms=4., .time_myr=8., .mass_msun=16.}
    };
    InitializeMilkyWayPotential(model);
    InitializeActionForStackelPotential(model);

    double acceleration[3], potential, actions[2][3];
    UnitTestForce(t,position,acceleration,&potential);
    CalcActionWithStackelFudge(position,velocity,&actions[0][0],&actions[0][1],&actions[0][2],NULL);
    CalcActionWithStackelFudge(position,velocity,&actions[1][0],&actions[1][1],&actions[1][2],&alpha);

    double orbit_position[3], orbit_velocity[3], orbit_acceleration[3], orbit_potential;
    memcpy(orbit_position,position,sizeof position);
    memcpy(orbit_velocity,velocity,sizeof velocity);
    double orbit_time = t;
    enum { STEPS = 64 };
    for(int step=0; step<STEPS; step++)
        orbit_time = MWPotIntegratorSymplectic4th(orbit_time,dt,orbit_position,orbit_velocity,
                                                  orbit_acceleration,&orbit_potential,UnitTestForce);

    for(size_t i=0; i<sizeof systems/sizeof systems[0]; i++){
        const MWPotUnits *units = &systems[i];
        double length_unit = units->length_kpc;
        double velocity_unit = units->velocity_kms;
        double time_unit = units->time_myr/MWPOT_TIME_UNIT_MYR;
        double acceleration_unit = velocity_unit/time_unit, potential_unit = SQ(velocity_unit);
        double density_unit = units->mass_msun/CUBE(length_unit);
        double action_unit = length_unit*velocity_unit;
        MWPotOrbitState state = {.t = t/time_unit};
        for(int dim=0; dim<3; dim++){
            state.position[dim] = position[dim]/length_unit;
            state.velocity[dim] = velocity[dim]/velocity_unit;
        }

        CheckClose("unit-aware field status",MWPotEvaluateCartesianInUnits(units,model,NULL,NULL,state.t,state.position,
                                                                            state.acceleration,&state.potential),0.,0.);
        CheckRelative("unit-aware field potential",state.potential*potential_unit,potential,1.e-12);
        for(int dim=0; dim<3; dim++)
            CheckRelative("unit-aware field acceleration",state.acceleration[dim]*acceleration_unit,acceleration[dim],1.e-12);
        CheckRelative("unit-aware density",MWPotDensityCartesianInUnits(units,model,NULL,NULL,state.t,state.position)*density_unit,
                      DensityTotal(position[0],position[2],model),1.e-12);
        CheckRelative("unit-aware circular velocity",MWPotCircularVelocityInUnits(units,model,state.position[0])*velocity_unit,
                      CircularVelocity(position[0],model),1.e-12);

        double focus_in_units = focus/length_unit;
        for(int fixed=0; fixed<2; fixed++){
            double result[3] = {0.};
            CheckClose("unit-aware actions status",MWPotActionsInUnits(units,state.position,state.velocity,
                                                                       fixed ? &focus_in_units : NULL,result),0.,0.);
            for(int dim=0; dim<3; dim++)
                CheckRelative("unit-aware actions",result[dim]*action_unit,actions[fixed][dim],1.e-9);
        }

        CheckClose("unit-aware orbit status",MWPotIntegrateOrbitInUnits(units,model,NULL,NULL,dt/time_unit,STEPS,&state),0.,0.);
        CheckRelative("unit-aware orbit time",state.t*time_unit,orbit_time,1.e-12);
        CheckRelative("unit-aware orbit potential",state.potential*potential_unit,orbit_potential,1.e-12);
        for(int dim=0; dim<3; dim++){
            CheckRelative("unit-aware orbit position",state.position[dim]*length_unit,orbit_position[dim],1.e-12);
            CheckRelative("unit-aware orbit velocity",state.velocity[dim]*velocity_unit,orbit_velocity[dim],1.e-12);
            CheckRelative("unit-aware orbit acceleration",state.acceleration[dim]*acceleration_unit,orbit_acceleration[dim],1.e-12);
        }
    }

    double bad_potential = 1.;
    MWPotUnits invalid = MWPotUnitsGalactic();
    invalid.time_myr = 0.;
    CheckClose("invalid unit scale rejected",MWPotUnitsAreValid(&invalid),0.,0.);
    CheckClose("invalid unit evaluation preserves output",MWPotEvaluateCartesianInUnits(&invalid,model,NULL,NULL,t,position,
                                                                                        acceleration,&bad_potential)==0,0.,0.);
    CheckClose("potential after invalid unit evaluation",bad_potential,1.,0.);

    // Wang2012 has a built-in bar even when both additional perturbation lists are omitted.
    const MWPotUnits galactic = MWPotUnitsGalactic();
    const double wang_position[] = {2.,3.,0.2};
    InitializeMilkyWayPotential(MWModelWang2012);
    double wang_density = Density2DWang2012(t,hypot(2.,3.)*MWPOT_KPC,atan2(3.,2.),0.2*MWPOT_KPC);
    CheckRelative("unit-aware density of Wang2012 includes its rotating bar",
                  MWPotDensityCartesianInUnits(&galactic,MWModelWang2012,NULL,NULL,300.,wang_position),
                  wang_density,1.e-12);
}

static double HighOrderMultipoleDensity(double radius, double phi, double theta){
    (void)phi;
    return 1.e7*exp(-radius/MWPOT_KPC)*(1.+0.1*LegendreFunc(12,cos(theta)));
}

static void CheckHighOrderMultipole(void){
    double limits[] = {0.8*MWPOT_KPC,12.*MWPOT_KPC};
    double rho, pot, a_r, a_phi, a_theta;
    InitializeMultipoleExpansion(12,0,limits,0.04,PI/6.,0.02,HighOrderMultipoleDensity);
    PotAccMEComponent(12,0,4.*MWPOT_KPC,0.3,1.1,&rho,&pot,&a_r,&a_phi,&a_theta);
    // Reference values with radii in kpc and density scaled by 1e7 Msun/kpc^3.
    CheckRelative("high-order multipole density",rho,2509.84541647095,1.e-10);
    CheckRelative("high-order multipole potential",pot,-0.01501090572041956,1.e-10);
    CheckRelative("high-order multipole radial acceleration",a_r,-0.005930797641026738,1.e-10);
    CheckClose("high-order multipole azimuthal acceleration",a_phi,0.,0.);
    CheckRelative("high-order multipole polar acceleration",a_theta,-0.02042852479980852,1.e-10);
}

static void CheckMPIParameters(void){
    const int sizes[] = {0,1,2,3,4,6,8,12,16};
    const int powers[] = {0,0,1,0,2,0,3,0,4};
    for(size_t i=0; i<sizeof sizes/sizeof sizes[0]; i++){
        MPISetNumProcsPower(sizes[i]);
        CheckClose("MPI process-count power",MPIGetNumProcsPower(),powers[i],0.);
    }
}

int main(void){
    CheckMPIParameters();
    MPISetMyID(1);
    CheckSphericalPotentials();
    CheckThickExponentialDisk();
    CheckLegendreDerivative();
    CheckGalacticModels();
    CheckBovyParameterChanges();
    CheckGuidingRadius();
    CheckIntegrators();
    CheckStackelFudgeActions();
    CheckStackelFudgeBoundaries();
    CheckHernquistOstriker();
    CheckAokiIyeKuzmin();
    CheckSCFReinitialization();
    CheckUnitAPI();
    CheckHighOrderMultipole();

    if(failures!=0){
        fprintf(stderr,"%d regression check(s) failed\n",failures);
        return EXIT_FAILURE;
    }
    puts("All regression checks passed.");
    return EXIT_SUCCESS;
}
