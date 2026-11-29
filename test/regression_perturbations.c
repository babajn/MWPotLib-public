// Regression checks for the non-axisymmetric perturbations (bars and spiral arms).
#define _POSIX_C_SOURCE 200809L
#include <unistd.h>
#include "config.h"
#include "MilkyWayPotentialLibrary.h"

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

static void CheckTrue(const char *label, bool condition){
    if(!condition){
        fprintf(stderr,"%s: condition failed\n",label);
        failures++;
    }
}

/// Generic checks on a potential given in cylindrical coordinates.
typedef double (*CylPotential)(int index, double t, double R, double phi, double z);
typedef double (*CylDensity)(int index, double t, double R, double phi, double z);

static double PotCartesian(CylPotential pot, int index, double t, double x, double y, double z){
    return pot(index,t,hypot(x,y),atan2(y,x),z);
}

// Compare (a_R, a_phi, a_z) with central differences of the potential.
static void CheckCylForce(const char *name, CylPotential pot, int index, double t,
                          double R, double phi, double z,
                          double aR, double aA, double aZ, double tol){
    char label[256];
    double h = 1.e-5*MWPOT_KPC, hphi = 1.e-5;
    double dR = -(pot(index,t,R+h,phi,z)-pot(index,t,R-h,phi,z))/(2.*h);
    double dA = -(pot(index,t,R,phi+hphi,z)-pot(index,t,R,phi-hphi,z))/(2.*hphi*R);
    double dZ = -(pot(index,t,R,phi,z+h)-pot(index,t,R,phi,z-h))/(2.*h);
    double scale = fabs(dR)+fabs(dA)+fabs(dZ);
    snprintf(label,sizeof label,"%s a_R at (%g kpc, %g, %g kpc)",name,R/MWPOT_KPC,phi,z/MWPOT_KPC);
    CheckClose(label,aR,dR,tol*scale);
    snprintf(label,sizeof label,"%s a_phi at (%g kpc, %g, %g kpc)",name,R/MWPOT_KPC,phi,z/MWPOT_KPC);
    CheckClose(label,aA,dA,tol*scale);
    snprintf(label,sizeof label,"%s a_z at (%g kpc, %g, %g kpc)",name,R/MWPOT_KPC,phi,z/MWPOT_KPC);
    CheckClose(label,aZ,dZ,tol*scale);
}

// Compare the density with Laplacian(Phi)/(4 pi G).
static void CheckPoisson(const char *name, CylPotential pot, CylDensity rho, int index, double t,
                         double x, double y, double z, double tol){
    double h = 1.e-3*MWPOT_KPC;
    double p0 = PotCartesian(pot,index,t,x,y,z);
    double lap = (PotCartesian(pot,index,t,x+h,y,z)+PotCartesian(pot,index,t,x-h,y,z)
                 +PotCartesian(pot,index,t,x,y+h,z)+PotCartesian(pot,index,t,x,y-h,z)
                 +PotCartesian(pot,index,t,x,y,z+h)+PotCartesian(pot,index,t,x,y,z-h)-6.*p0)/SQ(h);
    char label[256];
    snprintf(label,sizeof label,"%s Poisson equation at (%g, %g, %g) kpc",
             name,x/MWPOT_KPC,y/MWPOT_KPC,z/MWPOT_KPC);
    CheckRelative(label,rho(index,t,hypot(x,y),atan2(y,x),z),lap/(4.*PI*MWPOT_G),tol);
}

static StructDehnen2000 BaseBar(int model){
    StructDehnen2000 bar;
    memset(&bar,0,sizeof bar);
    bar.BarModelID = model;
    bar.mode = ConstWb;
    bar.t0 = 0.;
    bar.t1 = -1.;                   // full amplitude at all times
    bar.te = 1.*MWPOT_GYR;
    bar.Wb = 40.*MWPOT_KMS/MWPOT_KPC;
    bar.phib = 25.*DegToRad;
    return bar;
}

/// Bars
static double PotBarMonari(int i, double t, double R, double phi, double z){ return PotBar(i,t,R,phi,z,MonariBarModel); }
static double PotBarFerrers(int i, double t, double R, double phi, double z){ return PotBar(i,t,R,phi,z,FerrersBarModel); }
static double RhoBarFerrers(int i, double t, double R, double phi, double z){ return DensityBar(i,t,R,phi,z,FerrersBarModel); }
static double PotBarWilliams(int i, double t, double R, double phi, double z){ return PotBar(i,t,R,phi,z,WilliamsBarModel); }
static double RhoBarWilliams(int i, double t, double R, double phi, double z){ return DensityBar(i,t,R,phi,z,WilliamsBarModel); }
static double PotBarLongMurali(int i, double t, double R, double phi, double z){ return PotBar(i,t,R,phi,z,LongMuraliBarModel); }
static double PotBarWeggGerhard(int i, double t, double R, double phi, double z){ return PotBar(i,t,R,phi,z,WeggGerhardBarModel); }

static void CheckBarForces(const char *name, CylPotential pot, int index, int model, double t,
                           double R, double phi, double z, double tol){
    CheckCylForce(name,pot,index,t,R,phi,z,
                  ForceBarR(index,t,R,phi,z,model),ForceBarA(index,t,R,phi,z,model),
                  ForceBarZ(index,t,R,phi,z,model),tol);
}

static void CheckMonariBar(void){
    StructDehnen2000 bar = BaseBar(MonariBarModel);
    bar.Rb = 3.5*MWPOT_KPC;
    bar.Ab = 0.01*SQ(220.*MWPOT_KMS);
    InitializeBarPotentialMonari2016(0,bar);
    double t = 0.3*MWPOT_GYR;
    CheckBarForces("Monari bar",PotBarMonari,0,MonariBarModel,t,5.5*MWPOT_KPC,0.4,0.3*MWPOT_KPC,1.e-6);
    CheckClose("Monari bar potential at the centre",PotBarMonari(0,t,0.,0.,0.),0.,0.);
    {
        int spirals[GetNumberOfSpirals()], bars[GetNumberOfBars()];
        for(int i=0; i<GetNumberOfSpirals(); i++) spirals[i] = NoSpiralModel;
        for(int i=0; i<GetNumberOfBars(); i++)    bars[i] = NoBarModel;
        bars[0] = MonariBarModel;
        int model = MWModelIrrgang2013ModelIII;
        InitializeMilkyWayPotential(model);
        double pos[3] = {0.,0.,0.}, acc[3], pot;
        GravitationalForcePotentialTotalBarSpiral(t,pos,acc,&pot,model,spirals,bars);
        CheckTrue("Cartesian potential at the centre with a Monari bar",
                  isfinite(pot)&&isfinite(acc[0])&&isfinite(acc[1])&&isfinite(acc[2]));
    }
    CheckBarForces("Monari bar",PotBarMonari,0,MonariBarModel,t,2.0*MWPOT_KPC,-1.1,-0.5*MWPOT_KPC,1.e-6);
}

static void CheckFerrersBar(void){
    StructDehnen2000 bar = BaseBar(FerrersBarModel);
    bar.ab = 3.5*MWPOT_KPC;
    bar.bb = 1.4*MWPOT_KPC;
    bar.cb = 1.0*MWPOT_KPC;
    bar.Mbar = 1.e10*MWPOT_MSUN;
    InitializeBarPotentialFerrers(0,bar);
    double t = 0.3*MWPOT_GYR;
    // outside and inside the bar
    CheckBarForces("Ferrers bar",PotBarFerrers,0,FerrersBarModel,t,5.5*MWPOT_KPC,0.4,0.3*MWPOT_KPC,1.e-6);
    CheckBarForces("Ferrers bar",PotBarFerrers,0,FerrersBarModel,t,1.2*MWPOT_KPC,-0.7,0.2*MWPOT_KPC,1.e-6);
    double phib = BarPositionAngle(0,t,0.);
    double xb = 1.0*MWPOT_KPC, yb = 0.4*MWPOT_KPC;
    CheckPoisson("Ferrers bar",PotBarFerrers,RhoBarFerrers,0,t,
                 xb*cos(phib)-yb*sin(phib),xb*sin(phib)+yb*cos(phib),0.3*MWPOT_KPC,1.e-4);

    // Cartesian API on the rotation axis keeps the vertical bar force
    int spirals[GetNumberOfSpirals()], bars[GetNumberOfBars()];
    for(int i=0; i<GetNumberOfSpirals(); i++) spirals[i] = NoSpiralModel;
    for(int i=0; i<GetNumberOfBars(); i++)    bars[i] = NoBarModel;
    bars[0] = FerrersBarModel;
    int model = MWModelIrrgang2013ModelII;
    InitializeMilkyWayPotential(model);
    double h = 1.e-5*MWPOT_KPC, z = 0.5*MWPOT_KPC, acc[3], scratch[3], pot, plus, minus;
    double pos[3] = {0.,0.,z}, pos_p[3] = {0.,0.,z+h}, pos_m[3] = {0.,0.,z-h};
    GravitationalForcePotentialTotalBarSpiral(t,pos,acc,&pot,model,spirals,bars);
    GravitationalForcePotentialTotalBarSpiral(t,pos_p,scratch,&plus,model,spirals,bars);
    GravitationalForcePotentialTotalBarSpiral(t,pos_m,scratch,&minus,model,spirals,bars);
    CheckTrue("Ferrers bar contributes on the axis",pot!=PotentialTotal(0.,z,model));
    CheckRelative("Cartesian vertical force on the axis with a Ferrers bar",acc[2],-(plus-minus)/(2.*h),1.e-6);
    CheckClose("Cartesian in-plane force on the axis",hypot(acc[0],acc[1]),0.,0.);

    // the other bar slots are not initialised: the total must skip them
    double p_tot, aR_tot, aA_tot, aZ_tot;
    PotAccFerrersBarTotal(t,2.*MWPOT_KPC,0.3,0.1*MWPOT_KPC,&p_tot,&aR_tot,&aA_tot,&aZ_tot);
    CheckRelative("Ferrers total with a single bar",p_tot,PotBarFerrers(0,t,2.*MWPOT_KPC,0.3,0.1*MWPOT_KPC),1.e-12);

    // far field -G Mbar / r, also after SetBarLength() doubles the long axis
    double rfar = 100.*MWPOT_KPC, kepler = -MWPOT_G*bar.Mbar/rfar;
    CheckRelative("Ferrers far-field mass",PotBarFerrers(0,t,rfar,0.3,0.),kepler,2.e-3);
    CheckClose("Ferrers lambda at the short-axis surface",CalcCoefficientsForFerrersBar(0,t,0.,0.,bar.cb),0.,0.);
    SetBarLength(0,2.*bar.ab);
    CheckRelative("Ferrers far-field mass after SetBarLength",PotBarFerrers(0,t,rfar,0.3,0.),kepler,2.e-3);
    CheckPoisson("Ferrers interior after SetBarLength",PotBarFerrers,RhoBarFerrers,0,t,
                 xb*cos(phib)-yb*sin(phib),xb*sin(phib)+yb*cos(phib),0.3*MWPOT_KPC,1.e-4);
    double R = 1.2*MWPOT_KPC, phi = 0.4;
    double p0 = PotBarFerrers(0,t,R,phi,z);
    SetMtotFerrersBar(0,2.*Rho0FerrersBar(0,bar.Mbar,t),t);
    CheckRelative("Ferrers interior potential after changing mass",PotBarFerrers(0,t,R,phi,z),2.*p0,1.e-14);

    StructDehnen2000 thin = bar;
    thin.cb = 1.e-8*MWPOT_KPC;
    InitializeBarPotentialFerrers(0,thin);
    // Just outside a very thin bar, the elliptic amplitude can round to pi/2.
    double aR, aA, aZ;
    PotAccFerrersBar(0,t,0.,0.,2.*thin.cb,&pot,&aR,&aA,&aZ);
    CheckTrue("Ferrers thin bar near the complete elliptic limit",isfinite(pot)&&isfinite(aZ));
    CheckClose("Ferrers thin bar in-plane acceleration on the axis",hypot(aR,aA),0.,0.);
    InitializeBarPotentialFerrers(0,bar);
}

static void CheckWilliamsEvansBar(void){
    StructDehnen2000 bar = BaseBar(WilliamsBarModel);
    bar.Rb = 0.5*MWPOT_KPC;
    bar.ab = 3.0*MWPOT_KPC;
    bar.qb = 0.7;
    bar.V0 = 150.*MWPOT_KMS;
    InitializeBarPotentialWilliamsEvans(0,bar);
    double t = 0.3*MWPOT_GYR;
    const double reference_offset = 49.48105908835634;
    double central_potential = SQ(bar.V0)*(log(hypot(bar.ab,bar.Rb))+reference_offset
                                            + bar.Rb/bar.ab*atan(bar.ab/bar.Rb));
    CheckRelative("Williams-Evans bar potential at the centre",PotBarWilliams(0,t,0.,0.,0.),central_potential,1.e-14);
    CheckBarForces("Williams-Evans bar",PotBarWilliams,0,WilliamsBarModel,t,2.5*MWPOT_KPC,0.4,0.3*MWPOT_KPC,1.e-6);
    CheckPoisson("Williams-Evans bar",PotBarWilliams,RhoBarWilliams,0,t,0.,0.,0.,1.e-4);
    CheckPoisson("Williams-Evans bar",PotBarWilliams,RhoBarWilliams,0,t,1.3*MWPOT_KPC,-0.6*MWPOT_KPC,0.4*MWPOT_KPC,1.e-4);
}

static void CheckSormaniBarDensity(void){
    StructDehnen2000 bar = BaseBar(SormaniBarModel);
    bar.Rb = 2.09*MWPOT_KPC;
    bar.R0 = 8.*MWPOT_KPC;
    bar.V0 = 239.*MWPOT_KMS;
    bar.qb = 0.7;
    bar.Ab = 0.02;
    InitializeBarPotentialSormani2015(0,bar);

    const double t = 0.3*MWPOT_GYR, phi = BarPositionAngle(0,t,0.)+0.31;
    const double heights[] = {-0.8*MWPOT_KPC, 0., 0.8*MWPOT_KPC};
    const double radius = 1.e-6*MWPOT_KPC;
    for(size_t i=0; i<sizeof heights/sizeof heights[0]; i++){
        double z = heights[i];
        CheckClose("Sormani bar density on the axis",DensityBar(0,t,0.,phi,z,SormaniBarModel),0.,0.);
        CheckClose("Sormani bar density on the axis at a different azimuth",RhoSormaniBar(0,t,0.,phi+0.8,z),0.,0.);
        double rho = RhoSormaniBar(0,t,radius,phi,z);
        CheckTrue("Sormani bar has nonzero density just off the axis",isfinite(rho) && rho!=0.);
        CheckRelative("Sormani bar density scales as R squared near the axis",
                      RhoSormaniBar(0,t,0.1*radius,phi,z),0.01*rho,1.e-10);
    }
    CheckPoisson("Sormani bar",PotSormaniBar,RhoSormaniBar,0,t,
                 1.3*MWPOT_KPC*cos(phi),1.3*MWPOT_KPC*sin(phi),0.4*MWPOT_KPC,1.e-4);

    int bars[GetNumberOfBars()];
    for(int i=0; i<GetNumberOfBars(); i++) bars[i] = NoBarModel;
    bars[0] = SormaniBarModel;
    const int model = MWModelBovy2015;
    InitializeMilkyWayPotential(model);
    const MWPotUnits units = MWPotUnitsNative();
    const double pos[] = {0.,0.,0.8*MWPOT_KPC};
    CheckClose("Total density on the axis with a Sormani bar",
               MWPotDensityCartesianInUnits(&units,model,NULL,bars,t,pos),DensityTotal(0.,pos[2],model),0.);
}

static void CheckHuntBovyBar(void){
    StructDehnen2000 bar = BaseBar(HuntBovyBarModel);
    bar.Rb = 3.5*MWPOT_KPC;
    bar.R0 = 8.*MWPOT_KPC;
    bar.Ab = 0.;
    bar.A4 = 0.005*SQ(220.*MWPOT_KMS);
    InitializeBarPotentialHuntBovy2018(0,bar);
    double t = 0.3*MWPOT_GYR, R = 5.*MWPOT_KPC, phi = 0.3;
    CheckTrue("Hunt-Bovy m=4 potential survives A2 = 0",PotBar(0,t,R,phi,0.,HuntBovyBarModel)!=0.);
    CheckTrue("Hunt-Bovy m=4 radial force survives A2 = 0",ForceBarR(0,t,R,phi,0.,HuntBovyBarModel)!=0.);
    CheckTrue("Hunt-Bovy m=4 azimuthal force survives A2 = 0",ForceBarA(0,t,R,phi,0.,HuntBovyBarModel)!=0.);
}

static void CheckLongMuraliBar(void){
    StructDehnen2000 bar = BaseBar(LongMuraliBarModel);
    bar.t1 = 1.*MWPOT_GYR;
    bar.te = 5.*MWPOT_GYR;
    bar.Wb = 52.2*MWPOT_KMS/MWPOT_KPC;
    bar.ab = 3.5*MWPOT_KPC;
    bar.bb = 0.5*bar.ab;
    bar.cb = 0.1*bar.bb;
    bar.Mbar = 1.e10*MWPOT_MSUN;
    InitializeBarPotentialLongMurali(0,bar);
    // far from the bar the potential tends to -G Mbar / r; the softening b + sqrt(z^2+c^2)
    // makes the leading correction ~ b/r, so go far out
    double rfar = 1.e4*MWPOT_KPC, tfull = 2.*MWPOT_GYR;
    for(int i=0;i<3;i++){
        double th = 0.4+0.9*i, ph = 0.7*i;
        CheckRelative("Long-Murali far-field mass",
                      PotBarLongMurali(0,tfull,rfar*sin(th),ph,rfar*cos(th)),
                      -MWPOT_G*bar.Mbar/rfar,1.e-3);
    }
    // after the growth phase (t1 = 1 Gyr) so that only the rotation changes
    double t = 1.5*MWPOT_GYR, dt = 0.05*MWPOT_GYR, R = 4.*MWPOT_KPC, phi = 0.3, z = 0.2*MWPOT_KPC;
    double dphi = BarPositionAngle(0,t+dt,0.)-BarPositionAngle(0,t,0.);
    // the potential co-rotates with the bar
    CheckRelative("Long-Murali bar co-rotates",PotBarLongMurali(0,t+dt,R,phi+dphi,z),
                  PotBarLongMurali(0,t,R,phi,z),1.e-12);
    CheckTrue("Long-Murali bar is not axisymmetric",
              fabs(PotBarLongMurali(0,t,R,phi,z)-PotBarLongMurali(0,t,R,phi+0.5*PI,z))
              >1.e-3*fabs(PotBarLongMurali(0,t,R,phi,z)));
    CheckBarForces("Long-Murali bar",PotBarLongMurali,0,LongMuraliBarModel,t,R,phi,z,1.e-6);

    int spirals[GetNumberOfSpirals()], bars[GetNumberOfBars()];
    for(int i=0; i<GetNumberOfSpirals(); i++) spirals[i] = NoSpiralModel;
    for(int i=0; i<GetNumberOfBars(); i++)    bars[i] = NoBarModel;
    bars[0] = LongMuraliBarModel;
    double pot, aR, aA, aZ;
    ForcesTotalSpiralBar(t,R,phi,z,spirals,bars,&pot,&aR,&aA,&aZ);
    CheckRelative("Long-Murali combined potential",pot,PotBarLongMurali(0,t,R,phi,z),1.e-14);
    CheckCylForce("Long-Murali combined",PotBarLongMurali,0,t,R,phi,z,aR,aA,aZ,1.e-6);
}

static void CheckWeggGerhardBar(void){
    StructDehnen2000 bar = BaseBar(WeggGerhardBarModel);
    bar.ab = 0.7*MWPOT_KPC;
    bar.qb = 0.5;
    bar.rho0 = 1.*MWPOT_MSUN/CUBE(MWPOT_PC);
    InitializeBarPotentialWeggGerhard(0,bar);   // AddressSanitizer checks the multipole tables
    double t = 0.3*MWPOT_GYR, R = 1.5*MWPOT_KPC, z = 0.2*MWPOT_KPC, delta = 0.35;
    double phib = BarPositionAngle(0,t,0.);
    double rho, pot_p, pot_m, aR, aA, aZ;
    RhoPotAccWeggGerhardBar(0,t,R,phib+delta,z,&rho,&pot_p,&aR,&aA,&aZ);
    RhoPotAccWeggGerhardBar(0,t,R,phib-delta,z,&rho,&pot_m,&aR,&aA,&aZ);
    // the density is symmetric about the bar major axis, so is the potential
    CheckRelative("Wegg-Gerhard potential symmetric about the bar axis",pot_p,pot_m,1.e-6);

    // centre and outside the tabulated range (1 pc - 20 kpc)
    double pot0, pot1;
    RhoPotAccWeggGerhardBar(0,t,0.,0.,0.,&rho,&pot0,&aR,&aA,&aZ);
    CheckTrue("Wegg-Gerhard finite at the centre",isfinite(pot0)&&isfinite(aR)&&isfinite(aA)&&isfinite(aZ));
    RhoPotAccWeggGerhardBar(0,t,0.5*MWPOT_PC,0.3,0.,&rho,&pot1,&aR,&aA,&aZ);
    CheckRelative("Wegg-Gerhard potential continuous at the centre",pot1,pot0,1.e-4);
    RhoPotAccWeggGerhardBar(0,t,0.,0.,0.5*MWPOT_KPC,&rho,&pot1,&aR,&aA,&aZ);
    CheckTrue("Wegg-Gerhard finite on the axis",isfinite(pot1)&&isfinite(aR)&&isfinite(aA)&&isfinite(aZ));
    CheckBarForces("Wegg-Gerhard bar",PotBarWeggGerhard,0,WeggGerhardBarModel,t,25.*MWPOT_KPC,0.4,3.*MWPOT_KPC,1.e-6);
    // inside the tables the forces and the potential come from the same splines
    CheckBarForces("Wegg-Gerhard bar",PotBarWeggGerhard,0,WeggGerhardBarModel,t,0.8*MWPOT_KPC,0.4,0.2*MWPOT_KPC,3.e-3);
    CheckBarForces("Wegg-Gerhard bar",PotBarWeggGerhard,0,WeggGerhardBarModel,t,3.*MWPOT_KPC,1.1,0.5*MWPOT_KPC,3.e-3);
    // total mass of rho0 exp(-a/ab), a^2 = x^2 + (y^2+z^2)/q^2
    double Mtot = 8.*PI*SQ(bar.qb)*CUBE(bar.ab)*bar.rho0, rfar = 100.*MWPOT_KPC;
    CheckRelative("Wegg-Gerhard far-field mass",PotBarWeggGerhard(0,t,rfar,0.3,0.),
                  -MWPOT_G*Mtot/rfar,5.e-3);
}

static void CheckVariableBars(void){
    StructDehnen2000 bar = BaseBar(MonariBarModel);
    bar.Rb = 3.5*MWPOT_KPC;
    bar.Ab = 0.01*SQ(220.*MWPOT_KMS);
    bar.mode = LinearDownWb;
    bar.dWb = 0.3;
    bar.te = 0.2*MWPOT_GYR;
    InitializeBarPotentialMonari2016(0,bar);
    double t = 0.1*MWPOT_GYR;
    double pa0 = BarPositionAngle(0,t,0.);
    CheckClose("variable bar angle at te",BarPositionAngle(0,bar.te,0.),bar.phib,1.e-5);

    StructDehnen2000 second = bar;
    second.Wb = 70.*MWPOT_KMS/MWPOT_KPC;
    second.phib = -40.*DegToRad;
    second.te = 0.5*MWPOT_GYR;      // longer than the first table
    InitializeBarPotentialMonari2016(1,second);
    CheckClose("first variable bar unaffected by the second",BarPositionAngle(0,t,0.),pa0,0.);
    double pa1 = BarPositionAngle(1,0.45*MWPOT_GYR,0.);
    CheckTrue("second variable bar has its own table",isfinite(pa1));
    CheckRelative("second variable bar final angle",BarPositionAngle(1,second.te,0.),second.phib,1.e-3);
    remove("VariableBar00.dat");
    remove("VariableBar01.dat");
}

static void CheckDwekWangBar(void){
    InitializeMilkyWayPotential(MWModelWang2012);
    StructWang2012 p;
    memset(&p,0,sizeof p);
    p.Mb = 2.e10*MWPOT_MSUN;
    p.rs = 1.0*MWPOT_KPC;
    p.x0 = 1.49*MWPOT_KPC;
    p.y0 = 0.58*MWPOT_KPC;
    p.z0 = 0.40*MWPOT_KPC;
    p.q2 = SQ(0.6);
    p.Wb = -60.0*MWPOT_KMS/MWPOT_KPC;
    p.phib = -20.*DegToRad;
    p.te = 3.*MWPOT_GYR;
    double t = 1.*MWPOT_GYR, R = 2.*MWPOT_KPC, phi = 0.4, z = 0.1*MWPOT_KPC;
    InitializeBarPotentialDwekWang(p);
    double pot1 = PotDwekWangBar(t,R,phi,z), rho1 = RhoDwekWangBar(t,R,phi,z);
    p.Mb *= 2.;
    InitializeBarPotentialDwekWang(p);
    CheckRelative("Dwek-Wang potential follows a re-initialised mass",PotDwekWangBar(t,R,phi,z),2.*pot1,1.e-12);
    CheckRelative("Dwek-Wang density follows a re-initialised mass",RhoDwekWangBar(t,R,phi,z),2.*rho1,1.e-12);
    p.Mb *= 0.5;
    InitializeBarPotentialDwekWang(p);
    double pa_const = BarPositionAngle(0,t,0.);   // the Dwek-Wang bar uses slot 0
    p.mode = LinearDownWb;
    p.dWb = 0.;
    InitializeBarPotentialDwekWang(p);
    CheckClose("Dwek-Wang LinearDownWb with dWb = 0 matches ConstWb",BarPositionAngle(0,t,0.),pa_const,1.e-4);
    p.mode = ConstWb;
    InitializeBarPotentialDwekWang(p);
    remove("VariableBar00.dat");
}

/// Spiral arms
static double PotSpiralCG(int i, double t, double R, double phi, double z){ return PotSpiral(i,t,R,phi,z,GetSpiralModelID(i)); }

static StructCoxGomes2002 BaseSpiral(int model, int mode){
    StructCoxGomes2002 sp;
    memset(&sp,0,sizeof sp);
    sp.SpiralModelID = model;
    sp.mode = mode;
    sp.MWModelID = MWModelIrrgang2013ModelII;
    sp.m = 2;
    sp.p = 12.*DegToRad;
    sp.pi = 15.*DegToRad;          // differs from p so that mixing them up is detected
    sp.Ws = 20.*MWPOT_KMS/MWPOT_KPC;
    sp.Rs = 7.*MWPOT_KPC;
    sp.R0 = 8.*MWPOT_KPC;
    sp.phi0 = 0.3;
    sp.hs = 0.3*MWPOT_KPC;
    sp.rho0 = 0.03*MWPOT_MSUN/CUBE(MWPOT_PC);
    sp.t0 = 0.;
    sp.t1 = 0.2*MWPOT_GYR;
    sp.te = 1.*MWPOT_GYR;
    sp.tpeak = 0.4*MWPOT_GYR;
    sp.t_lf = 0.1*MWPOT_GYR;
    return sp;
}

static StructJunqueira2013 BaseJunqueiraSpiral(void){
    StructJunqueira2013 sp = {
        .m = 2, .p = 14.*DegToRad, .Ws = -23.*MWPOT_KMS/MWPOT_KPC,
        .Rs = 2.5*MWPOT_KPC, .R0 = 7.5*MWPOT_KPC, .phi0 = 0.3,
        .sigma = 4.7*MWPOT_KPC, .zeta0 = 600.*SQ(MWPOT_KMS)/MWPOT_KPC,
        .t1 = -1., .te = 1.*MWPOT_GYR,
    };
    return sp;
}

static void CheckJunqueiraSpiral(void){
    ResetSpiralModel();
    const int index = 1;
    StructJunqueira2013 sp = BaseJunqueiraSpiral();
    InitializeSpiralPotentialJunqueira2013(index,sp);
    CheckTrue("Junqueira spiral registers its model and pattern mode",
              GetSpiralModelID(index)==JunqueiraSpiral && GetSpiralWsModelID(index)==RigidSpiral);

    double t = 0.7*MWPOT_GYR, R = 6.7*MWPOT_KPC, phi = 0.85, z = 0.29*MWPOT_KPC;
    double arm = sp.phi0+sp.Ws*(t-sp.te)+log(R/sp.R0)/tan(sp.p);
    double phase = sp.m*(phi-arm);
    double crest = -sp.zeta0*R*exp(-R/sp.Rs);
    double expected = crest*exp(-SQ(R/sp.sigma)*(1.-cos(phase))-fabs(sp.m*z/(R*tan(sp.p))));
    double pot, aR, aA, aZ;
    PotAccJunqueiraSpiral(index,t,R,phi,z,&pot,&aR,&aA,&aZ);
    CheckRelative("Junqueira potential follows equation (6)",pot,expected,1.e-12);
    CheckRelative("Junqueira potential dispatch",PotSpiral(index,t,R,phi,z,JunqueiraSpiral),expected,1.e-12);
    CheckRelative("Junqueira crest follows its reference phase",PotJunqueiraSpiral(index,t,R,arm,0.),crest,1.e-12);
    CheckRelative("Junqueira amplitude dispatch",PotSpiralAmplitude(index,t,R,JunqueiraSpiral),crest,1.e-12);
    CheckRelative("Junqueira radial force dispatch",ForceSpiralR(index,t,R,phi,z,JunqueiraSpiral),aR,1.e-12);
    CheckRelative("Junqueira azimuthal force dispatch",ForceSpiralA(index,t,R,phi,z,JunqueiraSpiral),aA,1.e-12);
    CheckRelative("Junqueira vertical force dispatch",ForceSpiralZ(index,t,R,phi,z,JunqueiraSpiral),aZ,1.e-12);
    CheckRelative("Junqueira density dispatch",DensitySpiral(index,t,R,phi,z,JunqueiraSpiral),
                  RhoJunqueiraSpiral(index,t,R,phi,z),1.e-12);
    CheckCylForce("Junqueira spiral",PotJunqueiraSpiral,index,t,R,phi,z,aR,aA,aZ,1.e-6);
    CheckPoisson("Junqueira spiral",PotJunqueiraSpiral,RhoJunqueiraSpiral,index,t,R*cos(phi),R*sin(phi),z,1.e-4);
    double between_arms = arm+PI/(2.*sp.m);
    CheckPoisson("Junqueira spiral off the arm",PotJunqueiraSpiral,RhoJunqueiraSpiral,index,t,
                 R*cos(between_arms),R*sin(between_arms),z,1.e-4);

    CheckRelative("Junqueira spiral repeats with the arm separation",
                  PotJunqueiraSpiral(index,t,R,phi+2.*PI/sp.m,z),pot,1.e-12);
    double dt = 0.1*MWPOT_GYR;
    CheckRelative("Junqueira spiral corotates with the specified pattern speed",
                  PotJunqueiraSpiral(index,t+dt,R,phi+sp.Ws*dt,z),pot,1.e-12);
    CheckRelative("Junqueira vertical force is odd in z",ForceSpiralZ(index,t,R,phi,-z,JunqueiraSpiral),-aZ,1.e-12);
    CheckClose("Junqueira midplane vertical force",ForceSpiralZ(index,t,R,phi,0.,JunqueiraSpiral),0.,0.);
    double h = 1.e-6*MWPOT_KPC;
    double jump = ForceSpiralZ(index,t,R,phi,-h,JunqueiraSpiral)-ForceSpiralZ(index,t,R,phi,h,JunqueiraSpiral);
    CheckRelative("Junqueira surface density from the vertical-force jump",
                  SurfaceDensityJunqueiraSpiral(index,t,R,phi),jump/(4.*PI*MWPOT_G),2.e-6);
    PotAccJunqueiraSpiral(index,t,0.,phi,0.,&pot,&aR,&aA,&aZ);
    CheckClose("Junqueira potential on the axis",pot,0.,0.);
    CheckClose("Junqueira acceleration on the axis",fabs(aR)+fabs(aA)+fabs(aZ),0.,0.);

    sp.t0 = 0.4*MWPOT_GYR;
    sp.t1 = 1.*MWPOT_GYR;
    InitializeSpiralPotentialJunqueira2013(index,sp);
    CheckClose("Junqueira potential before growth",PotJunqueiraSpiral(index,sp.t0,R,phi,z),0.,0.);
    CheckRelative("Junqueira potential halfway through growth",PotJunqueiraSpiral(index,t,R,phi,z),0.5*expected,1.e-12);
    ResetSpiralModel();
}

static void CheckInitializationFields(const char *name, const double field[4], const double reference[4], double tolerance){
    const char *components[] = {"potential","a_R","a_phi","a_z"};
    for(int i=0; i<4; i++){
        char label[128];
        snprintf(label,sizeof label,"%s initialization units: %s",name,components[i]);
        CheckRelative(label,field[i],reference[i],tolerance);
    }
}

static void CheckJunqueiraInitializationUnits(void){
    const MWPotUnits units = MWPotUnitsGalactic();
    const StructJunqueira2013 galactic = {
        .m = 2, .p = 14.*DegToRad, .Ws = -23., .Rs = 2.5, .R0 = 7.5, .phi0 = 0.3,
        .sigma = 4.7, .zeta0 = 600., .t0 = 400., .t1 = 1000., .te = 1100.
    };
    const MWPotUnits scaled_units = {.length_kpc=2., .velocity_kms=4., .time_myr=10., .mass_msun=1.};
    const StructJunqueira2013 scaled = {
        .m = 2, .p = 14.*DegToRad, .Ws = -11.5, .Rs = 1.25, .R0 = 3.75, .phi0 = 0.3,
        .sigma = 2.35, .zeta0 = 75., .t0 = 40., .t1 = 100., .te = 110.
    };

    ResetSpiralModel();
    CheckClose("Junqueira scaled-unit initializer",InitializeSpiralPotentialJunqueira2013InUnits(&scaled_units,0,scaled),0.,0.);
    CheckClose("Junqueira galactic-unit initializer",InitializeSpiralPotentialJunqueira2013InUnits(&units,1,galactic),0.,0.);
    CheckTrue("Junqueira spiral is active halfway through growth",SpiralAmplitude(1,700.*MWPOT_MYR,6.7*MWPOT_KPC)>0.);

    // Times in Myr, radii and heights in kpc, azimuths in radians.
    const double samples[][4] = {
        {250.,6.7,0.85,0.29}, {700.,6.7,0.85,0.29}, {700.,6.7,0.85,-0.29},
        {700.,6.7,0.85,0.}, {1100.,7.5,0.65,0.}, {1375.,9.2,-0.46,0.51}
    };
    for(size_t i=0; i<sizeof samples/sizeof samples[0]; i++){
        double t = samples[i][0]*MWPOT_MYR, R = samples[i][1]*MWPOT_KPC;
        double phi = samples[i][2], z = samples[i][3]*MWPOT_KPC;
        double expected[4], actual[4];
        PotAccJunqueiraSpiral(0,t,R,phi,z,expected,expected+1,expected+2,expected+3);
        PotAccJunqueiraSpiral(1,t,R,phi,z,actual,actual+1,actual+2,actual+3);
        CheckInitializationFields("Junqueira",actual,expected,2.e-12);
    }

    const double t = 700.*MWPOT_MYR, R = 6.7*MWPOT_KPC, phi = 0.85, z = 0.29*MWPOT_KPC;
    double expected[4], actual[4];
    PotAccJunqueiraSpiral(1,t,R,phi,z,expected,expected+1,expected+2,expected+3);
    MWPotUnits invalid = units;
    invalid.length_kpc = 0.;
    CheckTrue("Junqueira rejects invalid initialization units",
              InitializeSpiralPotentialJunqueira2013InUnits(&invalid,1,galactic)!=0);
    PotAccJunqueiraSpiral(1,t,R,phi,z,actual,actual+1,actual+2,actual+3);
    for(int i=0; i<4; i++)
        CheckClose("Junqueira existing field after rejected initialization",actual[i],expected[i],0.);
    ResetSpiralModel();
}

static void CheckCoxGomezInitializationUnits(void){
    const MWPotUnits units = MWPotUnitsGalactic();
    InitializeMilkyWayPotential(MWModelIrrgang2013ModelII);
    ResetSpiralModel();
    const int models[] = {CoxGomezSpiral,CosineSpiral};
    const int modes[] = {RigidSpiral,TransientSpiral};
    for(int i=0; i<2; i++){
        StructCoxGomes2002 native = BaseSpiral(models[i],modes[i]);
        StructCoxGomes2002 galactic = {
            .SpiralModelID = models[i], .mode = modes[i], .MWModelID = MWModelIrrgang2013ModelII,
            .m = 2, .p = 12.*DegToRad, .pi = 15.*DegToRad, .Ws = 20.,
            .Rs = 7., .R0 = 8., .phi0 = 0.3, .hs = 0.3, .rho0 = 3.e7,
            .t0 = 0., .t1 = 200., .te = 1000., .tpeak = 400., .t_lf = 100.
        };
        InitializeSpiralPotentialCoxGomez2002(0,native);
        CheckClose("Cox-Gomez galactic-unit initializer",InitializeSpiralPotentialCoxGomez2002InUnits(&units,1,galactic),0.,0.);
        double t = (i==0 ? 900. : 670.)*MWPOT_MYR, R = 5.5*MWPOT_KPC, phi = 0.4, z = 0.3*MWPOT_KPC;
        double expected[4], actual[4];
        PotAccCoxGomezSpiral(0,t,R,phi,z,expected,expected+1,expected+2,expected+3);
        PotAccCoxGomezSpiral(1,t,R,phi,z,actual,actual+1,actual+2,actual+3);
        CheckTrue("Cox-Gomez reference field is active",expected[0]!=0.);
        CheckInitializationFields(i==0 ? "Cox-Gomez" : "Cosine spiral",actual,expected,2.e-12);
    }
    ResetSpiralModel();
}

static void CheckBarInitializationUnits(void){
    const MWPotUnits units = MWPotUnitsGalactic();
    const MWPotUnits scaled_units = {.length_kpc=2., .velocity_kms=4., .time_myr=10., .mass_msun=20.};
    const StructDehnen2000 scaled = {
        .BarModelID = FerrersBarModel, .mode = ConstWb, .t1 = -0.1, .te = 100., .Wb = 20.,
        .phib = 25.*DegToRad, .ab = 1.75, .bb = 0.7, .cb = 0.5, .Mbar = 5.e8
    };
    const StructDehnen2000 galactic = {
        .BarModelID = FerrersBarModel, .mode = ConstWb, .t1 = -1., .te = 1000., .Wb = 40.,
        .phib = 25.*DegToRad, .ab = 3.5, .bb = 1.4, .cb = 1., .Mbar = 1.e10
    };
    CheckClose("Ferrers scaled-unit initializer",InitializeBarPotentialInUnits(&scaled_units,0,scaled),0.,0.);
    CheckClose("Ferrers galactic-unit initializer",InitializeBarPotentialInUnits(&units,1,galactic),0.,0.);
    double t = 0.3*MWPOT_GYR, R = 5.5*MWPOT_KPC, phi = 0.4, z = 0.3*MWPOT_KPC;
    double expected[4], actual[4];
    PotAccFerrersBar(0,t,R,phi,z,expected,expected+1,expected+2,expected+3);
    PotAccFerrersBar(1,t,R,phi,z,actual,actual+1,actual+2,actual+3);
    // The exterior elliptic-integral combinations amplify roundoff in the bar phase.
    CheckInitializationFields("Ferrers bar",actual,expected,2.e-10);

    StructDehnen2000 monari = BaseBar(MonariBarModel);
    monari.Rb = 3.5*MWPOT_KPC;
    monari.Ab = 484.*SQ(MWPOT_KMS);
    const StructDehnen2000 galactic_monari = {
        .BarModelID = MonariBarModel, .mode = ConstWb, .t1 = -1., .te = 1000., .Wb = 40.,
        .phib = 25.*DegToRad, .Rb = 3.5, .Ab = 484.
    };
    InitializeBarPotentialMonari2016(0,monari);
    CheckClose("Monari galactic-unit initializer",InitializeBarPotentialInUnits(&units,1,galactic_monari),0.,0.);
    const int model = MonariBarModel;
    const double native_monari[] = {
        PotBar(0,t,R,phi,z,model),ForceBarR(0,t,R,phi,z,model),
        ForceBarA(0,t,R,phi,z,model),ForceBarZ(0,t,R,phi,z,model)
    };
    const double unit_monari[] = {
        PotBar(1,t,R,phi,z,model),ForceBarR(1,t,R,phi,z,model),
        ForceBarA(1,t,R,phi,z,model),ForceBarZ(1,t,R,phi,z,model)
    };
    CheckInitializationFields("Monari bar",unit_monari,native_monari,2.e-12);
}

static StructDehnen2000 McGoughExampleBar(void){
    StructDehnen2000 bar = BaseBar(McGoughBarModel);
    bar.Wb = 0.;
    bar.phib = 0.35;
    bar.ab = 2.8887;
    bar.bb = 0.3513;
    bar.qb = 0.9307;
    bar.sigma2 = SQ(0.1865);
    bar.Mbar = 1.e10;
    return bar;
}

static void CheckMcGoughDiagnostic(void){
    char directory[] = ".mwpot-mcgough-XXXXXX";
    if(!mkdtemp(directory)){
        CheckTrue("Create working directory for McGough diagnostics",false);
        return;
    }
    if(chdir(directory)!=0){
        rmdir(directory);
        CheckTrue("Enter working directory for McGough diagnostics",false);
        return;
    }

    const char *filename = "CheckMcGouchBar_SIMP.dat";
    const int rank = MPIGetMyID();
    const double central_g = 1.2627728901534434e-77;
    const double cases[][3] = {
        {0.003,0.,0.},
        // Each G rounds to zero, but their sum rounds to the smallest subnormal.
        {0.004843,0.,nextafter(0.,1.)},
        {0.01,central_g,2.*central_g}
    };
    for(size_t i=0; i<sizeof cases/sizeof cases[0]; i++){
        StructDehnen2000 bar = McGoughExampleBar();
        bar.bb = cases[i][0];
        MPISetMyID(MPI_ROOT_RANK);
        InitializeBarPotentialMcGough(0,bar);
        MPISetMyID(rank);

        FILE *diagnostic = fopen(filename,"r");
        CheckTrue("McGough diagnostic file is readable",diagnostic!=NULL);
        if(!diagnostic) continue;
        char line[512];
        int count = 0;
        while(fgets(line,sizeof line,diagnostic)){
            double x, g, gs, ga;
            if(sscanf(line,"%lf %lf %lf %lf",&x,&g,&gs,&ga)!=4){
                CheckTrue("Read McGough diagnostic columns",false);
                break;
            }
            CheckTrue("Finite McGough diagnostic columns",isfinite(g)&&isfinite(gs)&&isfinite(ga));
            if(count==500){
                // The references are from direct quadrature at x=0.
                CheckClose("McGough diagnostic grid centre",x,0.,1.e-14);
                CheckRelative("McGough diagnostic G at the centre",g,cases[i][1],1.e-6);
                CheckRelative("McGough diagnostic Gs at the centre",gs,cases[i][2],1.e-6);
                CheckClose("McGough diagnostic Ga at the centre",ga,0.,1.e-6*cases[i][1]);
            }
            count++;
        }
        CheckClose("McGough diagnostic row count",count,1000,0.);
        fclose(diagnostic);
        remove(filename);
    }
    if(chdir("..")!=0){
        CheckTrue("Leave working directory for McGough diagnostics",false);
        return;
    }
    rmdir(directory);
}

static void CheckMcGoughField(void){
    StructDehnen2000 bar = McGoughExampleBar();
    InitializeBarPotentialMcGough(0,bar);

    const double t = 0., R = 8., phi = bar.phib+PI/3., z = 0.2;
    double rho, pot, aR, aA, aZ;
    RhoPotAccMcGoughBar(0,t,R,phi,z,&rho,&pot,&aR,&aA,&aZ);
    // References from direct integration of the Gaussian convolution in eq. (16).
    CheckRelative("McGough potential at the solar radius",pot,-5371.981352188422,1.e-9);
    CheckRelative("McGough azimuthal acceleration at the solar radius",aA,-3.249314138376349,1.e-9);
    CheckRelative("McGough standalone azimuthal acceleration",ForceAMcGoughBar(0,t,R,phi,z),aA,1.e-13);
    CheckRelative("McGough azimuthal acceleration reflected across the short axis",
                  ForceAMcGoughBar(0,t,R,bar.phib+2.*PI/3.,z),-aA,1.e-12);
    CheckCylForce("McGough bar",PotMcGoughBar,0,t,R,phi,z,aR,aA,aZ,1.e-8);

    int spirals[GetNumberOfSpirals()], bars[GetNumberOfBars()];
    for(int i=0; i<GetNumberOfSpirals(); i++) spirals[i] = NoSpiralModel;
    for(int i=0; i<GetNumberOfBars(); i++) bars[i] = NoBarModel;
    bars[0] = McGoughBarModel;
    double fields[] = {pot,aR,aA,aZ}, total[4];
    ForcesTotalSpiralBar(t,R,phi,z,spirals,bars,total,total+1,total+2,total+3);
    CheckInitializationFields("McGough through the total perturbation field",total,fields,1.e-13);

    RhoPotAccMcGoughBar(0,t,0.8,0.8,0.15,&rho,&pot,&aR,&aA,&aZ);
    CheckRelative("McGough combined density",rho,1251914289.3273878,1.e-9);
    CheckClose("McGough combined and standalone densities agree",rho,RhoMcGoughBar(0,t,0.8,0.8,0.15),0.);

    // Integrating in log scale preserves even a representable subnormal density.
    CheckRelative("McGough density in the outer tail",RhoMcGoughBar(0,t,10.,bar.phib,0.),
                  3.8436634599536864e-311,1.e-8);

    const double far_points[][4] = {
        {100.,bar.phib+0.5*PI,-430.0868756143839,-4.300765820361564},
        {300.,bar.phib,-143.3644000944325,-0.4778839500113201},
    };
    for(size_t i=0; i<sizeof far_points/sizeof far_points[0]; i++){
        const double *point = far_points[i];
        RhoPotAccMcGoughBar(0,t,point[0],point[1],0.,&rho,&pot,&aR,&aA,&aZ);
        // Both exact densities are well below the range of double precision.
        CheckClose("McGough far-field combined density",rho,0.,0.);
        CheckClose("McGough far-field standalone density",RhoMcGoughBar(0,t,point[0],point[1],0.),0.,0.);
        CheckRelative("McGough far-field potential",pot,point[2],1.e-10);
        CheckRelative("McGough far-field radial acceleration",aR,point[3],1.e-10);
        CheckClose("McGough far-field azimuthal acceleration on a principal axis",aA,0.,1.e-15);
        CheckClose("McGough far-field vertical acceleration in the plane",aZ,0.,0.);
    }
}

static void McGoughFields(int index, double t, double R, double phi, double z, double field[5]){
    RhoPotAccMcGoughBar(index,t,R,phi,z,field,field+1,field+2,field+3,field+4);
}

static void CheckMcGoughThinBars(void){
    StructDehnen2000 bar = McGoughExampleBar();
    const double R = 0.8, phi = 0.8, sigma = sqrt(bar.sigma2);
    // Independent adaptive integration of the Gaussian convolution.
    const double cases[][2] = {{1.e-5,-14598.035853844978},{0.01,-14958.559078577895}};
    for(size_t i=0; i<sizeof cases/sizeof cases[0]; i++){
        bar.qb = cases[i][0];
        const double z = bar.qb*sigma;
        InitializeBarPotentialMcGough(0,bar);
        double field[5];
        McGoughFields(0,0.,R,phi,z,field);
        char label[64];
        snprintf(label,sizeof label,"McGough vertical acceleration at qb=%g",bar.qb);
        CheckRelative(label,field[4],cases[i][1],1.e-10);
        CheckRelative("McGough thin-bar standalone vertical acceleration",ForceZMcGoughBar(0,0.,R,phi,z),field[4],1.e-13);
        CheckRelative("McGough thin-bar vertical reflection symmetry",ForceZMcGoughBar(0,0.,R,phi,-z),-field[4],1.e-13);
        CheckClose("McGough thin-bar vertical acceleration in the plane",ForceZMcGoughBar(0,0.,R,phi,0.),0.,0.);
    }
}

static void CheckMcGoughProlateBars(void){
    StructDehnen2000 bar = McGoughExampleBar();
    // References from independent adaptive integration of the Gaussian convolution.
    const double cases[][2] = {
        {1.,-129250.297075468},
        {1.+1.e-8,-129250.296732881},
        {1.5,-114547.067818781}
    };
    for(size_t i=0; i<sizeof cases/sizeof cases[0]; i++){
        bar.qb = cases[i][0];
        InitializeBarPotentialMcGough(0,bar);
        char label[80];
        snprintf(label,sizeof label,"McGough central potential at qb=%.9g",bar.qb);
        CheckRelative(label,PotMcGoughBar(0,0.,0.,bar.phib,0.),cases[i][1],1.e-9);
    }

    bar.qb = 1.e6;
    InitializeBarPotentialMcGough(0,bar);
    CheckRelative("McGough central potential at qb=1e6",
                  PotMcGoughBar(0,0.,0.,bar.phib,0.),-2.568859773681875,1.e-9);
    // At a height comparable to the prolate scale, the vertical force checks
    // the additional shape factor in the transformed acceleration integral.
    const double z = 0.2*bar.qb*sqrt(bar.sigma2);
    double field[5];
    McGoughFields(0,0.,0.8,0.8,z,field);
    CheckRelative("McGough prolate off-axis potential",field[1],-2.369787206620248,1.e-9);
    CheckRelative("McGough prolate radial acceleration",field[2],-0.2053969103664845,1.e-9);
    CheckRelative("McGough prolate azimuthal acceleration",field[3],-0.04889749049580083,1.e-9);
    CheckRelative("McGough prolate vertical acceleration",field[4],-2.345313171345638e-6,1.e-9);
}

static void CheckExponentialBarPatternSpeed(void){
    StructDehnen2000 bar = McGoughExampleBar();
    const MWPotUnits units = MWPotUnitsNative();
    bar.mode = ExpDownWb;
    bar.te = 5.*MWPOT_MYR;
    bar.t1 = nextafter(bar.te,0.);
    bar.tdown = 50.*MWPOT_MYR;
    bar.Wb = bar.Wbf = 40.;
    CheckClose("Exponential bar initialization with nearly equal times",
               InitializeBarPotentialInUnits(&units,0,bar),EXIT_SUCCESS,0.);
    CheckClose("Exponential bar constant speed with nearly equal times",BarPatternSpeed(0,MWPOT_MYR),40.,0.);
    CheckClose("Exponential bar constant speed derivative",dBarPatternSpeed(0,MWPOT_MYR),0.,0.);
    double field[5];
    McGoughFields(0,MWPOT_MYR,0.8,0.8,0.15,field);
    for(int i=0; i<5; i++) CheckTrue("Exponential bar finite field with nearly equal times",isfinite(field[i]));
    CheckTrue("Exponential bar has a nonzero potential when growing",field[1]<0.);

    bar.Wbf = 55.;
    CheckClose("Exponential bar initialization with distinct speeds and nearly equal times",
               InitializeBarPotentialInUnits(&units,0,bar),EXIT_SUCCESS,0.);
    const double interval = bar.te-bar.t1;
    CheckClose("Exponential bar speed at t1 for a short interval",BarPatternSpeed(0,bar.t1),bar.Wbf,0.);
    CheckClose("Exponential bar speed at te for a short interval",BarPatternSpeed(0,bar.te),bar.Wb,0.);
    CheckRelative("Exponential bar short-interval derivative",dBarPatternSpeed(0,bar.t1),
                  (bar.Wb-bar.Wbf)/interval,1.e-14);

    bar.t1 = MWPOT_MYR;
    bar.tdown = 5.*MWPOT_MYR;
    CheckClose("Exponential bar ordinary initialization",InitializeBarPotentialInUnits(&units,0,bar),EXIT_SUCCESS,0.);
    const double h = 1.e-4*MWPOT_MYR;
    CheckClose("Exponential bar pattern speed derivative before t1",dBarPatternSpeed(0,bar.t1-h),0.,0.);
    const double right_difference = (-3.*BarPatternSpeed(0,bar.t1) + 4.*BarPatternSpeed(0,bar.t1+h)
                                     - BarPatternSpeed(0,bar.t1+2.*h))/(2.*h);
    CheckRelative("Exponential bar pattern speed right derivative at t1",dBarPatternSpeed(0,bar.t1),
                  right_difference,1.e-9);
    const double epochs[] = {3.*MWPOT_MYR,bar.te};
    for(size_t i=0; i<sizeof epochs/sizeof epochs[0]; i++){
        const double t = epochs[i];
        const double difference = (BarPatternSpeed(0,t+h)-BarPatternSpeed(0,t-h))/(2.*h);
        CheckRelative("Exponential bar pattern speed derivative vs. central difference",dBarPatternSpeed(0,t),difference,1.e-9);
    }

    bar.t0 = 0.;
    StructDehnen2000 fixed = bar;
    fixed.mode = ConstWb;
    fixed.Wb = 0.;
    fixed.phib = 0.;
    InitializeBarPotentialMcGough(1,fixed);
    const double short_timescales[] = {0.05*MWPOT_MYR,0.001*MWPOT_MYR};
    for(size_t i=0; i<sizeof short_timescales/sizeof short_timescales[0]; i++){
        bar.tdown = short_timescales[i];
        CheckClose("Rapid exponential bar initialization",
                   InitializeBarPotentialInUnits(&units,0,bar),EXIT_SUCCESS,0.);
        CheckClose("Rapid exponential bar angle anchored at te",BarPositionAngle(0,bar.te,0.),bar.phib,0.);
        McGoughFields(0,0.,0.8,0.8,0.15,field);
        for(int j=0; j<5; j++) CheckClose("Rapid exponential bar before growth",field[j],0.,0.);

        const double before = nextafter(bar.t1,-INFINITY), after = nextafter(bar.t1,INFINITY);
        const double angle_at_t1 = BarPositionAngle(0,bar.t1,0.);
        CheckClose("Rapid exponential bar speed immediately before t1",BarPatternSpeed(0,before),bar.Wbf,0.);
        CheckClose("Rapid exponential bar speed at t1",BarPatternSpeed(0,bar.t1),bar.Wbf,0.);
        CheckClose("Rapid exponential bar speed immediately after t1",BarPatternSpeed(0,after),bar.Wbf,1.e-11);
        CheckClose("Rapid exponential bar angle immediately before t1",BarPositionAngle(0,before,0.),angle_at_t1,1.e-14);
        CheckClose("Rapid exponential bar angle immediately after t1",BarPositionAngle(0,after,0.),angle_at_t1,1.e-14);

        const long double decay_at_end = expl(-((long double)bar.te-bar.t1)/bar.tdown);
        const long double coefficient = ((long double)bar.Wb-bar.Wbf)/(1.-decay_at_end);
        const double growing_time = 0.286*MWPOT_MYR;
        CheckClose("Rapid exponential bar speed during growth",BarPatternSpeed(0,growing_time),bar.Wbf,0.);
        const double times[] = {growing_time,bar.t1,bar.t1+0.3*bar.tdown,3.*MWPOT_MYR,
                                bar.te-0.002*bar.tdown,6.*MWPOT_MYR};
        for(size_t j=0; j<sizeof times/sizeof times[0]; j++){
            const double t = times[j];
            // Direct antiderivative of W_inf - coefficient*exp(-(t-t1)/tdown).
            const long double start = fmax(t,bar.t1);
            const long double decay = expl(-(start-bar.t1)/bar.tdown);
            const double angle = bar.phib + (bar.Wbf+coefficient)*(start-bar.te)
                                 + coefficient*bar.tdown*(decay-decay_at_end) + bar.Wbf*(t-start);
            CheckClose("Rapid exponential bar angle vs. analytic integral",BarPositionAngle(0,t,0.),angle,1.e-14);

            McGoughFields(0,t,0.8,0.8,0.15,field);
            double reference[5];
            McGoughFields(1,t,0.8,0.8-angle,0.15,reference);
            for(int k=0; k<5; k++)
                CheckRelative("Rapid exponential field vs. static bar at analytic angle",field[k],reference[k],1.e-12);
        }
    }
    remove("VariableBar00.dat");
}

static void CheckMcGoughExponentialInitialization(void){
    StructDehnen2000 bar = McGoughExampleBar();
    bar.mode = ExpDownWb;
    bar.t0 = 0.;
    bar.t1 = 1.;
    bar.te = 5.;
    bar.tdown = 0.001;
    bar.Wbf = 55.;
    bar.Wb = 40.;
    const MWPotUnits units = MWPotUnitsGalactic();
    CheckClose("McGough valid exponential initialization in Galactic units",
               InitializeBarPotentialInUnits(&units,0,bar),EXIT_SUCCESS,0.);

    StructDehnen2000 native = bar;
    native.t1 *= MWPOT_MYR;
    native.te *= MWPOT_MYR;
    native.tdown *= MWPOT_MYR;
    InitializeBarPotentialMcGough(1,native);

    const double t = 0.286*MWPOT_MYR;
    const double speed = BarPatternSpeed(0,t), angle = BarPositionAngle(0,t,0.);
    double reference[5], field[5];
    McGoughFields(0,t,0.8,0.8,0.15,reference);
    McGoughFields(1,t,0.8,0.8,0.15,field);
    CheckClose("McGough direct and Galactic initialization speed",BarPatternSpeed(1,t),speed,0.);
    CheckClose("McGough direct and Galactic initialization angle",BarPositionAngle(1,t,0.),angle,0.);
    for(int j=0; j<5; j++) CheckClose("McGough direct and Galactic initialization field",field[j],reference[j],0.);

    const struct {
        const char *label;
        double tdown, te;
    } invalid[] = {
        {"McGough rejects zero tdown",0.,bar.te},
        {"McGough rejects negative tdown",-bar.tdown,bar.te},
        {"McGough rejects te equal to t1",bar.tdown,bar.t1},
        {"McGough rejects te earlier than t1",bar.tdown,0.8}
    };
    for(size_t i=0; i<sizeof invalid/sizeof invalid[0]; i++){
        StructDehnen2000 bad = bar;
        bad.tdown = invalid[i].tdown;
        bad.te = invalid[i].te;
        bad.phib += 0.25;
        CheckTrue(invalid[i].label,InitializeBarPotentialInUnits(&units,0,bad)!=EXIT_SUCCESS);
        bad.t1 *= MWPOT_MYR;
        bad.te *= MWPOT_MYR;
        bad.tdown *= MWPOT_MYR;
        InitializeBarPotentialMcGough(1,bad);
        for(int index=0; index<2; index++){
            CheckClose("McGough preserves speed after invalid exponential initialization",BarPatternSpeed(index,t),speed,0.);
            CheckClose("McGough preserves angle after invalid exponential initialization",BarPositionAngle(index,t,0.),angle,0.);
            McGoughFields(index,t,0.8,0.8,0.15,field);
            for(int j=0; j<5; j++)
                CheckClose("McGough preserves field after invalid exponential initialization",field[j],reference[j],0.);
        }
    }
}

static void CheckMcGoughInitialization(void){
    StructDehnen2000 bar = McGoughExampleBar();
    const MWPotUnits units = MWPotUnitsNative();
    bar.t0 = 100.*MWPOT_MYR;
    bar.t1 = 200.*MWPOT_MYR;
    const double t = 150.*MWPOT_MYR;
    double reference[5], field[5];
    CheckClose("McGough valid initialization",InitializeBarPotentialInUnits(&units,0,bar),EXIT_SUCCESS,0.);
    McGoughFields(0,t,0.8,0.8,0.15,reference);

    const char *names[] = {"zero sigma2", "zero qb", "zero bb", "zero ab", "reversed growth times"};
    StructDehnen2000 invalid[] = {bar,bar,bar,bar,bar};
    invalid[0].sigma2 = 0.;
    invalid[1].qb = 0.;
    invalid[2].bb = 0.;
    invalid[3].ab = 0.;
    invalid[4].t0 = bar.t1;
    invalid[4].t1 = bar.t0;
    for(size_t i=0; i<sizeof names/sizeof names[0]; i++){
        char label[64];
        snprintf(label,sizeof label,"McGough rejects %s",names[i]);
        CheckTrue(label,InitializeBarPotentialInUnits(&units,0,invalid[i])!=EXIT_SUCCESS);
        McGoughFields(0,t,0.8,0.8,0.15,field);
        for(int j=0; j<5; j++) CheckClose("McGough preserves the old field after rejection",field[j],reference[j],0.);
        InitializeBarPotentialMcGough(0,invalid[i]);
        McGoughFields(0,t,0.8,0.8,0.15,field);
        for(int j=0; j<5; j++) CheckClose("McGough direct initializer preserves the old field",field[j],reference[j],0.);
    }

    bar.t0 = bar.t1;
    CheckClose("McGough accepts instantaneous growth",InitializeBarPotentialInUnits(&units,0,bar),EXIT_SUCCESS,0.);
    bar.t1 = -1.;
    CheckClose("McGough accepts disabled growth",InitializeBarPotentialInUnits(&units,0,bar),EXIT_SUCCESS,0.);
}

static void CheckMcGoughGrowthAndDamping(void){
    StructDehnen2000 bar = McGoughExampleBar();
    const double R = 0.8, phi = 0.8, z = 0.15;
    double full[5], field[5];
    InitializeBarPotentialMcGough(1,bar);
    McGoughFields(1,0.,R,phi,z,full);

    bar.t0 = 100.*MWPOT_MYR;
    bar.t1 = 200.*MWPOT_MYR;
    bar.tbpx = 300.*MWPOT_MYR;
    bar.tdamp = 50.*MWPOT_MYR;
    InitializeBarPotentialMcGough(0,bar);
    const double epochs[][2] = {{50.,0.},{100.,0.},{150.,0.5},{200.,1.},{250.,1.},{300.,1.},{350.,exp(-1.)}};
    const CylPotential scalar[] = {RhoMcGoughBar,PotMcGoughBar,ForceRMcGoughBar,ForceAMcGoughBar,ForceZMcGoughBar};
    for(size_t i=0; i<sizeof epochs/sizeof epochs[0]; i++){
        const double t = epochs[i][0]*MWPOT_MYR, amplitude = epochs[i][1];
        McGoughFields(0,t,R,phi,z,field);
        for(int j=0; j<5; j++){
            char label[96];
            snprintf(label,sizeof label,"McGough growth and damping at %g Myr, field %d",epochs[i][0],j);
            CheckRelative(label,field[j],amplitude*full[j],1.e-12);
            CheckRelative("McGough evolving standalone vs. combined field",scalar[j](0,t,R,phi,z),field[j],1.e-12);
        }
    }

    bar.t1 = bar.t0;
    InitializeBarPotentialMcGough(0,bar);
    McGoughFields(0,bar.t0-MWPOT_MYR,R,phi,z,field);
    for(int j=0; j<5; j++) CheckClose("McGough before instantaneous growth",field[j],0.,0.);
    McGoughFields(0,bar.t0,R,phi,z,field);
    for(int j=0; j<5; j++) CheckRelative("McGough instantaneous growth",field[j],full[j],1.e-12);

    bar.t1 = -1.;
    bar.tbpx = 0.;
    bar.tdamp = MWPOT_MYR;
    InitializeBarPotentialMcGough(0,bar);
    McGoughFields(0,745.5*MWPOT_MYR,R,phi,z,field);
    for(int j=0; j<5; j++){
        double expected = copysign(exp(log(fabs(full[j]))-745.5),full[j]);
        CheckClose("McGough representable field after strong damping",field[j],expected,2.*nextafter(0.,1.));
    }
}

static void CheckMcGoughLengthChange(void){
    StructDehnen2000 bar = McGoughExampleBar();
    const double original_length = bar.ab;
    InitializeBarPotentialMcGough(0,bar);
    CheckClose("McGough initial bar length",BarLength(0,0.),original_length,0.);

    double original[5], shortened[5], reinitialized[5];
    McGoughFields(0,0.,1.5,bar.phib,0.05,original);
    bar.ab = 0.5;
    InitializeBarPotentialMcGough(1,bar);
    CheckClose("McGough length setter",SetBarLength(0,bar.ab),bar.ab,0.);
    CheckClose("McGough reported length after setter",BarLength(0,0.),bar.ab,0.);
    CheckTrue("McGough rejects nonpositive length",isnan(SetBarLength(0,0.)));
    CheckClose("McGough preserves the length on invalid input",BarLength(0,0.),bar.ab,0.);

    const double positions[][3] = {{1.5,bar.phib,0.05},{0.8,0.8,0.15}};
    for(size_t i=0; i<sizeof positions/sizeof positions[0]; i++){
        const double *pos = positions[i];
        McGoughFields(0,0.,pos[0],pos[1],pos[2],shortened);
        McGoughFields(1,0.,pos[0],pos[1],pos[2],reinitialized);
        for(int j=0; j<5; j++)
            CheckRelative("McGough length setter vs. reinitialization",shortened[j],reinitialized[j],1.e-13);
    }
    CheckTrue("McGough length change affects the field",PotMcGoughBar(0,0.,1.5,bar.phib,0.05)!=original[1]);
    SetBarLength(0,original_length);
    McGoughFields(0,0.,1.5,bar.phib,0.05,shortened);
    for(int j=0; j<5; j++) CheckRelative("McGough restores the original field",shortened[j],original[j],1.e-13);
}

static void CheckMcGoughQuadratureBoundary(void){
    StructDehnen2000 bar = BaseBar(McGoughBarModel);
    bar.ab = 3.5*MWPOT_KPC;
    bar.bb = 1.4*MWPOT_KPC;
    bar.qb = 0.7;
    bar.Mbar = 1.e10*MWPOT_MSUN;
    // Straddle the old Taylor cutoff at a quadrature node, where the field jumped.
    bar.sigma2 = 0.49*SQ(MWPOT_KPC)*(1.-1.e-10);
    InitializeBarPotentialMcGough(0,bar);
    bar.sigma2 = 0.49*SQ(MWPOT_KPC)*(1.+1.e-10);
    InitializeBarPotentialMcGough(1,bar);
    double t = 0.9*MWPOT_GYR, R = 4.8*MWPOT_KPC, phi = 1.2, z = -0.45*MWPOT_KPC;
    double lower[4], upper[4], rho;
    RhoPotAccMcGoughBar(0,t,R,phi,z,&rho,lower,lower+1,lower+2,lower+3);
    RhoPotAccMcGoughBar(1,t,R,phi,z,&rho,upper,upper+1,upper+2,upper+3);
    CheckInitializationFields("McGough quadrature boundary",upper,lower,1.e-8);
}

static void CheckSpiralForces(const char *name, double t, double R, double phi, double z){
    double pot, aR, aA, aZ;
    PotAccCoxGomezSpiral(0,t,R,phi,z,&pot,&aR,&aA,&aZ);
    CheckRelative("spiral potential from PotAcc and Pot",pot,PotSpiralCG(0,t,R,phi,z),1.e-12);
    CheckCylForce(name,PotSpiralCG,0,t,R,phi,z,aR,aA,aZ,1.e-5);
}

static void CheckSpirals(void){
    InitializeMilkyWayPotential(MWModelIrrgang2013ModelII);
    ResetSpiralModel();
    const int models[] = {CoxGomezSpiral, CosineSpiral};
    const int modes[] = {RigidSpiral, TransientSpiral};
    for(int im=0; im<2; im++){
        for(int jm=0; jm<2; jm++){
            char name[64];
            snprintf(name,sizeof name,"%s %s spiral",models[im]==CoxGomezSpiral?"Cox-Gomez":"Cosine",
                     modes[jm]==RigidSpiral?"rigid":"transient");
            SetPowerIndexForSpiralLifetime(modes[jm]==TransientSpiral ? 0.5 : 0.);
            InitializeSpiralPotentialCoxGomez2002(0,BaseSpiral(models[im],modes[jm]));
            double t = modes[jm]==RigidSpiral ? 0.9*MWPOT_GYR : 0.2*MWPOT_GYR+0.07*MWPOT_GYR+0.4*MWPOT_GYR;
            CheckTrue("spiral amplitude is active at the test time",SpiralAmplitude(0,t,5.5*MWPOT_KPC)>0.1);
            CheckSpiralForces(name,t,5.5*MWPOT_KPC,0.4,0.3*MWPOT_KPC);
            CheckSpiralForces(name,t,9.0*MWPOT_KPC,-2.1,-0.2*MWPOT_KPC);

            // on the rotation axis the arm contributes nothing and does not abort
            double pot, aR, aA, aZ;
            PotAccCoxGomezSpiral(0,t,0.,0.,0.3*MWPOT_KPC,&pot,&aR,&aA,&aZ);
            CheckClose("spiral potential on the axis",pot,0.,0.);
            CheckClose("spiral vertical force on the axis",aZ,0.,0.);
            CheckClose("spiral potential on the axis (Pot)",PotSpiralCG(0,t,0.,0.,0.3*MWPOT_KPC),0.,0.);
        }
    }
    SetPowerIndexForSpiralLifetime(0.);

    // rigid arm: damping continues after the growth phase
    InitializeSpiralPotentialCoxGomez2002(0,BaseSpiral(CoxGomezSpiral,RigidSpiral));
    SetSpiralDampingParameters(1.0,0.1*MWPOT_GYR,0.1*MWPOT_GYR);
    double t = 0.6*MWPOT_GYR;
    CheckRelative("rigid spiral damps after growth",SpiralAmplitude(0,t,8.*MWPOT_KPC),exp(-(t-0.1*MWPOT_GYR)/(0.1*MWPOT_GYR)),1.e-12);
    SetSpiralDampingParameters(0.,0.,0.);

    // rigid arm: SpiralPositionRadius inverts SpiralPositionAngle
    double R = 5.5*MWPOT_KPC;
    CheckRelative("rigid spiral position radius",SpiralPositionRadius(0,t,SpiralPositionAngle(0,t,R)),R,1.e-12);
}

static void CheckTotalWithSpiral(int model, int spiral_model, int mode){
    int spirals[GetNumberOfSpirals()], bars[GetNumberOfBars()];
    for(int i=0; i<GetNumberOfSpirals(); i++) spirals[i] = NoSpiralModel;
    for(int i=0; i<GetNumberOfBars(); i++)    bars[i] = NoBarModel;
    InitializeMilkyWayPotential(model);
    if(spiral_model==JunqueiraSpiral){
        InitializeSpiralPotentialJunqueira2013(0,BaseJunqueiraSpiral());
    }else{
        StructCoxGomes2002 sp = BaseSpiral(spiral_model,mode);
        sp.MWModelID = model;
        InitializeSpiralPotentialCoxGomez2002(0,sp);
    }
    spirals[0] = spiral_model;

    char name[100], label[256];
    GetMilkyWayModelName(model,name);
    double t = (mode==TransientSpiral ? 0.62 : 0.9)*MWPOT_GYR;
    double pos[3] = {4.1*MWPOT_KPC,3.3*MWPOT_KPC,0.2*MWPOT_KPC}, acc[3], pot, acc0[3], pot0;
    double R = hypot(pos[0],pos[1]), phi = atan2(pos[1],pos[0]);
    if(phi<0.) phi += 2.*PI;
    GravitationalForcePotentialTotalBarSpiral(t,pos,acc,&pot,model,spirals,bars);
    GravitationalForcePotentialTotal(t,pos,acc0,&pot0,model);
    snprintf(label,sizeof label,"%s total potential includes spiral %d",name,spiral_model);
    CheckRelative(label,pot,Potential2DTotal(t,R,phi,pos[2],model,spirals,bars),1.e-12);
    snprintf(label,sizeof label,"%s spiral %d changes the potential",name,spiral_model);
    CheckTrue(label,pot!=pot0);

    double h = 1.e-5*MWPOT_KPC;
    for(int dim=0; dim<3; dim++){
        double ref = pos[dim], plus, minus, scratch[3];
        pos[dim] = ref+h;
        GravitationalForcePotentialTotalBarSpiral(t,pos,scratch,&plus,model,spirals,bars);
        pos[dim] = ref-h;
        GravitationalForcePotentialTotalBarSpiral(t,pos,scratch,&minus,model,spirals,bars);
        pos[dim] = ref;
        snprintf(label,sizeof label,"%s with spiral %d force component %d",name,spiral_model,dim);
        CheckClose(label,acc[dim],(minus-plus)/(2.*h),1.e-6*fabs(acc[dim])+0.0031);
    }
    ResetSpiralModel();
}

/// Background models at the centre
static void CheckCentres(void){
    for(int model=0; model<NumberOfMWModel; model++){
        if(model==MWModelBaba2018UserInput) continue;   // needs external parameters
        if(model==MWModelBinneyLogarithmic)
            InitializeMilkyWayPotentialBinneyLogarithmic(220.*MWPOT_KMS,0.5*MWPOT_KPC,0.9);
        else
            InitializeMilkyWayPotential(model);
        double pos[3] = {0.,0.,0.}, acc[3], pot;
        GravitationalForcePotentialTotal(0.,pos,acc,&pot,model);
        char name[100], label[256];
        GetMilkyWayModelName(model,name);
        snprintf(label,sizeof label,"%s finite at the centre",name);
        CheckTrue(label,isfinite(pot)&&isfinite(acc[0])&&isfinite(acc[1])&&isfinite(acc[2]));
    }
}

int main(void){
    MPISetMyID(1);  // silence the root-rank diagnostics
    CheckMonariBar();
    CheckFerrersBar();
    CheckWilliamsEvansBar();
    CheckSormaniBarDensity();
    CheckHuntBovyBar();
    CheckLongMuraliBar();
    CheckWeggGerhardBar();
    CheckVariableBars();
    CheckDwekWangBar();
    CheckCentres();
    CheckSpirals();
    CheckJunqueiraSpiral();
    CheckTotalWithSpiral(MWModelIrrgang2013ModelII,CosineSpiral,RigidSpiral);
    CheckTotalWithSpiral(MWModelIrrgang2013ModelII,CoxGomezSpiral,RigidSpiral);
    CheckTotalWithSpiral(MWModelWang2012,CoxGomezSpiral,RigidSpiral);
    CheckTotalWithSpiral(MWModelBovy2015,CoxGomezSpiral,TransientSpiral);
    CheckTotalWithSpiral(MWModelBovy2015,JunqueiraSpiral,RigidSpiral);
    CheckJunqueiraInitializationUnits();
    CheckCoxGomezInitializationUnits();
    CheckBarInitializationUnits();
    CheckMcGoughDiagnostic();
    CheckMcGoughField();
    CheckMcGoughThinBars();
    CheckMcGoughProlateBars();
    CheckExponentialBarPatternSpeed();
    CheckMcGoughExponentialInitialization();
    CheckMcGoughInitialization();
    CheckMcGoughGrowthAndDamping();
    CheckMcGoughLengthChange();
    CheckMcGoughQuadratureBoundary();

    if(failures!=0){
        fprintf(stderr,"%d perturbation check(s) failed\n",failures);
        return EXIT_FAILURE;
    }
    puts("All perturbation checks passed.");
    return EXIT_SUCCESS;
}
