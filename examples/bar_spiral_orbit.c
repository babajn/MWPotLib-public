// Orbit in a Milky Way model with a rotating bar and spiral arms.
//
// usage: bar_spiral_orbit [ModelID]       (default: MWPotential2014)
// Two runs of the same star: (1) with a bar rotating at Wb, where the Jacobi integral
// E_J = E - Wb*Lz is conserved, and (2) with spiral arms rotating at a different pattern
// speed added, where no such integral exists and E_J changes.
// output (one block per run): t [Myr], x, y, z [kpc] (inertial), x_bar, y_bar [kpc]
// (frame rotating with the bar, its major axis along x_bar), E_J relative change
#include "config.h"
#include "MilkyWayPotentialLibrary.h"

static int model = MWModelBovy2015;
static int *spirals, *bars;

static void Force(double t, double *q, double *a, double *pot){
    GravitationalForcePotentialTotalBarSpiral(t,q,a,pot,model,spirals,bars);
}

static void InitializeBar(void){
    StructDehnen2000 bar;
    memset(&bar,0,sizeof bar);
    bar.BarModelID = MonariBarModel;
    bar.mode = ConstWb;
    bar.t0   = 0.;
    bar.t1   = -1.;                     // full strength from the start
    bar.te   = MWPOT_GYR;              // the bar angle reaches phib at t = te
    bar.Wb   = 40.;                    // km/s/kpc
    bar.phib = 25.*DegToRad;
    bar.Rb   = 3.5;
    bar.Ab   = 0.01*SQ(220.);
    InitializeBarPotentialMonari2016(0,bar);
}

static void InitializeSpiral(void){
    StructCoxGomes2002 sp;
    memset(&sp,0,sizeof sp);
    sp.SpiralModelID = CoxGomezSpiral;
    sp.mode = RigidSpiral;
    sp.MWModelID = model;
    sp.m    = 2;
    sp.p    = 12.*DegToRad;             // pitch angle
    sp.pi   = 12.*DegToRad;
    sp.Ws   = 20.;                    // km/s/kpc, slower than the bar
    sp.Rs   = 7.;
    sp.R0   = 8.;
    sp.phi0 = 0.3;
    sp.hs   = 0.3;
    sp.rho0 = 0.03/CUBE(MWPOT_PC);     // 0.03 Msun/pc^3 in Msun/kpc^3
    sp.t0   = 0.;
    sp.t1   = 0.2*MWPOT_GYR;         // grows over 200 Myr
    sp.te   = MWPOT_GYR;
    InitializeSpiralPotentialCoxGomez2002(0,sp);
}

static double Jacobi(double t, double *q, double *p){
    double a[3], pot;
    Force(t,q,a,&pot);
    return 0.5*NORM2(p)+pot-BarPatternSpeed(0,t)*(q[0]*p[1]-q[1]*p[0]);
}

static void Run(const char *title){
    double R0 = 8.;
    double q[3] = {R0,0.,0.1};
    double p[3] = {20.,CircularVelocity(R0,model),10.};
    const int steps = 20000;
    double a[3], pot, t = 0., dt = 0.1*MWPOT_MYR;
    Force(t,q,a,&pot);
    double EJ0 = Jacobi(t,q,p), dEJ_max = 0.;

    printf("# %s\n",title);
    printf("# t[Myr] x[kpc] y[kpc] z[kpc] x_bar[kpc] y_bar[kpc] dE_J/|E_J|\n");
    for(int i=0; i<steps; i++){
        if(i%50==0){
            double phib = BarPositionAngle(0,t,0.);
            double xb   =  q[0]*cos(phib)+q[1]*sin(phib);
            double yb   = -q[0]*sin(phib)+q[1]*cos(phib);
            double dEJ  = (Jacobi(t,q,p)-EJ0)/fabs(EJ0);
            dEJ_max = MAX(dEJ_max,fabs(dEJ));
            printf("%8.2f %8.4f %8.4f %8.4f %8.4f %8.4f %10.3e\n",t/MWPOT_MYR,q[0],q[1],q[2],xb,yb,dEJ);
        }
        t = MWPotIntegratorSymplectic4th(t,dt,q,p,a,&pot,Force);
    }
    printf("# max |dE_J/E_J| = %.2e\n\n\n",dEJ_max);
}

int main(int argc, char **argv){
    MPISetMyID(1);
    if(argc>1) model = atoi(argv[1]);
    InitializeMilkyWayPotential(model);

    int nspiral = GetNumberOfSpirals(), nbar = GetNumberOfBars();
    spirals = malloc(nspiral*sizeof(int));
    bars    = malloc(nbar*sizeof(int));
    for(int i=0; i<nspiral; i++) spirals[i] = NoSpiralModel;
    for(int i=0; i<nbar; i++)    bars[i]    = NoBarModel;

    InitializeBar();
    bars[0] = MonariBarModel;
    Run("run 1: bar only (Wb = 40 km/s/kpc); the Jacobi integral is conserved");

    InitializeSpiral();
    spirals[0] = CoxGomezSpiral;
    Run("run 2: bar + spiral arms (Ws = 20 km/s/kpc); no Jacobi integral");

    free(spirals);
    free(bars);
    return EXIT_SUCCESS;
}
