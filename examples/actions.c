// Actions (J_R, J_phi, J_z) along an orbit with the Stackel fudge.
//
// usage: actions [ModelID [vR vphi vz]]   (km/s; default: MWPotential2014, (30, Vc, 20))
// The orbit is that of examples/orbit.c. The actions are integrals of motion, so their
// spread along the orbit measures the accuracy of the fudge (exact for a Stackel potential,
// e.g. ModelID 17 = Batsleer & Dejonghe 1994; typically < 1% for disk orbits otherwise).
// output: t [Myr], R, z [kpc], J_R, J_phi, J_z [kpc km/s]
#include "config.h"
#include "MilkyWayPotentialLibrary.h"

static int model = MWModelBovy2015;

static void Force(double t, double *q, double *a, double *pot){
    GravitationalForcePotentialTotal(t,q,a,pot,model);
}

int main(int argc, char **argv){
    MPISetMyID(1);
    if(argc>1) model = atoi(argv[1]);
    InitializeMilkyWayPotential(model);
    InitializeActionForStackelPotential(model);

    double R0 = 8.;
    double vel[3] = {30.,CircularVelocity(R0,model),20.};
    if(argc>4)
        for(int k=0; k<3; k++) vel[k] = atof(argv[2+k]);
    double q[3] = {R0,0.,0.}, p[3] = {vel[0],vel[1],vel[2]}, a[3], pot;

    const int steps = 20000;
    double t = 0., dt = 0.1*MWPOT_MYR;
    double sum[3] = {0.,0.,0.}, sum2[3] = {0.,0.,0.};
    int n = 0;
    Force(t,q,a,&pot);

    char name[100];
    GetMilkyWayModelName(model,name);
    printf("# Stackel fudge actions along an orbit in %s\n",name);
    printf("# t[Myr] R[kpc] z[kpc] J_R J_phi J_z [kpc km/s]\n");
    for(int i=0; i<steps; i++){
        if(i%200==0){
            double J[3];
            // NULL: the focal distance Delta is estimated at each point
            CalcActionWithStackelFudge(q,p,&J[0],&J[1],&J[2],NULL);
            printf("%8.2f %8.4f %8.4f %12.5f %12.5f %12.5f\n",t/MWPOT_MYR,
                   hypot(q[0],q[1]),q[2],J[0],J[1],J[2]);
            for(int k=0; k<3; k++){
                sum[k]  += J[k];
                sum2[k] += SQ(J[k]);
            }
            n++;
        }
        t = MWPotIntegratorSymplectic4th(t,dt,q,p,a,&pot,Force);
    }
    const char *label[3] = {"J_R","J_phi","J_z"};
    for(int k=0; k<3; k++){
        double mean = sum[k]/n;
        double rms  = sqrt(MAX(0.,sum2[k]/n-SQ(mean)));
        printf("# %-5s mean = %12.5f kpc km/s, rms/mean = %.2e\n",label[k],mean,rms/fabs(mean));
    }
    return EXIT_SUCCESS;
}
