// Orbit of a disk star in an axisymmetric Milky Way model.
//
// usage: orbit [ModelID [vR vphi vz]]     (km/s; default: MWPotential2014, (30, Vc, 20))
// The star starts at (R, z) = (8, 0) kpc and is integrated for 2 Gyr with the 4th-order
// symplectic integrator. Energy E and angular momentum Lz are conserved, which the last two
// columns check.
// output: t [Myr], R, z [kpc], vR, vphi, vz [km/s], dE/|E|, dLz/|Lz|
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

    double R0 = 8.;
    double vel[3] = {30.,CircularVelocity(R0,model),20.};
    if(argc>4)
        for(int k=0; k<3; k++) vel[k] = atof(argv[2+k]);
    double q[3] = {R0,0.,0.}, p[3] = {vel[0],vel[1],vel[2]}, a[3], pot;

    const int steps = 20000;
    double t = 0., dt = 0.1*MWPOT_MYR;
    Force(t,q,a,&pot);
    double E0  = 0.5*NORM2(p)+pot;
    double Lz0 = q[0]*p[1]-q[1]*p[0];
    double dE_max = 0., dLz_max = 0.;

    char name[100];
    GetMilkyWayModelName(model,name);
    printf("# orbit in %s, dt = %g Myr\n",name,dt/MWPOT_MYR);
    printf("# t[Myr] R[kpc] z[kpc] vR[km/s] vphi[km/s] vz[km/s] dE/|E| dLz/|Lz|\n");
    for(int i=0; i<steps; i++){
        if(i%50==0){
            double R    = hypot(q[0],q[1]);
            double vR   = (q[0]*p[0]+q[1]*p[1])/R;
            double vphi = (q[0]*p[1]-q[1]*p[0])/R;
            double dE   = (0.5*NORM2(p)+pot-E0)/fabs(E0);
            double dLz  = (q[0]*p[1]-q[1]*p[0]-Lz0)/fabs(Lz0);
            dE_max  = MAX(dE_max,fabs(dE));
            dLz_max = MAX(dLz_max,fabs(dLz));
            printf("%8.2f %8.4f %8.4f %9.3f %9.3f %9.3f %10.3e %10.3e\n",t/MWPOT_MYR,
                   R,q[2],vR,vphi,p[2],dE,dLz);
        }
        t = MWPotIntegratorSymplectic4th(t,dt,q,p,a,&pot,Force);
    }
    printf("# max |dE/E| = %.2e, max |dLz/Lz| = %.2e\n",dE_max,dLz_max);
    return EXIT_SUCCESS;
}
