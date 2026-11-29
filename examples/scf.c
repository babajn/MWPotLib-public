// Compute SCF coefficients from weighted particles and compare the fields with
// the analytic Hernquist sphere and thin Kuzmin disk.
#include "config.h"
#include "MilkyWayPotentialLibrary.h"
#include <gsl/gsl_integration.h>

enum { RADIAL_NODES = 64, AZIMUTH_NODES = 32, PROFILE_POINTS = 24 };
static const double mass = 1.e10;

static void WriteHernquistSphere(const gsl_integration_glfixed_table *quadrature){
    // The Hernquist-Ostriker basis in this library has a scale of 10 kpc.
    const double scale = 10.;
    double masses[RADIAL_NODES], radii[RADIAL_NODES], phi[RADIAL_NODES], theta[RADIAL_NODES];
    for(int i=0; i<RADIAL_NODES; i++){
        double u, weight;
        gsl_integration_glfixed_point(0.,1.,i,&u,&weight,quadrature);
        // u = r/(r+a) and M(<r) = M*u^2, so dM = 2*M*u*du.
        radii[i] = scale*u/(1.-u);
        masses[i] = 2.*mass*u*weight;
        phi[i] = 0.;
        theta[i] = 0.5*PI;
    }

    // The monopole suffices for this sphere, so the particle angles drop out.
    InitializeMultipoleCoefficientsHernquistOstriker1992(0,0,0);
    CalcMultipoleCoefficientsHernquistOstriker1992(RADIAL_NODES,masses,radii,phi,theta);

    puts("# Hernquist-Ostriker sphere with M=1e10 Msun and a=10 kpc");
    puts("# rho in Msun/kpc^3, Phi in (km/s)^2, accelerations in (km/s)^2/kpc");
    puts("# r[kpc] rho_SCF rho_exact Phi_SCF Phi_exact a_r_SCF a_r_exact a_phi a_theta");
    for(int i=1; i<=PROFILE_POINTS; i++){
        double r = scale*0.125*i;
        double rho, pot, a_r, a_phi, a_theta;
        RhoPotAccHernquistOstriker1992(0.,r,0.,0.5*PI,&rho,&pot,&a_r,&a_phi,&a_theta);
        printf("%7.3f %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e\n",
               r,rho,RhoHernquist(r,mass,scale),pot,PotHernquist(r,mass,scale),
               a_r,ForceHernquist(r,mass,scale),a_phi,a_theta);
    }
    printf("\n\n");
}

static void WriteKuzminDisk(const gsl_integration_glfixed_table *quadrature){
    // The Aoki-Iye basis in this library has a scale of 1 kpc.
    const double scale = 1.;
    enum { PARTICLES = RADIAL_NODES*AZIMUTH_NODES };
    double masses[PARTICLES], radii[PARTICLES], phi[PARTICLES], z[PARTICLES];
    for(int i=0; i<RADIAL_NODES; i++){
        double u, weight;
        gsl_integration_glfixed_point(0.,1.,i,&u,&weight,quadrature);
        // The radial mass measure is uniform in u = a/sqrt(R^2+a^2).
        double radius = scale*sqrt(1.-u*u)/u;
        for(int j=0; j<AZIMUTH_NODES; j++){
            int k = i*AZIMUTH_NODES+j;
            masses[k] = mass*weight/AZIMUTH_NODES;
            radii[k] = radius;
            phi[k] = 2.*PI*j/AZIMUTH_NODES;
            z[k] = 0.;
        }
    }

    InitializeMultipoleCoefficientsAokiIye1978();
    CalcMultipoleCoefficientsAokiIye1978(PARTICLES,masses,radii,phi,z);

    puts("# Aoki-Iye thin Kuzmin disk with M=1e10 Msun and a=1 kpc at z=0");
    puts("# Sigma in Msun/kpc^2, Phi in (km/s)^2, accelerations in (km/s)^2/kpc");
    puts("# R[kpc] Sigma_SCF Sigma_exact Phi_SCF Phi_exact a_R_SCF a_R_exact a_phi a_z");
    for(int i=1; i<=PROFILE_POINTS; i++){
        double R = scale*0.125*i;
        double rho, pot, a_R, a_phi, a_z;
        RhoPotAccAokiIye1978(0.,R,0.3,0.,&rho,&pot,&a_R,&a_phi,&a_z);
        // The thin-disk API returns surface density divided by the basis scale.
        double surface_density = rho*scale;
        printf("%7.3f %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e\n",
               R,surface_density,Rho2DKuzminToomreDisk(R,mass,scale),pot,PotKuzminToomreDisk(R,0.,mass,scale),
               a_R,ForceRKuzminToomreDisk(R,0.,mass,scale),a_phi,a_z);
    }
}

int main(void){
    MPISetMyID(1);      // silence the model set-up messages of the root rank
    gsl_integration_glfixed_table *quadrature = gsl_integration_glfixed_table_alloc(RADIAL_NODES);
    if(!quadrature){
        fputs("Could not allocate the SCF quadrature table.\n",stderr);
        return EXIT_FAILURE;
    }
    WriteHernquistSphere(quadrature);
    WriteKuzminDisk(quadrature);
    gsl_integration_glfixed_table_free(quadrature);
    return EXIT_SUCCESS;
}
