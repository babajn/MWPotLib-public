// Rotation curves of the Milky Way models and their bulge, disk and halo parts.
//
// usage: rotation_curve [ModelID]
//   without an argument every model is written, one block per model
// output: R [kpc], Vc, V_bulge, V_disk, V_halo [km/s]
// A component whose V^2 = -R*F_R is negative gives NaN: e.g. V_disk of Barros+2016 at
// R <= 1.5 kpc, whose gas disks have central holes (Vc^2 = sum of the V^2 still holds).
#include "config.h"
#include "MilkyWayPotentialLibrary.h"

static void InitializeModel(int model){
    if(model==MWModelBinneyLogarithmic)
        InitializeMilkyWayPotentialBinneyLogarithmic(220.,0.5,0.9);
    else
        InitializeMilkyWayPotential(model);
}

static void WriteRotationCurve(int model){
    char name[100];
    InitializeModel(model);
    GetMilkyWayModelName(model,name);
    printf("# model %d: %s\n",model,name);
    printf("# R[kpc] Vc[km/s] V_bulge[km/s] V_disk[km/s] V_halo[km/s]\n");
    for(int i=1; i<=60; i++){
        double R = 0.5*i;
        printf("%6.2f %9.3f %9.3f %9.3f %9.3f\n",R,
               CircularVelocity(R,model),CircularVelocityBulge(R,model),
               CircularVelocityDisk(R,model),CircularVelocityDarkHalo(R,model));
    }
    printf("\n\n");     // gnuplot: one data block per model ("index")
}

int main(int argc, char **argv){
    MPISetMyID(1);      // silence the model set-up messages of the root rank
    if(argc>1){
        WriteRotationCurve(atoi(argv[1]));
        return EXIT_SUCCESS;
    }
    for(int model=0; model<NumberOfMWModel; model++){
        if(model==MWModelBaba2018UserInput) continue;   // needs user-supplied parameters
        WriteRotationCurve(model);
    }
    return EXIT_SUCCESS;
}
