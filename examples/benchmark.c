// Speed of the Milky Way models, bar models and spiral-arm models.
//
// usage: benchmark [seconds]     (minimum duration of one timing run; default 0.1 s)
//
// Each model uses the same fixed points, distributed uniformly in disk area
// for 0.1 <= R <= 20 kpc, across all azimuths and |z| <= 3 kpc. A Milky Way model is timed
// with GravitationalForcePotentialTotal(), which returns the Cartesian acceleration
// and the potential. A bar or spiral is timed alone with ForcesTotalSpiralBar(), the
// function that returns the perturbation potential and cylindrical acceleration.
// Each model is timed in REPEATS runs, and each run repeats the point set until
// it lasts the minimum duration. The output gives the median and fastest times per evaluation.
// Timings depend on the machine and the compiler flags (make uses -O3 by default).
#define _POSIX_C_SOURCE 199309L
#include "config.h"
#include "MilkyWayPotentialLibrary.h"
#include <errno.h>
#include <stdint.h>
#include <time.h>

enum { POINTS = 1024, REPEATS = 5 };

static double x[POINTS][3], R[POINTS], phi[POINTS], z[POINTS];
static double min_seconds = 0.1;

static double Now(void){
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC,&ts);
    return ts.tv_sec+1.e-9*ts.tv_nsec;
}

static void MakePoints(void){
    // Use the xor64 shifts and seed from George Marsaglia, Xorshift RNGs (2003),
    // section 3, https://doi.org/10.18637/jss.v008.i14, to generate reproducible points.
    uint64_t state = UINT64_C(88172645463325252);
    for(int i=0; i<POINTS; i++){
        double u[3];
        for(int k=0; k<3; k++){
            state ^= state<<13; state ^= state>>7; state ^= state<<17;
            u[k] = (state>>11)*(1./9007199254740992.);
        }
        R[i] = sqrt(SQ(0.1)+u[0]*(SQ(20.)-SQ(0.1)));
        phi[i] = 2.*PI*u[1];
        z[i] = 6.*u[2]-3.;
        x[i][0] = R[i]*cos(phi[i]);
        x[i][1] = R[i]*sin(phi[i]);
        x[i][2] = z[i];
    }
}

// what is being timed
static enum { Galaxy, Perturbation } kind;
static int galaxy_model;
static double eval_time;
static int *spiral_ids, *bar_ids;

// one pass over the point set; returns the sum of the potentials and counts non-finite results
static double Pass(int *nonfinite){
    double sum = 0.;
    for(int i=0; i<POINTS; i++){
        double pot, a[3];
        if(kind==Galaxy){
            GravitationalForcePotentialTotal(eval_time,x[i],a,&pot,galaxy_model);
        }else{
            ForcesTotalSpiralBar(eval_time,R[i],phi[i],z[i],spiral_ids,bar_ids,&pot,a,a+1,a+2);
        }
        if(!isfinite(pot) || !isfinite(a[0]) || !isfinite(a[1]) || !isfinite(a[2]))
            ++*nonfinite;
        else
            sum += pot;
    }
    return sum;
}

static int CompareDoubles(const void *a, const void *b){
    double d = *(const double *)a-*(const double *)b;
    return (d>0.)-(d<0.);
}

static void Report(const char *category, int id, const char *name, double init_seconds){
    int nonfinite = 0;
    double checksum = Pass(&nonfinite);   // warm-up, also the checksum
    double per_eval[REPEATS];
    long long evaluations = 0;
    for(int r=0; r<REPEATS; r++){
        int ignore = 0;
        long long passes = 0;
        double start = Now(), elapsed;
        do{
            Pass(&ignore);
            passes++;
            elapsed = Now()-start;
        }while(elapsed<min_seconds);
        per_eval[r] = elapsed/(passes*POINTS);
        evaluations += passes*POINTS;
    }
    qsort(per_eval,REPEATS,sizeof per_eval[0],CompareDoubles);
    printf("%-8s %3d %-32s %12.4f %12.4f %12.4f %12lld %8d %.10e\n",category,id,name,
           1.e3*init_seconds,1.e6*per_eval[REPEATS/2],1.e6*per_eval[0],evaluations,nonfinite,checksum);
    fflush(stdout);
}

static void Galaxies(void){
    static const struct { int id; const char *name; } models[] = {
        {MWModelFlynn1996,"Flynn1996"},
        {MWModelPouliasis2017ModelI,"Pouliasis2017ModelI"},
        {MWModelPouliasis2017ModelII,"Pouliasis2017ModelII"},
        {MWModelIrrgang2013ModelI,"Irrgang2013ModelI"},
        {MWModelIrrgang2013ModelII,"Irrgang2013ModelII"},
        {MWModelIrrgang2013ModelIII,"Irrgang2013ModelIII"},
        {MWModelBovy2015,"Bovy2015"},
        {MWModelWatkins2018,"Watkins2018"},
        {MWModelDierickxLoeb2017,"DierickxLoeb2017"},
        {MWModelBaba2018,"Baba2018"},
        {MWModelBaba2018LiveDisk,"Baba2018LiveDisk"},
        {MWModelBaba2018PureDisk,"Baba2018PureDisk"},
        {MWModelBaba2018LiveThinThickDisks,"Baba2018LiveThinThickDisks"},
        {MWModelBaba2018LiveThinThickDisksBulge,"Baba2018LiveThinThickDisksBulge"},
        {MWModelBarros2016,"Barros2016"},
        {MWModelWang2012,"Wang2012(with_Dwek_bar)"},
        {MWModelJilkova2012,"Jilkova2012"},
        {MWModelJohnston1995,"Johnston1995"},
        {MWModelBatsleer1994,"Batsleer1994"},
        {MWModelFamaey2003,"Famaey2003"},
        {MWModelAthanassoula1992,"Athanassoula1992"},
        {MWModelMaciejewski2000ModelII,"Maciejewski2000ModelII"},
        {MWModelBinneyLogarithmic,"BinneyLogarithmic"},
    };
    kind = Galaxy;
    eval_time = 0.;
    for(size_t k=0; k<sizeof models/sizeof models[0]; k++){
        double start = Now();
        if(models[k].id==MWModelBinneyLogarithmic)
            InitializeMilkyWayPotentialBinneyLogarithmic(220.,0.5,0.9);
        else
            InitializeMilkyWayPotential(models[k].id);
        double init = Now()-start;
        galaxy_model = models[k].id;
        Report("galaxy",models[k].id,models[k].name,init);
    }
}

static StructDehnen2000 Bar(int model){
    StructDehnen2000 b;
    memset(&b,0,sizeof b);
    b.BarModelID = model;
    b.mode = ConstWb;
    b.t0 = 0.;
    b.t1 = -1.;                 // full amplitude at all times
    b.te = 1.*MWPOT_GYR;
    b.Wb = 40.;
    b.phib = 25.*DegToRad;
    b.R0 = 8.;
    b.V0 = 220.;
    switch(model){
    case DehnenBarModel: case MonariBarModel:
        b.Rb = 3.5; b.Ab = 0.01*SQ(220.); break;
    case HuntBovyBarModel:
        b.Rb = 3.5; b.Ab = 0.01*SQ(220.); b.A4 = 0.005*SQ(220.); break;
    case LongMuraliBarModel:
        b.ab = 3.5; b.bb = 1.75; b.cb = 0.175; b.Mbar = 1.e10; break;
    case FerrersBarModel:
        b.ab = 3.5; b.bb = 1.4; b.cb = 1.; b.Mbar = 1.e10; break;
    case SormaniBarModel:
        b.Rb = 2.09; b.V0 = 239.; b.qb = 0.7; b.Ab = 0.02; break;
    case McGoughBarModel:       // McGough et al. (2020)
        b.ab = 2.8887; b.bb = 0.3513; b.qb = 0.9307; b.sigma2 = SQ(0.1865); b.Mbar = 1.e10; break;
    case WilliamsBarModel:
        b.Rb = 0.5; b.ab = 3.; b.qb = 0.9; b.V0 = 150.; break;
    case LogarithmicBarModel:
        b.Rb = 0.5; b.qy = 0.8; b.qz = 0.7; break;
    case WeggGerhardBarModel:
        b.ab = 0.7; b.qb = 0.5; b.rho0 = 1.e9; break;
    }
    return b;
}

static void Bars(int *bars){
    static const struct { int id; const char *name; } models[] = {
        {DehnenBarModel,"Dehnen2000"},
        {LongMuraliBarModel,"LongMurali1992"},
        {MonariBarModel,"Monari2016"},
        {HuntBovyBarModel,"HuntBovy2018"},
        {FerrersBarModel,"Ferrers(n=2)"},
        {SormaniBarModel,"Sormani2015"},
        {DwekBarModel,"Dwek1995(Wang2012)"},
        {McGoughBarModel,"McGough2020"},
        {WilliamsBarModel,"WilliamsEvans2017"},
        {LogarithmicBarModel,"Logarithmic"},
        {WeggGerhardBarModel,"WeggGerhard(multipole)"},
    };
    kind = Perturbation;
    eval_time = 0.5*MWPOT_GYR;
    for(size_t k=0; k<sizeof models/sizeof models[0]; k++){
        int model = models[k].id;
        double start;
        if(model==DwekBarModel){
            // Time reinitialization with Wang2012's cached density normalization.
            InitializeMilkyWayPotential(MWModelWang2012);
            StructWang2012 p;
            memset(&p,0,sizeof p);
            p.Mb = 2.e10; p.rs = 1.; p.x0 = 1.49; p.y0 = 0.58; p.z0 = 0.40; p.q2 = SQ(0.6);
            p.Wb = -60.; p.phib = -20.*DegToRad; p.te = 3.*MWPOT_GYR;
            start = Now();
            InitializeBarPotentialDwekWang(p);
        }else{
            const MWPotUnits native = MWPotUnitsNative();
            StructDehnen2000 b = Bar(model);
            if(model==WeggGerhardBarModel)
                ResetMultipoleExpansion();
            start = Now();
            if(InitializeBarPotentialInUnits(&native,0,b)!=0){
                fprintf(stderr,"benchmark: cannot initialize bar model %d\n",model);
                exit(EXIT_FAILURE);
            }
        }
        double init = Now()-start;
        bars[0] = model;
        Report("bar",model,models[k].name,init);
        bars[0] = NoBarModel;
    }
}

static StructCoxGomes2002 CoxGomez(int model, int mode){
    StructCoxGomes2002 s;
    memset(&s,0,sizeof s);
    s.SpiralModelID = model;
    s.mode = mode;
    s.MWModelID = MWModelBovy2015;     // used by the transient spiral
    s.m = 2;
    s.p = 12.*DegToRad;
    s.pi = 15.*DegToRad;
    s.Ws = 20.;
    s.Rs = 7.;
    s.R0 = 8.;
    s.phi0 = 0.3;
    s.hs = 0.3;
    s.rho0 = 0.03e9;
    s.t0 = 0.;
    s.t1 = 200.*MWPOT_MYR;
    s.te = 1000.*MWPOT_MYR;
    s.tpeak = 500.*MWPOT_MYR;
    s.t_lf = 100.*MWPOT_MYR;
    return s;
}

static void Spirals(int *spirals){
    kind = Perturbation;
    eval_time = 0.5*MWPOT_GYR;
    InitializeMilkyWayPotential(MWModelBovy2015);
    const struct { int id, mode; const char *name; } cox[] = {
        {CoxGomezSpiral,RigidSpiral,"CoxGomez2002"},
        {CosineSpiral,RigidSpiral,"Cosine"},
        {CoxGomezSpiral,TransientSpiral,"CoxGomez2002(transient)"},
    };
    for(size_t k=0; k<sizeof cox/sizeof cox[0]; k++){
        ResetSpiralModel();
        StructCoxGomes2002 s = CoxGomez(cox[k].id,cox[k].mode);
        double start = Now();
        InitializeSpiralPotentialCoxGomez2002(0,s);
        double init = Now()-start;
        spirals[0] = cox[k].id;
        Report("spiral",cox[k].id,cox[k].name,init);
    }

    // Table 1 of Junqueira et al. (2013); the pattern rotates clockwise
    ResetSpiralModel();
    StructJunqueira2013 j = {
        .m = 2, .p = 14.*DegToRad, .Ws = -23., .Rs = 2.5, .R0 = 8., .phi0 = 0.,
        .sigma = 4.7, .zeta0 = 600., .t1 = -1., .te = 0.
    };
    double start = Now();
    InitializeSpiralPotentialJunqueira2013(0,j);
    double init = Now()-start;
    spirals[0] = JunqueiraSpiral;
    Report("spiral",JunqueiraSpiral,"Junqueira2013",init);
    spirals[0] = NoSpiralModel;
}

int main(int argc, char **argv){
    bool valid_duration = argc<=2;
    if(argc==2){
        char *end;
        errno = 0;
        min_seconds = strtod(argv[1],&end);
        valid_duration = errno!=ERANGE && *end=='\0' && isfinite(min_seconds) && min_seconds>0.;
    }
    if(!valid_duration){
        fprintf(stderr,"usage: %s [seconds] (a finite positive duration)\n",argv[0]);
        return EXIT_FAILURE;
    }
    MPISetMyID(1);      // silence the root-rank diagnostics
    MakePoints();

    int spirals[GetNumberOfSpirals()], bars[GetNumberOfBars()];
    for(int i=0; i<GetNumberOfSpirals(); i++) spirals[i] = NoSpiralModel;
    for(int i=0; i<GetNumberOfBars(); i++) bars[i] = NoBarModel;
    spiral_ids = spirals;
    bar_ids = bars;

    printf("# Evaluation speed of the Milky Way, bar and spiral models\n");
    printf("# %d points with 0.1<=R<=20 kpc (uniform in area) and |z|<=3 kpc; "
           "%d timing runs of at least %g s each\n",POINTS,REPEATS,min_seconds);
    printf("# galaxy: GravitationalForcePotentialTotal(); bar, spiral: ForcesTotalSpiralBar() "
           "with that perturbation only\n");
    printf("# MWModelBaba2018UserInput is excluded because it requires user-specified parameters.\n");
    printf("# init_ms: initialization time; eval_us: time per evaluation of the potential "
           "and the three acceleration components\n");
    printf("# Dwek bar init_ms is reinitialization with Wang2012's cached density normalization.\n");
    printf("# category id name init_ms eval_us_median eval_us_min evaluations nonfinite checksum\n");
    Galaxies();
    Bars(bars);
    Spirals(spirals);
    return 0;
}
