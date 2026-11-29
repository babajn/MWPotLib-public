// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

#include "config.h"
#include <float.h>
#include <limits.h>
#include <gsl/gsl_integration.h>
#include <gsl/gsl_poly.h>
#include <gsl/gsl_sf_ellint.h>
#include <gsl/gsl_sf_gegenbauer.h>
#include <gsl/gsl_sf_legendre.h>
#include <gsl/gsl_sf_gamma.h>
#include "SpecialFunctions.h"
#include "MilkyWayPotential.h"
#include "MilkyWayPotentialInternal.h"
#include "BarPotential.h"
#include "MultipoleExpansion.h"


static bool flag_first = true;
#define BAR_NUMB    (2)
//#define BAR_NUMB    (1)

#define BAR_DAMPING_FRACTION    (0.30)
static double f_bar_damp = 0.e0;

static StructDehnen2000 BarParam[BAR_NUMB];
    
static const double dTime = 2.5e-2*MWPOT_MYR;   // time step of the position-angle table
static int nTimeBin[BAR_NUMB];                      // table length of each bar
typedef struct StructureVariableBar_tag{
    double t;   // time
    double Wb;  // pattern speed
    double PA;  // position angle
    double Amp; // amplitude
}StructVariableBar;
static StructVariableBar *VariableBar[BAR_NUMB];

static void SetSormaniBarK(const int BarIndex);
static void SetFerrersInteriorWeights(const int BarIndex);
static void SetMcGoughNormalization(int index);
static void SetWilliamsEvansNormalization(int index);

int GetNumberOfBars(void){
    return BAR_NUMB;
}

static bool ScaleBarFields(double scale, double *const fields[]){
    if(!(scale>0.) || !isfinite(scale))
        return false;
    for(size_t i=0; fields[i]; i++){
        double original = *fields[i];
        double converted = original*scale;
        if(!isfinite(converted) || (original!=0. && converted==0.))
            return false;
        *fields[i] = converted;
    }
    return true;
}

static const char *ExponentialBarRotationError(double te, double t1, double tdown){
    if(!isfinite(tdown) || tdown<=0.)
        return "tdown must be positive and finite for exponential slowdown";
    if(!isfinite(te) || !isfinite(t1) || te<=t1)
        return "te and t1 must be finite and te must exceed t1 for exponential slowdown";
    return NULL;
}

static const char *LinearBarRotationError(int mode, double te){
    if(mode==LinearDownWb && te==0.)
        return "te must be nonzero for linear slowdown";
    return NULL;
}

static bool ValidBarRotation(int mode, double te, double t1, double tdown, double Wb, double dWb, double phib){
    if(mode<ConstWb || mode>PeriodicWb || !isfinite(phib) || !isfinite(dWb))
        return false;
    if(mode==ConstWb)
        return isfinite(phib-Wb*te);

    // The existing variable-speed initializer stores the time table length in int.
    double bins = 1.+(te+5.*MWPOT_MYR)/dTime;
    if(!(bins>=1. && bins<=INT_MAX) || LinearBarRotationError(mode,te))
        return false;
    return mode!=ExpDownWb || ExponentialBarRotationError(te,t1,tdown)==NULL;
}

static const char *BarGrowthParameterError(const StructDehnen2000 *bar){
    if(!isfinite(bar->t0) || !isfinite(bar->t1))
        return "t0 and t1 must be finite";
    if(bar->t1>=0. && bar->t1<bar->t0)
        return "t0 must not exceed t1 when growth is enabled";
    return NULL;
}

static const char *McGoughParameterError(const StructDehnen2000 *bar){
    if(!isfinite(bar->ab) || bar->ab<=0.)
        return "ab must be positive and finite";
    if(!isfinite(bar->sigma2) || bar->sigma2<=0. || !isfinite(bar->qb) || bar->qb<=0. ||
       !isfinite(bar->bb) || bar->bb<=0.)
        return "sigma2, qb and bb must be positive and finite";
    const char *growth_error = BarGrowthParameterError(bar);
    if(growth_error) return growth_error;
    return bar->mode==ExpDownWb ? ExponentialBarRotationError(bar->te,bar->t1,bar->tdown) : NULL;
}

static const char *WilliamsEvansParameterError(const StructDehnen2000 *bar){
    if(!isfinite(bar->ab) || bar->ab<=0.)
        return "ab must be positive and finite";
    if(!isfinite(bar->Rb) || bar->Rb<=0.)
        return "Rb must be positive and finite";
    // Williams & Evans (2017), Section 2.1: the density must be positive everywhere.
    if(!isfinite(bar->qb) || bar->qb<=sqrt(0.5))
        return "qb must be finite and greater than 1/sqrt(2)";
    if(!isfinite(bar->V0))
        return "V0 must be finite";
    if(!isfinite(bar->Wb))
        return "Wb must be finite";
    if(!isfinite(bar->tdamp))
        return "tdamp must be finite";
    if(!isfinite(bar->tbpx))
        return "tbpx must be finite";
    const char *growth_error = BarGrowthParameterError(bar);
    if(growth_error) return growth_error;
    const char *rotation_error = LinearBarRotationError(bar->mode,bar->te);
    if(rotation_error) return rotation_error;
    return bar->mode==ExpDownWb ? ExponentialBarRotationError(bar->te,bar->t1,bar->tdown) : NULL;
}

static const char *DwekWangShapeError(const StructWang2012 *bar){
    if(!isfinite(bar->rs) || bar->rs<=0. || !isfinite(bar->x0) || bar->x0<=0. ||
       !isfinite(bar->y0) || bar->y0<=0. || !isfinite(bar->z0) || bar->z0<=0.)
        return "rs, x0, y0 and z0 must be positive and finite";
    if(!isfinite(bar->q2) || bar->q2<=0.)
        return "q2 must be positive and finite";

    // Bound the basis scale relative to both components of the density.
    // See docs/models.md for the comparison with the directly integrated field.
    double nucleus_radius = bar->z0/sqrt(bar->q2);
    double extent = fmax(fmax(bar->x0,bar->y0),fmax(bar->z0,nucleus_radius));
    if(bar->rs<0.5*extent || bar->rs>1.5*extent)
        return "rs must be between 0.5 and 1.5 times the largest Dwek density scale";
    return NULL;
}

int InitializeBarPotentialInUnits(const MWPotUnits *units, int BarIndex, StructDehnen2000 input){
    if(!MWPotUnitsAreValid(units) || BarIndex<0 || BarIndex>=BAR_NUMB)
        return EXIT_FAILURE;
    if(input.BarModelID==McGoughBarModel && McGoughParameterError(&input))
        return EXIT_FAILURE;
    double length = units->length_kpc;
    double velocity = units->velocity_kms;
    double time = units->time_myr*MWPOT_MYR;
    double mass = units->mass_msun;
    if(!ScaleBarFields(time,(double *[]){&input.t0,&input.t1,&input.te,&input.tdown,&input.tbpx,&input.tdamp,NULL}) ||
       !ScaleBarFields(velocity/length,(double *[]){&input.Wb,&input.Wbf,NULL}) ||
       !ValidBarRotation(input.mode,input.te,input.t1,input.tdown,input.Wb,input.dWb,input.phib))
        return EXIT_FAILURE;

    void (*initialize)(int, StructDehnen2000);
    switch(input.BarModelID){
        case DehnenBarModel:
        case MonariBarModel:
        case HuntBovyBarModel:
            if(!ScaleBarFields(length,(double *[]){&input.Rb,NULL}) ||
               !ScaleBarFields(SQ(velocity),(double *[]){&input.Ab,NULL}))
                return EXIT_FAILURE;
            if(input.BarModelID==DehnenBarModel)
                initialize = InitializeBarPotentialDehnen;
            else if(input.BarModelID==MonariBarModel)
                initialize = InitializeBarPotentialMonari2016;
            else{
                if(!ScaleBarFields(length,(double *[]){&input.R0,NULL}) ||
                   !ScaleBarFields(SQ(velocity),(double *[]){&input.A4,NULL}))
                    return EXIT_FAILURE;
                initialize = InitializeBarPotentialHuntBovy2018;
            }
            break;
        case LongMuraliBarModel:
        case FerrersBarModel:
            if(!ScaleBarFields(length,(double *[]){&input.ab,&input.bb,&input.cb,NULL}) ||
               !ScaleBarFields(mass,(double *[]){&input.Mbar,NULL}))
                return EXIT_FAILURE;
            if(input.BarModelID==LongMuraliBarModel){
                if(input.ab<=0. || input.bb<0. || input.cb<=0. || input.Mbar<0.)
                    return EXIT_FAILURE;
                initialize = InitializeBarPotentialLongMurali;
            }else{
                if(input.ab==input.bb || input.bb==input.cb || input.ab==input.cb)
                    return EXIT_FAILURE;
                initialize = InitializeBarPotentialFerrers;
            }
            break;
        case SormaniBarModel:
            // Ab is the dimensionless strength in the Sormani-Binney normalization.
            if(!ScaleBarFields(length,(double *[]){&input.Rb,&input.R0,NULL}) ||
               !ScaleBarFields(velocity,(double *[]){&input.V0,NULL}) || !isfinite(input.Ab) || !isfinite(input.qb))
                return EXIT_FAILURE;
            initialize = InitializeBarPotentialSormani2015;
            break;
        case WeggGerhardBarModel:
            if(BarIndex!=0 || !ScaleBarFields(length,(double *[]){&input.ab,NULL}) ||
               !ScaleBarFields(((mass/length)/length)/length,(double *[]){&input.rho0,NULL}) ||
               !isfinite(input.qb))
                return EXIT_FAILURE;
            initialize = InitializeBarPotentialWeggGerhard;
            break;
        case McGoughBarModel:
            if(!ScaleBarFields(length,(double *[]){&input.Rb,&input.ab,&input.bb,NULL}) ||
               !ScaleBarFields(SQ(length),(double *[]){&input.sigma2,NULL}) ||
               !ScaleBarFields(mass,(double *[]){&input.Mbar,NULL}))
                return EXIT_FAILURE;
            initialize = InitializeBarPotentialMcGough;
            break;
        case WilliamsBarModel:
            if(!ScaleBarFields(length,(double *[]){&input.Rb,&input.ab,NULL}) ||
               !ScaleBarFields(velocity,(double *[]){&input.V0,NULL}) || WilliamsEvansParameterError(&input))
                return EXIT_FAILURE;
            initialize = InitializeBarPotentialWilliamsEvans;
            break;
        case LogarithmicBarModel:
            if(!ScaleBarFields(length,(double *[]){&input.Rb,NULL}) ||
               !ScaleBarFields(velocity,(double *[]){&input.V0,NULL}) || !isfinite(input.qy) || !isfinite(input.qz))
                return EXIT_FAILURE;
            initialize = InitializeBarPotentialBinneyLogarithmic;
            break;
        default:
            return EXIT_FAILURE;
    }

    initialize(BarIndex,input);
    return EXIT_SUCCESS;
}

int InitializeBarPotentialDwekWangInUnits(const MWPotUnits *units, StructWang2012 input){
    if(!MWPotUnitsAreValid(units))
        return EXIT_FAILURE;
    double length = units->length_kpc;
    double velocity = units->velocity_kms;
    double time = units->time_myr*MWPOT_MYR;
    double mass = units->mass_msun;
    // The Dwek initializer reads only the bar fields of StructWang2012.
    if(!ScaleBarFields(length,(double *[]){&input.rs,&input.x0,&input.y0,&input.z0,NULL}) ||
       !ScaleBarFields(mass,(double *[]){&input.Mb,NULL}) ||
       !ScaleBarFields(velocity/length,(double *[]){&input.Wb,&input.Wbf,NULL}) ||
       !ScaleBarFields(time,(double *[]){&input.te,&input.tdown,NULL}) || DwekWangShapeError(&input) ||
       !ValidBarRotation(input.mode,input.te,MWPOT_GYR,input.tdown,input.Wb,input.dWb,input.phib))
        return EXIT_FAILURE;
    InitializeBarPotentialDwekWang(input);
    return EXIT_SUCCESS;
}

void GetBarModelName(int ModelID, char *fname){
    if(ModelID==NoBarModel)
        sprintf(fname,"No Bar");
    else if(ModelID==DehnenBarModel)
        sprintf(fname,"Dehnen's 2D");
    else if(ModelID==MonariBarModel)
        sprintf(fname,"Monari's 3D");
    else if(ModelID==HuntBovyBarModel)
        sprintf(fname,"Hunt-Bovy's 3D");
    else if(ModelID==LongMuraliBarModel)
        sprintf(fname,"Long-Murali's 3D");
    else if(ModelID==FerrersBarModel)
        sprintf(fname,"Ferrers' 3D");
    else if(ModelID==DwekBarModel)
        sprintf(fname,"Dwek's 3D");
    else if(ModelID==SormaniBarModel)
        sprintf(fname,"Binney's 3D");
    else if(ModelID==McGoughBarModel)
        sprintf(fname,"McGouch+2020 3D");
    else if(ModelID==WilliamsBarModel)
        sprintf(fname,"Williams-Evans'3D");
    else if(ModelID==LogarithmicBarModel)
        sprintf(fname,"Logarithmic 3D");
    else if(ModelID==WeggGerhardBarModel)
        sprintf(fname,"WeggGerhard 3D");
    else{
        fprintf(stderr,"Bar Model Error\n");
        fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        exit(1);
    }
    return ; 
}

int GetBarModelID(const int BarIndex){
    return BarParam[BarIndex].BarModelID;
}

int GetBarWbModelID(const int BarIndex){
    return BarParam[BarIndex].mode;
}

void PrintBarModelID(void){
    char name[100];
    for(int ib=0;ib<BAR_NUMB;ib++){
        GetBarModelName(GetBarModelID(ib),name);
        fprintf(stderr,"%d: ModelID = %d (%s) mode = %d\n",ib,GetBarModelID(ib),name,GetBarWbModelID(ib));
    }
    return ;
}

void PrintAllBarModels(void){
    fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
    char name[100];
    for(int i=0;i<NymberOfBarModel;i++){
        GetBarModelName(i,name);
        fprintf(stderr," BarID = %d: ModelName = %s\n",i,name);
    }
    fprintf(stderr,"\n");
    return ;
}

static double Tper = 0.2*MWPOT_GYR;
static void BuildBarPositionTable(const int BarIndex, double te){
    const int mode = BarParam[BarIndex].mode;
    if(mode==ConstWb) return;

    int nbin = 1+(te+5.*MWPOT_MYR)/dTime;
    StructVariableBar *table = NULL;
    if(mode!=ExpDownWb){
        // Each bar that uses numerical integration keeps its own table.
        table = realloc(VariableBar[BarIndex],nbin*sizeof(StructVariableBar));
        if(table==NULL){
            fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
            fprintf(stderr,"ERROR: cannot allocate %d time bins\n",nbin);
            exit(1);
        }
        VariableBar[BarIndex] = table;
        nTimeBin[BarIndex] = nbin;

        table[0].t = 0.;
        table[0].Wb = BarPatternSpeed(BarIndex,0.);
        table[0].PA = BarParam[BarIndex].phib;
        for(int it=1; it<nbin; it++){
            double t = it*dTime;
            table[it].t = t;
            table[it].Wb = BarPatternSpeed(BarIndex,t);
            table[it].PA = table[it-1].PA + 0.5*dTime*(table[it-1].Wb+table[it].Wb);
        }
    }

    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr," bar %d: dTime = %f nTimeBin = %d\n",BarIndex,dTime/MWPOT_MYR,nbin);
        char fname[100];
        sprintf(fname,"VariableBar%02d.dat",BarIndex);
        FILE *out = fopen(fname,"w");
        if(out!=NULL){
            for(int it=0; it<nbin; it++){
                double t = table ? table[it].t : it*dTime;
                double speed = table ? table[it].Wb : BarPatternSpeed(BarIndex,t);
                double angle = table ? table[it].PA : BarPositionAngle(BarIndex,t,0.);
                fprintf(out,"%d %f %f %f \n",it,t/MWPOT_MYR,speed/(MWPOT_KMS/MWPOT_KPC),angle*RadToDeg);
            }
            fclose(out);
        }
    }
}

void InitializeVariableBarModel(const int BarIndex, double te){
    BuildBarPositionTable(BarIndex,te);
    if(BarIndex==0)
        RefreshSpiralCircularVelocityTables(MWModelWang2012);
}

static double ExponentialBarPatternSpeed(const StructDehnen2000 *bar, double t, bool derivative){
    const double change = bar->Wb-bar->Wbf;
    if(t<bar->t1 || change==0.) return derivative ? 0. : bar->Wbf;

    // At t1 use the right-hand derivative. expm1 preserves a short interval.
    const double exponent = -(t-bar->t1)/bar->tdown;
    const double denominator = -expm1(-(bar->te-bar->t1)/bar->tdown);
    if(derivative)
        return (change/(bar->tdown*denominator))*exp(exponent);
    return bar->Wbf-change*(expm1(exponent)/denominator);
}

static double ExponentialBarAngleChange(const StructDehnen2000 *bar, double from, double to){
    const double change = bar->Wb-bar->Wbf;
    const double t1 = bar->t1;
    if(change==0. || (from<=t1 && to<=t1))
        return bar->Wbf*(to-from);

    // Integrate any part before t1 at constant speed, in either time direction.
    double early_angle = 0.;
    if(from<t1){
        early_angle = bar->Wbf*(t1-from);
        from = t1;
    }else if(to<t1){
        early_angle = bar->Wbf*(to-t1);
        to = t1;
    }

    const double dt = to-from;
    if(dt==0.) return early_angle;
    const double speed = from==bar->te ? bar->Wb : ExponentialBarPatternSpeed(bar,from,false);

    // Integrate relative to the speed at 'from'. Factor out the larger
    // endpoint exponential to avoid evaluating exp(|x|) over the interval.
    const double x = dt/bar->tdown;
    double endpoint = from;
    double correction;
    if(fabs(x)<1.e-2){
        // Series for 1 - (1 - exp(-x))/x.
        correction = x*(0.5+x*(-1./6.+x*(1./24.+x*(-1./120.+x*(1./720.-x/5040.)))));
    }else if(x>0.){
        correction = 1.+expm1(-x)/x;
    }else{
        endpoint = to;
        correction = exp(x)-expm1(x)/x;
    }

    const double duration = (bar->te-bar->t1)/bar->tdown;
    // Cancel the growing part of a negative normalization before exp().
    const double ratio = duration<0. ? exp(-(endpoint-bar->te)/bar->tdown)/expm1(duration) :
                                      exp(-(endpoint-bar->t1)/bar->tdown)/(-expm1(-duration));
    return early_angle+dt*(speed+change*(correction*ratio));
}

double BarPatternSpeed(const int BarIndex, double t){
#if 0
    return BarParam.Wb;
#else
    if(BarParam[BarIndex].mode==ConstWb){
        return BarParam[BarIndex].Wb;
    }else if(BarParam[BarIndex].mode==LinearDownWb){
        return BarParam[BarIndex].Wb*(1. + BarParam[BarIndex].dWb - BarParam[BarIndex].dWb*t/BarParam[BarIndex].te);
    }else if(BarParam[BarIndex].mode==ExpDownWb){
        return ExponentialBarPatternSpeed(&BarParam[BarIndex],t,false);
    }else if(BarParam[BarIndex].mode==PeriodicWb){
        return BarParam[BarIndex].Wb*(1. + BarParam[BarIndex].dWb*sin(2.*PI*(t-BarParam[BarIndex].te)/Tper));
    }else{
        fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        exit(1);
    }
#endif
}
double dBarPatternSpeed(const int BarIndex, double t){
    if(BarParam[BarIndex].mode==ConstWb){
        return 0.e0;
    }else if(BarParam[BarIndex].mode==LinearDownWb){
        return -BarParam[BarIndex].dWb*BarParam[BarIndex].Wb/BarParam[BarIndex].te;
    }else if(BarParam[BarIndex].mode==ExpDownWb){
        return ExponentialBarPatternSpeed(&BarParam[BarIndex],t,true);
    }else if(BarParam[BarIndex].mode==PeriodicWb){
        return BarParam[BarIndex].dWb*BarParam[BarIndex].Wb*(2*PI/Tper)*cos(2.*PI*(t-BarParam[BarIndex].te)/Tper);
    }else{
        fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        exit(1);
    }
}

double BarPositionAngleFinal(const int BarIndex){
    return BarParam[BarIndex].phib0;
}
double BarPositionAngle(const int BarIndex, double t, double R){
    const StructDehnen2000 *bar = &BarParam[BarIndex];
    if(bar->mode==ConstWb){
        return bar->phib + bar->Wb*t;
    }else if(bar->mode==ExpDownWb){
        return bar->phib + ExponentialBarAngleChange(bar,bar->te,t);
    }else{
        const StructVariableBar *table = VariableBar[BarIndex];
        const int last = nTimeBin[BarIndex]-1;
        const double bin = t/dTime;
        if(table && t>=0. && bin<last){
            int it = (int)bin;
            double tau_l = table[it  ].t;
            double tau_u = table[it+1].t;
            double phi_l = table[it  ].PA;
            double phi_u = table[it+1].PA;
            return phi_l + (t-tau_l)*(phi_u-phi_l)/(tau_u-tau_l);
        }
        if(table && last>=0 && isfinite(t)){
            // Integrate the pattern speed from the nearest endpoint to keep the angle continuous.
            const StructVariableBar *edge = &table[t<0. ? 0 : last];
            double dt = t-edge->t;
            if(bar->mode==LinearDownWb){
                double slope = dBarPatternSpeed(BarIndex,edge->t);
                return edge->PA + dt*(edge->Wb+0.5*slope*dt);
            }
            if(bar->mode==PeriodicWb){
                // Use the sine product for the cosine difference to avoid cancellation near the edge.
                double edge_phase = 2.*PI*(remainder(edge->t-bar->te,Tper)/Tper);
                double half_phase = PI*(remainder(dt,Tper)/Tper);
                double oscillation = (bar->dWb*Tper/PI)*sin(edge_phase+half_phase)*sin(half_phase);
                return edge->PA + bar->Wb*(dt+oscillation);
            }
        }
        fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr,"bar %d: t = %f -> bin = %g but nTimeBin = %d dTime = %f\n",
                BarIndex,t/MWPOT_MYR,bin,nTimeBin[BarIndex],dTime/MWPOT_MYR);
        exit(1);
    }
}
double CalcCurrentBarPositionAngle(const int BarIndex, double tnow, double dt){
    if(BarParam[BarIndex].mode==ExpDownWb)
        return BarPositionAngle(BarIndex,tnow,0.);
    double ti  = 0.e0;
    double phi = (BarPatternSpeed(BarIndex,0)+BarPatternSpeed(BarIndex,tnow))/2.;
    do{
       phi += BarPatternSpeed(BarIndex,ti);
       ti  += dt;
    }while(ti<tnow-dt);
    return BarParam[BarIndex].phib + phi*dt;
}
double CalcInitialBarPositionAngle(const int BarIndex, double tend, double dt){
    if(BarParam[BarIndex].mode==ExpDownWb)
        return ExponentialBarAngleChange(&BarParam[BarIndex],tend,0.);
    double ti  = tend;
    double phi = (BarPatternSpeed(BarIndex,0)+BarPatternSpeed(BarIndex,tend))/2.;
    do{
       phi -= BarPatternSpeed(BarIndex,ti);
       ti  -= dt;
    }while(ti>0.);
    return phi*dt;
}

static void SetBarPositionAngle(const int BarIndex, double angle_at_te, double dt){
    StructDehnen2000 *bar = &BarParam[BarIndex];
    if(bar->mode==ConstWb){
        bar->phib = angle_at_te-bar->Wb*bar->te;
        return;
    }
    bar->phib = angle_at_te;
    if(bar->mode!=ExpDownWb)
        bar->phib += CalcInitialBarPositionAngle(BarIndex,bar->te,dt);
    BuildBarPositionTable(BarIndex,bar->te);
}

static void InitializeBarPositionAngle(const int BarIndex, double angle_at_te, double dt){
    SetBarPositionAngle(BarIndex,angle_at_te,dt);
    // Wang2012 evaluates its Dwek expansion at the phase of slot 0.
    if(BarIndex==0)
        RefreshSpiralCircularVelocityTables(MWModelWang2012);
}

double BarPhase(const int BarIndex, double t, double phi){
    double phib = BarPositionAngle(BarIndex,t,0.);
    return 2.0*(phi-phib);
}

static void UnsupportedBarModel(const char *function, int BarModelID){
    fprintf(stderr,"#%s(): ERROR: bar model %d is not implemented here\n",function,BarModelID);
    exit(1);
}

double DensityBar(const int BarIndex, double t, double R, double phi, double z, int BarModelID){
    if(BarModelID==NoBarModel)          return 0.e0;
    if(BarModelID==DehnenBarModel)      return 0.e0;
    if(BarModelID==MonariBarModel)      return 0.e0;
    if(BarModelID==HuntBovyBarModel)    return 0.e0;
    if(BarModelID==LongMuraliBarModel)  return 0.e0;
    if(BarModelID==FerrersBarModel){
        double gamm = phi - BarPositionAngle(BarIndex,t,0.);
        double x_b  = R*cos(gamm);
        double y_b  = R*sin(gamm);
        return RhoFerrersBar(BarIndex,t,x_b,y_b,z);
    }
    if(BarModelID==WeggGerhardBarModel) return RhoWeggGerhardBar(BarIndex,t,R,phi,z);
    if(BarModelID==SormaniBarModel)     return RhoSormaniBar(BarIndex,t,R,phi,z);
    if(BarModelID==McGoughBarModel){
        return RhoMcGoughBar(BarIndex,t,R,phi,z);
    }
    if(BarModelID==WilliamsBarModel){
        return RhoWilliamsEvansBar(BarIndex,t,R,phi,z);
    }
    if(BarModelID==LogarithmicBarModel)
        return RhoBinneyLogarithmicBar(BarIndex,t,R,phi,z);
    if(BarModelID==DwekBarModel)        return RhoDwekWangBar(t,R,phi,z);
    UnsupportedBarModel(__func__,BarModelID);
    return 0.e0;
}

double dPotBardR(const int BarIndex, double t, double R, double z, int BarModelID){
    if(BarModelID==SormaniBarModel)     return dPotSormaniBardR(BarIndex,t,R,z);
    else{
        fprintf(stderr,"#%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        exit(1);
    }
}

double PotBar(const int BarIndex, double t, double R, double phi, double z, int BarModelID){
    if(BarModelID==NoBarModel)          return 0.e0;
    if(BarModelID==DehnenBarModel)      return PotDehnenBar(BarIndex,t,R,phi);
    if(BarModelID==MonariBarModel)      return PotMonari2016Bar(BarIndex,t,R,phi,z);
    if(BarModelID==HuntBovyBarModel)    return PotHuntBovy2018Bar(BarIndex,t,R,phi,z);
    if(BarModelID==LongMuraliBarModel)  return PotLongMuraliBar(BarIndex,t,R,phi,z);
    if(BarModelID==FerrersBarModel){
        double gamm = phi - BarPositionAngle(BarIndex,t,0.);
        double x_b  = R*cos(gamm);
        double y_b  = R*sin(gamm);
        double lamb = CalcCoefficientsForFerrersBar(BarIndex,t,x_b,y_b,z);
        return PotFerrersBar(BarIndex,t,x_b,y_b,z);
    }
    if(BarModelID==WeggGerhardBarModel){
        double pot, rho, aR, aA, aZ;
        RhoPotAccWeggGerhardBar(BarIndex,t,R,phi,z,&rho,&pot,&aR,&aA,&aZ);
        return pot;
    }
    if(BarModelID==SormaniBarModel)     return PotSormaniBar(BarIndex,t,R,phi,z);
    if(BarModelID==DwekBarModel  )      return PotDwekWangBar(t,R,phi,z);
    if(BarModelID==McGoughBarModel){
        return PotMcGoughBar(BarIndex,t,R,phi,z);
    }
    if(BarModelID==WilliamsBarModel){
        return PotWilliamsEvansBar(BarIndex,t,R,phi,z);

    }
    if(BarModelID==LogarithmicBarModel)
        return PotBinneyLogarithmicBar(BarIndex,t,R,phi,z);
    UnsupportedBarModel(__func__,BarModelID);
    return 0.e0;
}

double ForceBarR(const int BarIndex, double t, double R, double phi, double z, int BarModelID){
    if(BarModelID==NoBarModel)          return 0.e0;
    if(BarModelID==DehnenBarModel)      return ForceRDehnenBar(BarIndex,t,R,phi);
    if(BarModelID==MonariBarModel)      return ForceRMonariBar(BarIndex,t,R,phi,z);
    if(BarModelID==HuntBovyBarModel)    return ForceRHuntBovy2018Bar(BarIndex,t,R,phi,z);
    if(BarModelID==LongMuraliBarModel)  return ForceRLongMuraliBar(BarIndex,t,R,phi,z);
    if(BarModelID==FerrersBarModel)     return ForceRFerrersBar(BarIndex,t,R,phi,z);
    if(BarModelID==WeggGerhardBarModel){
        double pot, rho, aR, aA, aZ;
        RhoPotAccWeggGerhardBar(BarIndex,t,R,phi,z,&rho,&pot,&aR,&aA,&aZ);
        return aR;
    }
    if(BarModelID==SormaniBarModel)     return ForceRSormaniBar(BarIndex,t,R,phi,z);
    if(BarModelID==DwekBarModel  )      return ForceRDwekWangBar(t,R,phi,z);
    if(BarModelID==McGoughBarModel)     return ForceRMcGoughBar(BarIndex,t,R,phi,z);
    if(BarModelID==WilliamsBarModel)    return ForceRWilliamsEvansBar(BarIndex,t,R,phi,z);
    if(BarModelID==LogarithmicBarModel) return ForceRBinneyLogarithmicBar(BarIndex,t,R,phi,z);
    UnsupportedBarModel(__func__,BarModelID);
    return 0.e0;
}

double ForceBarA(const int BarIndex, double t, double R, double phi, double z, int BarModelID){
    if(BarModelID==NoBarModel)          return 0.e0;
    if(BarModelID==DehnenBarModel)      return ForceADehnenBar(BarIndex,t,R,phi);
    if(BarModelID==MonariBarModel)      return ForceAMonariBar(BarIndex,t,R,phi,z);
    if(BarModelID==HuntBovyBarModel)    return ForceAHuntBovy2018Bar(BarIndex,t,R,phi,z);
    if(BarModelID==LongMuraliBarModel)  return ForceALongMuraliBar(BarIndex,t,R,phi,z);
    if(BarModelID==FerrersBarModel)     return ForceAFerrersBar(BarIndex,t,R,phi,z);
    if(BarModelID==WeggGerhardBarModel){
        double pot, rho, aR, aA, aZ;
        RhoPotAccWeggGerhardBar(BarIndex,t,R,phi,z,&rho,&pot,&aR,&aA,&aZ);
        return aA;
    }
    if(BarModelID==SormaniBarModel)     return ForceASormaniBar(BarIndex,t,R,phi,z);
    if(BarModelID==DwekBarModel  )      return ForceADwekWangBar(t,R,phi,z);
    if(BarModelID==McGoughBarModel)     return ForceAMcGoughBar(BarIndex,t,R,phi,z);
    if(BarModelID==WilliamsBarModel)    return ForceAWilliamsEvansBar(BarIndex,t,R,phi,z);
    if(BarModelID==LogarithmicBarModel) return ForceABinneyLogarithmicBar(BarIndex,t,R,phi,z);
    UnsupportedBarModel(__func__,BarModelID);
    return 0.e0;
}

double ForceBarZ(const int BarIndex, double t, double R, double phi, double z, int BarModelID){
    if(BarModelID==NoBarModel)          return 0.e0;
    if(BarModelID==DehnenBarModel)      return 0.e0; //ForceZDehnenBar(t,R,phi);
    if(BarModelID==MonariBarModel)      return ForceZMonariBar(BarIndex,t,R,phi,z);
    if(BarModelID==HuntBovyBarModel)    return ForceZHuntBovy2018Bar(BarIndex,t,R,phi,z);
    if(BarModelID==LongMuraliBarModel)  return ForceZLongMuraliBar(BarIndex,t,R,phi,z);
    if(BarModelID==FerrersBarModel){
        double gamm = phi - BarPositionAngle(BarIndex,t,0.);
        double x_b  = R*cos(gamm);
        double y_b  = R*sin(gamm);
        double lamb = CalcCoefficientsForFerrersBar(BarIndex,t,x_b,y_b,z);
        return ForceZFerrersBar(BarIndex,t,x_b,y_b,z);
    }
    if(BarModelID==WeggGerhardBarModel){
        double pot, rho, aR, aA, aZ;
        RhoPotAccWeggGerhardBar(BarIndex,t,R,phi,z,&rho,&pot,&aR,&aA,&aZ);
        return aZ;
    }
    if(BarModelID==SormaniBarModel)     return ForceZSormaniBar(BarIndex,t,R,phi,z);
    if(BarModelID==DwekBarModel  )      return ForceZDwekWangBar(t,R,phi,z);
    if(BarModelID==McGoughBarModel)     return ForceZMcGoughBar(BarIndex,t,R,phi,z);
    if(BarModelID==WilliamsBarModel)    return ForceZWilliamsEvansBar(BarIndex,t,R,phi,z);
    if(BarModelID==LogarithmicBarModel) return ForceZBinneyLogarithmicBar(BarIndex,t,R,phi,z);
    UnsupportedBarModel(__func__,BarModelID);
    return 0.e0;
}

double TorqueBar(const int BarIndex, double t, double R, double phi, double z, int BarModelID){
    return R*ForceBarA(BarIndex,t,R,phi,z,BarModelID);
}

#if 1
double DensityBarTotal(double t, double R, double phi, double z, int *BarModelID){
    double rho = 0.e0;
    for(int ib=0;ib<BAR_NUMB;ib++)
        rho += DensityBar(ib,t,R,phi,z,BarModelID[ib]);
#if 0 
    for(int ib=0;ib<BAR_NUMB;ib++)
        fprintf(stderr,"%d id=%d rho=%e\n",ib,BarModelID[ib],DensityBar(ib,t,R,phi,z,BarModelID[ib]));
    //exit(1);
#endif
    return rho;
}
double PotBarTotal(double t, double R, double phi, double z, int *BarModelID){
    double pot = 0.e0;
    for(int ib=0;ib<BAR_NUMB;ib++)
        pot += PotBar(ib,t,R,phi,z,BarModelID[ib]);
    return pot;
}
double ForceBarTotalR(double t, double R, double phi, double z, int *BarModelID){
    double acc = 0.e0;
    for(int ib=0;ib<BAR_NUMB;ib++)
        acc += ForceBarR(ib,t,R,phi,z,BarModelID[ib]);
    return acc;   
}
double ForceBarTotalA(double t, double R, double phi, double z, int *BarModelID){
    double acc = 0.e0;
    for(int ib=0;ib<BAR_NUMB;ib++)
        acc += ForceBarA(ib,t,R,phi,z,BarModelID[ib]);
    return acc;   
}
double ForceBarTotalZ(double t, double R, double phi, double z, int *BarModelID){
    double acc = 0.e0;
    for(int ib=0;ib<BAR_NUMB;ib++)
        acc += ForceBarZ(ib,t,R,phi,z,BarModelID[ib]);
    return acc;   
}
double TorqueBarTotal(double t, double R, double phi, double z, int *BarModelID){
    double tq = 0.e0;
    for(int ib=0;ib<BAR_NUMB;ib++)
        tq += R*ForceBarA(ib,t,R,phi,z,BarModelID[ib]);
    return tq;
}
#endif

static double f_amp(double Vc, double Rb, double R){
    return 3.0*CUBE(Rb/R)/SQ(Vc);
}
double BarAmplitudeFromAlpha(double alpha, double Vc, double Rb, double R){
    // eq.(7) of Dehnen (2000)
    return alpha/f_amp(Vc,Rb,R);
}
double BarStrengthParameter(double Amp, double Vc, double Rb, double R){
    // alpha = 3*(Af/V0^2)*(Rb/R)^3; eq.(7) of Dehnen (2000)
    return Amp*f_amp(Vc,Rb,R);
}
static double xi_t(const int BarIndex, double t){
    if(BarParam[BarIndex].t1<0.)  return 1.0;
    //else                return 2.0*t/BarParam[BarIndex].t1 - 1.0;
    else                return 2.0*(t-BarParam[BarIndex].t0)/(BarParam[BarIndex].t1-BarParam[BarIndex].t0) - 1.0;
}
static double GetBarAmp(double xi){
    // eq.(4) of Dehnen (2000)
    //if(xi<0.0)  return 0.e0;    // t = t1/2
    if(xi<-1.0) return 0.e0;    // t = t1/2
    if(xi>+1.0) return 1.e0;    // t = t1
    double xi2 = SQ(xi);
    return ((3.0*xi2/16.0 - 5.0/8.0)*xi2 + 15.0/16.0)*xi + 0.5;
}
void SetBarDampingParameters(double fdamp){
    f_bar_damp = fdamp;
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr," bar damping fraction = %f\n\n",f_bar_damp);
    }
    return ;
}
static double GetBarLogDamp(int index, double t){
    const StructDehnen2000 *bar = &BarParam[index];
    if(bar->tdamp<=0. || t<bar->tbpx) return 0.;
    return -(t-bar->tbpx)/bar->tdamp;
}
static double GetBarLogAmplitude(int index, double t){
    const StructDehnen2000 *bar = &BarParam[index];
    if(bar->t1<0. || t>=bar->t1) return GetBarLogDamp(index,t);
    if(t<=bar->t0) return -INFINITY;

    // The usual bar growth polynomial, expressed without cancellation at t0.
    const double progress = (t-bar->t0)/(bar->t1-bar->t0);
    return 3.*log(progress)+log(10.+progress*(6.*progress-15.))+GetBarLogDamp(index,t);
}
static double GetBarDamp(const int BarIndex, double t){
    double exponent = GetBarLogDamp(BarIndex,t);
    return exponent==0. ? 1. : exp(exponent);
}
double BarAmplitude(const int BarIndex, double t){
    return BarParam[BarIndex].Ab*GetBarAmp(xi_t(BarIndex,t))*GetBarDamp(BarIndex,t);
}

double SetBarLength(const int BarIndex, double Rbar){
    if(BarParam[BarIndex].BarModelID==WilliamsBarModel){
        if(!(Rbar>0.) || !isfinite(Rbar)) return NAN;
        BarParam[BarIndex].ab = Rbar;
        SetWilliamsEvansNormalization(BarIndex);
        return Rbar;
    }
    if(BarParam[BarIndex].BarModelID==McGoughBarModel){
        if(!(Rbar>0.) || !isfinite(Rbar)) return NAN;
        BarParam[BarIndex].ab = Rbar;
        SetMcGoughNormalization(BarIndex);
    }
    BarParam[BarIndex].Rb = Rbar;
    if(BarParam[BarIndex].BarModelID==SormaniBarModel)
        SetSormaniBarK(BarIndex);
    else if(BarParam[BarIndex].BarModelID==FerrersBarModel)
        SetFerrersInteriorWeights(BarIndex);
    //if(BarParam[BarIndex].BarModelID==FerrersBarModel){
    //    BarParam[BarIndex].ab = Rbar;
    //}else{
    //    BarParam[BarIndex].Rb = Rbar;
    //    if(BarParam[BarIndex].BarModelID==SormaniBarModel)
    //        SetSormaniBarK(BarIndex);
    //}
    return Rbar;
}
double BarLength(const int BarIndex, double t){
    if(BarParam[BarIndex].BarModelID==WilliamsBarModel)
        return BarParam[BarIndex].ab;
    return BarParam[BarIndex].Rb;
    //if(BarParam[BarIndex].BarModelID==FerrersBarModel){
    //    return BarParam[BarIndex].ab;
    //}else{
    //    return BarParam[BarIndex].Rb;
    //}
}


//// Binney's 3D bar potential (logarithmic potential)
void InitializeBarPotentialBinneyLogarithmic(const int BarIndex, StructDehnen2000 InputBarParam){
    double dt = 1.e-4*MWPOT_MYR;
    BarParam[BarIndex].mode       = InputBarParam.mode      ;
    BarParam[BarIndex].t0         = InputBarParam.t0        ;
    BarParam[BarIndex].t1         = InputBarParam.t1        ; // full amplitude time
    BarParam[BarIndex].te         = InputBarParam.te        ; // end time
    BarParam[BarIndex].BarModelID = InputBarParam.BarModelID;
    BarParam[BarIndex].Wb         = InputBarParam.Wb        ; // Antoja et al. (2014)
    BarParam[BarIndex].dWb        = InputBarParam.dWb       ;
    BarParam[BarIndex].Wbf        = InputBarParam.Wbf;
    BarParam[BarIndex].tdown      = InputBarParam.tdown;
    BarParam[BarIndex].tdamp      = InputBarParam.tdamp;
    BarParam[BarIndex].tbpx       = InputBarParam.tbpx;
    BarParam[BarIndex].phib0      = InputBarParam.phib;
    InitializeBarPositionAngle(BarIndex,InputBarParam.phib,dt);
    BarParam[BarIndex].Rb         = InputBarParam.Rb        ; // Dwek et al. (1995)
    BarParam[BarIndex].V0         = InputBarParam.V0        ;
    BarParam[BarIndex].qy         = InputBarParam.qy        ;
    BarParam[BarIndex].qz         = InputBarParam.qz        ;
  
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        char ModelName[100];
        GetBarModelName(BarParam[BarIndex].BarModelID,ModelName);
        fprintf(stderr,"Bar parameters\n");
        fprintf(stderr," Bar = %s\n",ModelName);
        fprintf(stderr," t0 = %e Myr\n",BarParam[BarIndex].t0/MWPOT_MYR);
        fprintf(stderr," t1 = %e Myr\n",BarParam[BarIndex].t1/MWPOT_MYR);
        fprintf(stderr," Wb = %f km/s/kpc\n",BarParam[BarIndex].Wb/(MWPOT_KMS/MWPOT_KPC));
        fprintf(stderr," phib = %f deg\n",BarParam[BarIndex].phib*RadToDeg);
        //fprintf(stderr," phib + Wb*te = %f deg\n",(BarParam.phib+BarParam.Wb*BarParam.te)*RadToDeg);
        if(BarParam[BarIndex].mode==ConstWb){
            fprintf(stderr,"  phib + Wb*te = %f deg\n",(BarParam[BarIndex].phib+BarParam[BarIndex].Wb*BarParam[BarIndex].te)*RadToDeg);
        }else if(BarParam[BarIndex].mode==LinearDownWb){
            fprintf(stderr,"  dWb = %f i.e. (Wi-Wf)/Wf\n",BarParam[BarIndex].dWb);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndex,BarParam[BarIndex].te,dt)*RadToDeg);
        }else if(BarParam[BarIndex].mode==ExpDownWb){
            fprintf(stderr,"  tdown= %f Gyr\n",BarParam[BarIndex].tdown/MWPOT_GYR);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndex,BarParam[BarIndex].te,dt)*RadToDeg);
        }else if(BarParam[BarIndex].mode==PeriodicWb){
            fprintf(stderr,"  dWb = %f \n",BarParam[BarIndex].dWb);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndex,BarParam[BarIndex].te,dt)*RadToDeg);
        }else{
            fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
            exit(1);
        }
        fprintf(stderr," Rb = %f kpc \n",BarParam[BarIndex].Rb/MWPOT_KPC);
        fprintf(stderr," V0 = %f km/s\n",BarParam[BarIndex].V0/MWPOT_KMS);
        fprintf(stderr," qy = %f \n",BarParam[BarIndex].qy);
        fprintf(stderr," qz = %f \n",BarParam[BarIndex].qz);
    }
    
}

double RhoBinneyLogarithmicBar(const int BarIndex, double t, double R, double phi, double z){
    return 0.0;
}
double PotBinneyLogarithmicBar(const int BarIndex, double t, double R, double phi, double z){
    double gamm = phi - BarPositionAngle(BarIndex,t,0.);
    double x_b  = R*cos(gamm);
    double y_b  = R*sin(gamm);
    double pot_inf = 2.*log(1000.*MWPOT_KPC);
    return 0.5*SQ(BarParam[BarIndex].V0)*(log(SQ(BarParam[BarIndex].Rb)+SQ(x_b)+SQ(y_b/BarParam[BarIndex].qy)+SQ(z/BarParam[BarIndex].qz))-pot_inf);
}
double ForceXBinneyLogarithmicBar(const int BarIndex, double t, double x, double y, double z){
    return -x*SQ(BarParam[BarIndex].V0)/(SQ(BarParam[BarIndex].Rb)+SQ(x)+SQ(y/BarParam[BarIndex].qy)+SQ(z/BarParam[BarIndex].qz));
}
double ForceYBinneyLogarithmicBar(const int BarIndex, double t, double x, double y, double z){
    return -y*SQ(BarParam[BarIndex].V0/BarParam[BarIndex].qy)/(SQ(BarParam[BarIndex].Rb)+SQ(x)+SQ(y/BarParam[BarIndex].qy)+SQ(z/BarParam[BarIndex].qz));
}
double ForceRBinneyLogarithmicBar(const int BarIndex, double t, double R, double phi, double z){
    double gamm = phi - BarPositionAngle(BarIndex,t,0.);
    double x_b  = R*cos(gamm);
    double y_b  = R*sin(gamm);
    return  ForceXBinneyLogarithmicBar(BarIndex,t,x_b,y_b,z)*cos(gamm) + ForceYBinneyLogarithmicBar(BarIndex,t,x_b,y_b,z)*sin(gamm);
}
double ForceABinneyLogarithmicBar(const int BarIndex, double t, double R, double phi, double z){
    double gamm = phi - BarPositionAngle(BarIndex,t,0.);
    double x_b  = R*cos(gamm);
    double y_b  = R*sin(gamm);
    return -ForceXBinneyLogarithmicBar(BarIndex,t,x_b,y_b,z)*sin(gamm) + ForceYBinneyLogarithmicBar(BarIndex,t,x_b,y_b,z)*cos(gamm);
}
double ForceZBinneyLogarithmicBar(const int BarIndex, double t, double R, double phi, double z){
    double gamm = phi - BarPositionAngle(BarIndex,t,0.);
    double x_b  = R*cos(gamm);
    double y_b  = R*sin(gamm);
    return -z*SQ(BarParam[BarIndex].V0/BarParam[BarIndex].qz)/(SQ(BarParam[BarIndex].Rb)+SQ(x_b)+SQ(y_b/BarParam[BarIndex].qy)+SQ(z/BarParam[BarIndex].qz));
}

//// Dehnen's 2D bar potential
void InitializeBarPotentialDehnen(const int BarIndex, StructDehnen2000 InputBarParam){
    
    double dt = 1.e-4*MWPOT_MYR;
    BarParam[BarIndex].mode       = InputBarParam.mode      ;
    BarParam[BarIndex].t0         = InputBarParam.t0        ;
    BarParam[BarIndex].t1         = InputBarParam.t1        ; // full amplitude time
    BarParam[BarIndex].te         = InputBarParam.te        ; // end time
    BarParam[BarIndex].BarModelID = InputBarParam.BarModelID;
    BarParam[BarIndex].Wb         = InputBarParam.Wb        ; // Antoja et al. (2014)
    BarParam[BarIndex].dWb        = InputBarParam.dWb       ;
    BarParam[BarIndex].Wbf        = InputBarParam.Wbf;
    BarParam[BarIndex].tdown      = InputBarParam.tdown;
    BarParam[BarIndex].tdamp      = InputBarParam.tdamp;
    BarParam[BarIndex].tbpx       = InputBarParam.tbpx;
    BarParam[BarIndex].phib0      = InputBarParam.phib;
    InitializeBarPositionAngle(BarIndex,InputBarParam.phib,dt);
    BarParam[BarIndex].Rb         = InputBarParam.Rb        ; // Dwek et al. (1995)
    BarParam[BarIndex].Ab         = InputBarParam.Ab        ;
  
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        char ModelName[100];
        GetBarModelName(BarParam[BarIndex].BarModelID,ModelName);
        fprintf(stderr,"Bar parameters\n");
        fprintf(stderr," Bar = %s\n",ModelName);
        fprintf(stderr," t0 = %e Myr\n",BarParam[BarIndex].t0/MWPOT_MYR);
        fprintf(stderr," t1 = %e Myr\n",BarParam[BarIndex].t1/MWPOT_MYR);
        fprintf(stderr," Wb = %f km/s/kpc\n",BarParam[BarIndex].Wb/(MWPOT_KMS/MWPOT_KPC));
        fprintf(stderr," phib = %f deg\n",BarParam[BarIndex].phib*RadToDeg);
        //fprintf(stderr," phib + Wb*te = %f deg\n",(BarParam.phib+BarParam.Wb*BarParam.te)*RadToDeg);
        if(BarParam[BarIndex].mode==ConstWb){
            fprintf(stderr,"  phib + Wb*te = %f deg\n",(BarParam[BarIndex].phib+BarParam[BarIndex].Wb*BarParam[BarIndex].te)*RadToDeg);
        }else if(BarParam[BarIndex].mode==LinearDownWb){
            fprintf(stderr,"  dWb = %f i.e. (Wi-Wf)/Wf\n",BarParam[BarIndex].dWb);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndex,BarParam[BarIndex].te,dt)*RadToDeg);
        }else if(BarParam[BarIndex].mode==ExpDownWb){
            fprintf(stderr,"  tdown= %f Gyr\n",BarParam[BarIndex].tdown/MWPOT_GYR);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndex,BarParam[BarIndex].te,dt)*RadToDeg);
        }else if(BarParam[BarIndex].mode==PeriodicWb){
            fprintf(stderr,"  dWb = %f \n",BarParam[BarIndex].dWb);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndex,BarParam[BarIndex].te,dt)*RadToDeg);
        }else{
            fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
            exit(1);
        }
        fprintf(stderr," Rb = %f kpc\n",BarParam[BarIndex].Rb/MWPOT_KPC);
        fprintf(stderr," Ab = %e\n",BarParam[BarIndex].Ab);
    }

    return ;
}
static double Ur2D(const int BarIndex, double R){
    if(R>=BarParam[BarIndex].Rb)
        return -CUBE(BarParam[BarIndex].Rb/R);
    else
        return  CUBE(R/BarParam[BarIndex].Rb) - 2.e0;
}
static double dUdr2D(const int BarIndex, double R){
    if(R>=BarParam[BarIndex].Rb)
        return 3.e0*CUBE(BarParam[BarIndex].Rb/R)/R;
    else
        return 3.e0*CUBE(R/BarParam[BarIndex].Rb)/R;
}
double PotDehnenBar(const int BarIndex, double t, double R, double phi){
    // eq.(3)(4) of Dehnen (2000)
    double Amp  = BarAmplitude(BarIndex,t);
    if(Amp==0.e0)   return 0.e0;
    double gamm = BarPhase(BarIndex,t,phi);
    return Amp*cos(gamm)*Ur2D(BarIndex,R); 
}
double ForceRDehnenBar(const int BarIndex, double t, double R, double phi){
    double Amp  = BarAmplitude(BarIndex,t);
    if(Amp==0.e0||R==0.e0)   return 0.e0;
    double gamm = BarPhase(BarIndex,t,phi);
    return -Amp*cos(gamm)*dUdr2D(BarIndex,R);
}
double ForceADehnenBar(const int BarIndex, double t, double R, double phi){
    double Amp  = BarAmplitude(BarIndex,t);
    if(Amp==0.e0||R==0.e0)   return 0.e0;
    double gamm = BarPhase(BarIndex,t,phi);
    return Amp*2.0*sin(gamm)*Ur2D(BarIndex,R)/R;
}
double ForceZDehnenBar(const int BarIndex, double t, double R, double phi){
    return 0.e0;
}


//// Monari's 3D bar potential
void InitializeBarPotentialMonari2016(const int BarIndex, StructDehnen2000 InputBarParam){

    double dt = 1.e-4*MWPOT_MYR;
    BarParam[BarIndex].mode       = InputBarParam.mode      ;
    BarParam[BarIndex].t0         = InputBarParam.t0        ;
    BarParam[BarIndex].t1         = InputBarParam.t1        ; // full amplitude time
    BarParam[BarIndex].te         = InputBarParam.te        ; // end time
    BarParam[BarIndex].BarModelID = InputBarParam.BarModelID;
    BarParam[BarIndex].Wb         = InputBarParam.Wb        ; // Antoja et al. (2014)
    BarParam[BarIndex].dWb        = InputBarParam.dWb       ;
    BarParam[BarIndex].Wbf        = InputBarParam.Wbf;
    BarParam[BarIndex].tdown      = InputBarParam.tdown;
    BarParam[BarIndex].tdamp      = InputBarParam.tdamp;
    BarParam[BarIndex].tbpx       = InputBarParam.tbpx;
    BarParam[BarIndex].phib0      = InputBarParam.phib;
    InitializeBarPositionAngle(BarIndex,InputBarParam.phib,dt);
    BarParam[BarIndex].Rb         = InputBarParam.Rb        ; // Dwek et al. (1995)
    BarParam[BarIndex].Ab         = InputBarParam.Ab        ;

    ////// Monari et al. MNRAS, 452, 747, (2015)
    ////// Monari et al. MNRAS, 461, 3835, (2016)
    //double alpha = 0.01;    // Dehnen (2000)
    //double Vc    = 220*MWPOT_KMS;
    //double R0    = 8.0*MWPOT_KPC;
    //double phib  = 25.0*DegToRad;
    //double te    = 5.0*MWPOT_GYR;
    //BarParam.t1         = 1.0*MWPOT_GYR;  // full amplitude time
    //BarParam.BarModelID = MonariBarModel;
    //BarParam.Wb         = 52.2*MWPOT_KMS/MWPOT_KPC;    // Antoja et al. (2014)
    //BarParam.Rb         = 3.5*MWPOT_KPC;                      // Dwek et al. (1995)
    //BarParam.Ab         = BarAmplitudeFromAlpha(alpha,Vc,BarParam.Rb,R0);
    //BarParam.phib       = phib - BarParam.Wb*te;            // azimuth angle at R = R0
  
    if(MPIGetMyID() == MPI_ROOT_RANK){
        char ModelName[100];
        GetBarModelName(BarParam[BarIndex].BarModelID,ModelName);
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr,"Bar parameters\n");
        fprintf(stderr," Bar = %s\n",ModelName);
        fprintf(stderr," t0 = %e Myr\n",BarParam[BarIndex].t0/MWPOT_MYR);
        fprintf(stderr," t1 = %e Myr\n",BarParam[BarIndex].t1/MWPOT_MYR);
        fprintf(stderr," Wb = %f km/s/kpc\n",BarParam[BarIndex].Wb/(MWPOT_KMS/MWPOT_KPC));
        fprintf(stderr," phib = %f deg\n",BarParam[BarIndex].phib*RadToDeg);
        //fprintf(stderr," phib + Wb*te = %f deg\n",(BarParam.phib+BarParam.Wb*BarParam.te)*RadToDeg);
        if(BarParam[BarIndex].mode==ConstWb){
            fprintf(stderr,"  phib + Wb*te = %f deg\n",(BarParam[BarIndex].phib+BarParam[BarIndex].Wb*BarParam[BarIndex].te)*RadToDeg);
        }else if(BarParam[BarIndex].mode==LinearDownWb){
            fprintf(stderr,"  dWb = %f i.e. (Wi-Wf)/Wf\n",BarParam[BarIndex].dWb);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndex,BarParam[BarIndex].te,dt)*RadToDeg);
        }else if(BarParam[BarIndex].mode==ExpDownWb){
            fprintf(stderr,"  tdown= %f Gyr\n",BarParam[BarIndex].tdown/MWPOT_GYR);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndex,BarParam[BarIndex].te,dt)*RadToDeg);
        }else if(BarParam[BarIndex].mode==PeriodicWb){
            fprintf(stderr,"  dWb = %f \n",BarParam[BarIndex].dWb);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndex,BarParam[BarIndex].te,dt)*RadToDeg);
        }else{
            fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
            exit(1);
        }
        fprintf(stderr," Rb = %f kpc\n",BarParam[BarIndex].Rb/MWPOT_KPC);
        fprintf(stderr," Ab = %e\n",BarParam[BarIndex].Ab);
#if 0 
        for(int it=0; it<=100; it++){
            double t = te*it/100;
            char fname[100];
            sprintf(fname,"out/BarPotentialMonari_t%04.2fGyr.dat",t/MWPOT_GYR);
            FILE *output = fopen(fname,"w");
            for(int ir=1; ir<500; ir++){
                double R = 0.1*ir*MWPOT_KPC;
                if(R>25.0*MWPOT_KPC)  break;
                double z = 0.e0;
                for(int ia=0; ia<360; ia++){
                    double phi = ia*DegToRad;
                    double rho = 0.e0;
                    double pot = PotMonari2016Bar(t,R,phi,z);
                    double a_R = ForceRMonariBar(t,R,phi,z);
                    double a_A = ForceAMonariBar(t,R,phi,z);
                    double a_z = ForceZMonariBar(t,R,phi,z);
                    fprintf(output,"%f ",R/MWPOT_KPC);
                    fprintf(output,"%f ",phi*RadToDeg);
                    fprintf(output,"%e ",rho);
                    fprintf(output,"%e ",pot);
                    fprintf(output,"%e ",a_R);
                    fprintf(output,"%e ",a_A);
                    fprintf(output,"%e ",a_z);
                    fprintf(output,"\n");
                }
            }
        }
#endif
    }
    //exit(1);

    return ;
}

static double Ur(const int BarIndex, double r){
    // eq.(3) of Monari et al. (2016b)
    if(r>=BarParam[BarIndex].Rb)
        return -CUBE(BarParam[BarIndex].Rb/r);
    else 
        return  CUBE(r/BarParam[BarIndex].Rb) - 2.e0;
}
static double dUrdr(const int BarIndex, double r){
    if(r>=BarParam[BarIndex].Rb)
        return 3.e0*CUBE(BarParam[BarIndex].Rb/r)/r;
    else
        return 3.e0*CUBE(r/BarParam[BarIndex].Rb)/r;
}
static double dUrdR(const int BarIndex, double R, double z){
    // dU(r)/dR = dU(r)/dr * dr/dR = dU(r)/dr * R/r
    double r = sqrt(SQ(R)+SQ(z));
    return dUrdr(BarIndex,r)*R/r;
}
static double dUrdz(const int BarIndex, double R, double z){
    // dU(r)/dz = dU(r)/dr * dr/dz = dU(r)/dr * z/r
    double r = sqrt(SQ(R)+SQ(z));
    return dUrdr(BarIndex,r)*z/r;
}
double PotMonari2016Bar(const int BarIndex, double t, double R, double phi, double z){
    // eq.(1) of Monari et al. (2016)
    //double xi   = 2.0*t/BarParam.t1 - 1.0;
    //double Amp  = BarParam.Ab*GetBarAmp(xi_t(t))*GetBarDamp(t);
    double Amp  = BarAmplitude(BarIndex,t);
    if(Amp==0.e0)   return 0.e0;
    double r = sqrt(SQ(R)+SQ(z));
    // the factor (R/r)^2 cos(2 gamma) has no limit at r = 0; use its angular mean
    if(r==0.e0)     return 0.e0;
    double gamm = BarPhase(BarIndex,t,phi);
    return Amp*cos(gamm)*Ur(BarIndex,r)*SQ(R/r); 
}
double ForceRMonariBar(const int BarIndex, double t, double R, double phi, double z){
    double r2 = SQ(R)+SQ(z);
    double r  = sqrt(r2);
    if(r==0.e0) return 0.e0;
    //double xi  = 2.0*t/BarParam.t1 - 1.0;
    //double Amp = BarParam.Ab*GetBarAmp(xi_t(t))*GetBarDamp(t);
    double Amp  = BarAmplitude(BarIndex,t);
    if(Amp==0.e0)   return 0.e0;
    double gamm = BarPhase(BarIndex,t,phi);
    return -Amp*cos(gamm)*(dUrdR(BarIndex,R,z)*SQ(R/r)+Ur(BarIndex,r)*2.*R*SQ(z)/SQ(r2));
}
double ForceAMonariBar(const int BarIndex, double t, double R, double phi, double z){
    double r   = sqrt(SQ(R)+SQ(z));
    if(r==0.e0) return 0.e0;
    //double xi  = 2.0*t/BarParam.t1 - 1.0;
    //double Amp = BarParam.Ab*GetBarAmp(xi_t(t))*GetBarDamp(t);
    double Amp  = BarAmplitude(BarIndex,t);
    if(Amp==0.e0)   return 0.e0;
    double gamm = BarPhase(BarIndex,t,phi);
    return -Amp*2.0*(-sin(gamm))*Ur(BarIndex,r)*R/SQ(r);
}
double ForceZMonariBar(const int BarIndex, double t, double R, double phi, double z){
    double r2 = SQ(R)+SQ(z);
    double r  = sqrt(r2);
    if(r==0.e0) return 0.e0;
    //double xi  = 2.0*t/BarParam.t1 - 1.0;
    //double Amp = BarParam.Ab*GetBarAmp(xi_t(t))*GetBarDamp(t);
    double Amp  = BarAmplitude(BarIndex,t);
    if(Amp==0.e0)   return 0.e0;
    double gamm = BarPhase(BarIndex,t,phi);
    return -Amp*cos(gamm)*(dUrdz(BarIndex,R,z)*SQ(R/r)-Ur(BarIndex,r)*2.*SQ(R)*z/SQ(r2));
}


////// Hunt & Bovy (2018)
static double BarPhaseMode(const int BarIndex, double t, double phi, double m){
    double phib = BarPositionAngle(BarIndex,t,0.);
    return m*(phi-phib);
}
void InitializeBarPotentialHuntBovy2018(const int BarIndex, StructDehnen2000 InputBarParam){
    
    double dt = 1.e-4*MWPOT_MYR;
    BarParam[BarIndex].mode       = InputBarParam.mode      ;
    BarParam[BarIndex].t0         = InputBarParam.t0        ;
    BarParam[BarIndex].t1         = InputBarParam.t1        ; // full amplitude time
    BarParam[BarIndex].te         = InputBarParam.te        ; // end time
    BarParam[BarIndex].BarModelID = InputBarParam.BarModelID;
    BarParam[BarIndex].Wb         = InputBarParam.Wb        ; // Antoja et al. (2014)
    BarParam[BarIndex].dWb        = InputBarParam.dWb       ;
    BarParam[BarIndex].Wbf        = InputBarParam.Wbf;
    BarParam[BarIndex].tdown      = InputBarParam.tdown;
    BarParam[BarIndex].tdamp      = InputBarParam.tdamp;
    BarParam[BarIndex].tbpx       = InputBarParam.tbpx;
    BarParam[BarIndex].phib0      = InputBarParam.phib;
    InitializeBarPositionAngle(BarIndex,InputBarParam.phib,dt);
    BarParam[BarIndex].Rb         = InputBarParam.Rb        ; // Dwek et al. (1995)
    BarParam[BarIndex].Ab         = InputBarParam.Ab        ;
    BarParam[BarIndex].A4         = InputBarParam.A4        ; // Hunt & Bovy (2018)
    BarParam[BarIndex].R0         = InputBarParam.R0        ; // solar radius 
  
    if(MPIGetMyID() == MPI_ROOT_RANK){
        char ModelName[100];
        GetBarModelName(BarParam[BarIndex].BarModelID,ModelName);
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr,"Bar parameters\n");
        fprintf(stderr," Bar = %s\n",ModelName);
        fprintf(stderr," t0 = %e Myr\n",BarParam[BarIndex].t0/MWPOT_MYR);
        fprintf(stderr," t1 = %e Myr\n",BarParam[BarIndex].t1/MWPOT_MYR);
        fprintf(stderr," Wb = %f km/s/kpc\n",BarParam[BarIndex].Wb/(MWPOT_KMS/MWPOT_KPC));
        fprintf(stderr," phib = %f deg\n",BarParam[BarIndex].phib*RadToDeg);
        //fprintf(stderr," phib + Wb*te = %f deg\n",(BarParam.phib+BarParam.Wb*BarParam.te)*RadToDeg);
        if(BarParam[BarIndex].mode==ConstWb){
            fprintf(stderr,"  phib + Wb*te = %f deg\n",(BarParam[BarIndex].phib+BarParam[BarIndex].Wb*BarParam[BarIndex].te)*RadToDeg);
        }else if(BarParam[BarIndex].mode==LinearDownWb){
            fprintf(stderr,"  dWb = %f i.e. (Wi-Wf)/Wf\n",BarParam[BarIndex].dWb);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndex,BarParam[BarIndex].te,dt)*RadToDeg);
        }else if(BarParam[BarIndex].mode==ExpDownWb){
            fprintf(stderr,"  tdown= %f Gyr\n",BarParam[BarIndex].tdown/MWPOT_GYR);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndex,BarParam[BarIndex].te,dt)*RadToDeg);
        }else if(BarParam[BarIndex].mode==PeriodicWb){
            fprintf(stderr,"  dWb = %f \n",BarParam[BarIndex].dWb);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndex,BarParam[BarIndex].te,dt)*RadToDeg);
        }else{
            fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
            exit(1);
        }
        fprintf(stderr," Rb = %f kpc\n",BarParam[BarIndex].Rb/MWPOT_KPC);
        fprintf(stderr," A2 = %e\n",BarParam[BarIndex].Ab);
        fprintf(stderr," A4 = %e\n",BarParam[BarIndex].A4);
        fprintf(stderr," R0 = %e kpc\n",BarParam[BarIndex].R0/MWPOT_KPC);
    }

    return ;
}
static double Ur2Dm4(const int BarIndex, double R, double p){
    if(R>=BarParam[BarIndex].Rb)
        return -pow(R/BarParam[BarIndex].R0,p);
    else                
        return (pow(BarParam[BarIndex].Rb/R,p)-2.0)*pow(BarParam[BarIndex].Rb/BarParam[BarIndex].R0,p);
}
static double dUr2Dm4(const int BarIndex, double R, double p){
    if(R>=BarParam[BarIndex].Rb)
        return -p*pow(R/BarParam[BarIndex].R0,p)/R;
    else
        return -p*pow(BarParam[BarIndex].Rb/R,p)*pow(BarParam[BarIndex].Rb/BarParam[BarIndex].R0,p)/R;
}
double PotHuntBovy2018Bar(const int BarIndex, double t, double R, double phi, double z){
    // eq.(1) of Monari et al. (2016)
    double A2 = BarParam[BarIndex].Ab*GetBarAmp(xi_t(BarIndex,t))*GetBarDamp(BarIndex,t);
    double A4 = BarParam[BarIndex].A4*GetBarAmp(xi_t(BarIndex,t))*GetBarDamp(BarIndex,t);
    if(A2==0.e0&&A4==0.e0)   return 0.e0;
    double pot = 0.e0;
    double Amp = 0.e0, p = 0.e0;
    for(int im=1;im<=2;im++){
        double m = 2*im;
        if(im==1){
            p   = -3.0;
            Amp = A2;
        }
        if(im==2){
            p   = -5.0;
            Amp = A4;
        }
        double gamm = BarPhaseMode(BarIndex,t,phi,m);
        pot += Amp*cos(gamm)*Ur2Dm4(BarIndex,R,p);
    }
    return pot;
}
double ForceRHuntBovy2018Bar(const int BarIndex, double t, double R, double phi, double z){
    double A2 = BarParam[BarIndex].Ab*GetBarAmp(xi_t(BarIndex,t))*GetBarDamp(BarIndex,t);
    double A4 = BarParam[BarIndex].A4*GetBarAmp(xi_t(BarIndex,t))*GetBarDamp(BarIndex,t);
    if((A2==0.e0&&A4==0.e0)||R==0.e0)   return 0.e0;
    double f = 0.e0;
    double Amp = 0.e0, p = 0.e0, dU = 0.e0;
    for(int im=1;im<=2;im++){
        double m = 2*im;
        if(im==1){
            p   = -3.0;
            Amp = A2;
        }
        if(im==2){
            p   = -5.0;
            Amp = A4;
        }
        double gamm = BarPhaseMode(BarIndex,t,phi,m);
        f += Amp*cos(gamm)*dUr2Dm4(BarIndex,R,p);
    }
    return -f;
}
double ForceAHuntBovy2018Bar(const int BarIndex, double t, double R, double phi, double z){
    double A2 = BarParam[BarIndex].Ab*GetBarAmp(xi_t(BarIndex,t))*GetBarDamp(BarIndex,t);
    double A4 = BarParam[BarIndex].A4*GetBarAmp(xi_t(BarIndex,t))*GetBarDamp(BarIndex,t);
    if((A2==0.e0&&A4==0.e0)||R==0.e0)   return 0.e0;
    double f = 0.e0;
    double Amp = 0.e0, p = 0.e0, U = 0.e0;
    for(int im=1;im<=2;im++){
        double m = 2*im;
        if(im==1){
            p   = -3.0;
            Amp = A2;
        }
        if(im==2){
            p   = -5.0;
            Amp = A4;
        }
        double gamm = BarPhaseMode(BarIndex,t,phi,m);
        f += Amp*(-m*sin(gamm))*Ur2Dm4(BarIndex,R,p)/R;
    }
    return -f;
}
double ForceZHuntBovy2018Bar(const int BarIndex, double t, double R, double phi, double z){
    //double r = sqrt(SQ(R)+SQ(z));
    //if(r==0.e0) return 0.e0;
    //return ForceHuntBovy2018BarBody(t,r,phi)*z/r;
    return 0.e0;
}


//// Sormani' 3D bar potential
// ref. Binney, 2018, MNRAS, 474, 2706
//      Sormani et al., 2015, MNRAS, 454, 1818
static double K_SormaniBar[BAR_NUMB]; // = 0.e0;
double GetSormaniBarK(const int BarIndex, double t){
    return K_SormaniBar[BarIndex]*GetBarAmp(xi_t(BarIndex,t))*GetBarDamp(BarIndex,t);
}
static void SetSormaniBarK(const int BarIndex){
    double Vc = 239.0*MWPOT_KMS;
    double rq = 1.5*MWPOT_KPC;    // Binney 2018
    K_SormaniBar[BarIndex] = BarParam[BarIndex].Ab*SQ(Vc)*CUBE(BarParam[BarIndex].Rb);    // eq(5) of Binney 2018
}
void InitializeBarPotentialSormani2015(const int BarIndex, StructDehnen2000 InputBarParam){

    double dt = 1.e-4*MWPOT_MYR;
    double Vc = 239.0*MWPOT_KMS;
    //double rq = 1.5*MWPOT_KPC;    // Binney 2018
    double rq = 1.5*InputBarParam.Rb/2.09;    // Binney 2018
    double As = InputBarParam.Ab;
    BarParam[BarIndex].BarModelID = InputBarParam.BarModelID;
    BarParam[BarIndex].mode       = InputBarParam.mode      ;
    BarParam[BarIndex].t0         = InputBarParam.t0        ;
    BarParam[BarIndex].t1         = InputBarParam.t1        ; // full amplitude time
    BarParam[BarIndex].te         = InputBarParam.te        ; // end time
    BarParam[BarIndex].Wb         = InputBarParam.Wb        ;
    BarParam[BarIndex].Rb         = InputBarParam.Rb        ;
    BarParam[BarIndex].dWb        = InputBarParam.dWb       ;
    BarParam[BarIndex].Wbf        = InputBarParam.Wbf;
    BarParam[BarIndex].tdown      = InputBarParam.tdown;
    BarParam[BarIndex].tdamp      = InputBarParam.tdamp;
    BarParam[BarIndex].tbpx       = InputBarParam.tbpx;
    BarParam[BarIndex].phib0      = InputBarParam.phib;
    InitializeBarPositionAngle(BarIndex,InputBarParam.phib,dt);
    BarParam[BarIndex].R0         = InputBarParam.R0        ; // solar radius 
    BarParam[BarIndex].V0         = InputBarParam.V0        ; // solar circular velocity 
    BarParam[BarIndex].qb         = InputBarParam.qb        ;
    BarParam[BarIndex].Ab         = As*SQ(BarParam[BarIndex].V0/Vc)*CUBE(rq/BarParam[BarIndex].Rb)*3.*exp(2.)/20.0;  // eq(14) of Binney 2018
    K_SormaniBar[BarIndex]        = 0.0;
    K_SormaniBar[BarIndex]        = BarParam[BarIndex].Ab*SQ(Vc)*CUBE(BarParam[BarIndex].Rb);    // eq(5) of Binney 2018

    if(MPIGetMyID() == MPI_ROOT_RANK){
        char ModelName[100];
        GetBarModelName(BarParam[BarIndex].BarModelID,ModelName);
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        //fprintf(stderr,"Bar parameters\n");
        fprintf(stderr,"  Bar = %s\n",ModelName);
        fprintf(stderr,"  t0 = %f Myr\n",BarParam[BarIndex].t0/MWPOT_MYR);
        fprintf(stderr,"  t1 = %f Myr\n",BarParam[BarIndex].t1/MWPOT_MYR);
        fprintf(stderr,"  te = %f Myr\n",BarParam[BarIndex].te/MWPOT_MYR);
        fprintf(stderr,"  Wb = %f km/s/kpc\n",BarParam[BarIndex].Wb/(MWPOT_KMS/MWPOT_KPC));
        fprintf(stderr,"  phib = %f deg\n",BarParam[BarIndex].phib*RadToDeg);
        if(BarParam[BarIndex].mode==ConstWb){
            fprintf(stderr,"  phib + Wb*te = %f deg\n",(BarParam[BarIndex].phib+BarParam[BarIndex].Wb*BarParam[BarIndex].te)*RadToDeg);
        }else if(BarParam[BarIndex].mode==LinearDownWb){
            fprintf(stderr,"  dWb = %f i.e. (Wi-Wf)/Wf\n",BarParam[BarIndex].dWb);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndex,BarParam[BarIndex].te,dt)*RadToDeg);
        }else if(BarParam[BarIndex].mode==ExpDownWb){
            fprintf(stderr,"  tdown= %f Gyr\n",BarParam[BarIndex].tdown/MWPOT_GYR);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndex,BarParam[BarIndex].te,dt)*RadToDeg);
        }else if(BarParam[BarIndex].mode==PeriodicWb){
            fprintf(stderr,"  dWb = %f \n",BarParam[BarIndex].dWb);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndex,BarParam[BarIndex].te,dt)*RadToDeg);
        }else{
            fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
            exit(1);
        }
        fprintf(stderr,"  R0 = %f kpc\n",BarParam[BarIndex].R0/MWPOT_KPC);
        fprintf(stderr,"  Rb = %f kpc\n",BarParam[BarIndex].Rb/MWPOT_KPC);
        fprintf(stderr,"  rq = %f kpc\n",rq/MWPOT_KPC);
        fprintf(stderr,"  V0 = %f km/s\n",BarParam[BarIndex].V0/MWPOT_KMS);
        fprintf(stderr,"  Vc = %f km/s\n",Vc/MWPOT_KMS);
        fprintf(stderr,"  qb = %f\n",BarParam[BarIndex].qb);
        fprintf(stderr,"  As = %f (dimensionless amp.)\n",As);
        fprintf(stderr,"  -> Ab = %f\n",BarParam[BarIndex].Ab);
        fprintf(stderr,"  -> K  = %e\n",K_SormaniBar[BarIndex]);
    }

    return ;
}
static double Pot2Binney2018(const int BarIndex, double t, double R, double z){
    // eq.(3)(4)(5) of Binney 2018
    if(K_SormaniBar[BarIndex]==0.e0)  return 0.e0;
    double m2 = SQ(R)+SQ(z/BarParam[BarIndex].qb);
    return GetSormaniBarK(BarIndex,t)*SQ(R)*pow(SQ(BarParam[BarIndex].Rb)+m2,-2.5); 
}
static double dPot2Binney2018dR(const int BarIndex, double t, double R, double z){
    // eq.(6)
    if(K_SormaniBar[BarIndex]==0.e0)  return 0.e0;
    double m2 = SQ(R)+SQ(z/BarParam[BarIndex].qb);
    return GetSormaniBarK(BarIndex,t)*R*(2.*SQ(BarParam[BarIndex].Rb)-3.*SQ(R)+2.*SQ(z/BarParam[BarIndex].qb))*pow(SQ(BarParam[BarIndex].Rb)+m2,-3.5);
}
static double dPot2Binney2018dz(const int BarIndex, double t, double R, double z){
    // eq.(8)
    if(K_SormaniBar[BarIndex]==0.e0)  return 0.e0;
    double m2 = SQ(R)+SQ(z/BarParam[BarIndex].qb);
    return -5.*GetSormaniBarK(BarIndex,t)*SQ(R/BarParam[BarIndex].qb)*z*pow(SQ(BarParam[BarIndex].Rb)+m2,-3.5);
}
double PotSormaniBar(const int BarIndex, double t, double R, double phi, double z){
    // eq.(1)
    if(K_SormaniBar[BarIndex]==0.e0)  return 0.e0;
    double gamm = BarPhase(BarIndex,t,phi);
    return -Pot2Binney2018(BarIndex,t,R,z)*cos(gamm);
}
double dPotSormaniBardR(const int BarIndex, double t, double R, double z){
    // eq.(1)
    if(K_SormaniBar[BarIndex]==0.e0)  return 0.e0;
    return -dPot2Binney2018dR(BarIndex,t,R,z);
}
double RhoSormaniBar(const int BarIndex, double t, double R, double phi, double z){
    // eq.(2) of Binney 2018
    if(R==0. || K_SormaniBar[BarIndex]==0.)
        return 0.;

    const double q = BarParam[BarIndex].qb;
    const double inv_q2 = SQ(1./q);
    const double R2 = SQ(R), zq2 = SQ(z/q), Rb2 = SQ(BarParam[BarIndex].Rb);
    const double s2 = Rb2+R2+zq2;
    // Combine the radial, azimuthal and vertical terms of the Laplacian.
    // The terms independent of R² cancel, leaving a density proportional to R² near the axis.
    const double shape = ((6.+inv_q2)*Rb2+(inv_q2-1.)*(R2-6.*zq2))/s2;
    const double rho2 = 5.*GetSormaniBarK(BarIndex,t)*(R2/s2)*pow(s2,-2.5)*shape/(4.*PI*MWPOT_G);
    return rho2*cos(BarPhase(BarIndex,t,phi));
}
double ForceRSormaniBar(const int BarIndex, double t, double R, double phi, double z){
    // eq.(6) of Binney 2018 
    if(K_SormaniBar[BarIndex]==0.e0)  return 0.e0;
    double gamm = BarPhase(BarIndex,t,phi);
    return dPot2Binney2018dR(BarIndex,t,R,z)*cos(gamm);
}
double ForceASormaniBar(const int BarIndex, double t, double R, double phi, double z){
    if(K_SormaniBar[BarIndex]==0.e0)  return 0.e0;
    double gamm = BarPhase(BarIndex,t,phi);
    return Pot2Binney2018(BarIndex,t,R,z)*(-2.*sin(gamm))/R;
}
double ForceZSormaniBar(const int BarIndex, double t, double R, double phi, double z){
    // eq.(8) of Binney 2018 
    if(K_SormaniBar[BarIndex]==0.e0)  return 0.e0;
    double gamm = BarPhase(BarIndex,t,phi);
    return dPot2Binney2018dz(BarIndex,t,R,z)*cos(gamm);
}


//// Long & Murali's 3D bar potential
void InitializeBarPotentialLongMurali(const int BarIndex, StructDehnen2000 InputBarParam){
    // InputBarParam.Mbar is the total bar mass; ab, bb, cb are a, b, c of eq.(8) of Long & Murali 1992

    double dt = 1.e-4*MWPOT_MYR;
    BarParam[BarIndex].BarModelID = LongMuraliBarModel;
    BarParam[BarIndex].mode       = InputBarParam.mode      ;
    BarParam[BarIndex].t0         = InputBarParam.t0        ;
    BarParam[BarIndex].t1         = InputBarParam.t1        ; // full amplitude time
    BarParam[BarIndex].te         = InputBarParam.te        ; // end time
    BarParam[BarIndex].Wb         = InputBarParam.Wb        ;
    BarParam[BarIndex].dWb        = InputBarParam.dWb       ;
    BarParam[BarIndex].Wbf        = InputBarParam.Wbf;
    BarParam[BarIndex].tdown      = InputBarParam.tdown;
    BarParam[BarIndex].tdamp      = InputBarParam.tdamp;
    BarParam[BarIndex].tbpx       = InputBarParam.tbpx;
    BarParam[BarIndex].phib0      = InputBarParam.phib;
    InitializeBarPositionAngle(BarIndex,InputBarParam.phib,dt);

    // c > 0 keeps the vertical force finite in the plane
    if(!(InputBarParam.ab>0.)||!(InputBarParam.bb>=0.)||!(InputBarParam.cb>0.)||!(InputBarParam.Mbar>=0.)){
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr," Error: Long & Murali bar needs a > 0, b >= 0, c > 0 and Mbar >= 0\n");
        exit(1);
    }
    BarParam[BarIndex].ab         = InputBarParam.ab  ;
    BarParam[BarIndex].bb         = InputBarParam.bb  ;
    BarParam[BarIndex].cb         = InputBarParam.cb  ;
    BarParam[BarIndex].Mbar       = InputBarParam.Mbar;
    BarParam[BarIndex].Rb         = BarParam[BarIndex].ab;

    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr,"  Bar = Long & Murali\n");
        fprintf(stderr,"  Mbar = %e Msun\n",BarParam[BarIndex].Mbar/MWPOT_MSUN);
        fprintf(stderr,"  a, b, c = %f, %f, %f kpc\n",BarParam[BarIndex].ab/MWPOT_KPC,BarParam[BarIndex].bb/MWPOT_KPC,BarParam[BarIndex].cb/MWPOT_KPC);
        fprintf(stderr,"  Wb = %f km/s/kpc\n",BarParam[BarIndex].Wb/(MWPOT_KMS/MWPOT_KPC));
        fprintf(stderr,"  phib0 = %f deg\n",BarParam[BarIndex].phib0*RadToDeg);
    }

    return ;
}
static inline void EvaluateLongMuraliBar(const int BarIndex, double t, double R, double phi, double z,
                                        double *pot, double *a_R, double *a_phi, double *a_z){
    const StructDehnen2000 *bar = &BarParam[BarIndex];
    double phase = phi-BarPositionAngle(BarIndex,t,0.);
    double cos_phase = cos(phase), sin_phase = sin(phase);
    double x = R*cos_phase, y = R*sin_phase;
    double zsoft = sqrt(SQ(z)+SQ(bar->cb));
    double height = bar->bb+zsoft;
    double y2 = SQ(y), height2 = SQ(height);
    double Tm = sqrt(SQ(bar->ab-x)+y2+height2);
    double Tp = sqrt(SQ(bar->ab+x)+y2+height2);
    double Mbar = bar->Mbar*GetBarAmp(xi_t(BarIndex,t))*GetBarDamp(BarIndex,t);

    // Eq. (8b) of Long & Murali (1992), evaluated in the bar frame.
    if(pot)
        *pot = 0.5*MWPOT_G*(Mbar/bar->ab)*log((x-bar->ab+Tm)/(x+bar->ab+Tp));
    if(!a_R && !a_phi && !a_z) return;

    // Eq. (9), with a final in-plane projection from the bar frame.
    double sum = Tp+Tm, product = Tp*Tm;
    double factor = sum-4.0*SQ(x)/sum;
    double denominator = product*(y2+height2);
    double scale = -0.5*MWPOT_G*Mbar;
    if(a_R || a_phi){
        double fx = -2.0*MWPOT_G*Mbar*x/product/sum;
        double fy = scale*y*factor/denominator;
        if(a_R)   *a_R = fx*cos_phase + fy*sin_phase;
        if(a_phi) *a_phi = -fx*sin_phase + fy*cos_phase;
    }
    if(a_z)
        *a_z = scale*z*factor*(height/zsoft)/denominator;
}

void PotAccLongMuraliBar(const int BarIndex, double t, double R, double phi, double z,
                        double *pot, double *a_R, double *a_phi, double *a_z){
    EvaluateLongMuraliBar(BarIndex,t,R,phi,z,pot,a_R,a_phi,a_z);
}

double PotLongMuraliBar(const int BarIndex, double t, double R, double phi, double z){
    double pot;
    EvaluateLongMuraliBar(BarIndex,t,R,phi,z,&pot,NULL,NULL,NULL);
    return pot;
}
double ForceRLongMuraliBar(const int BarIndex, double t, double R, double phi, double z){
    double a_R;
    EvaluateLongMuraliBar(BarIndex,t,R,phi,z,NULL,&a_R,NULL,NULL);
    return a_R;
}
double ForceALongMuraliBar(const int BarIndex, double t, double R, double phi, double z){
    double a_phi;
    EvaluateLongMuraliBar(BarIndex,t,R,phi,z,NULL,NULL,&a_phi,NULL);
    return a_phi;
}
double ForceZLongMuraliBar(const int BarIndex, double t, double R, double phi, double z){
    double a_z;
    EvaluateLongMuraliBar(BarIndex,t,R,phi,z,NULL,NULL,NULL,&a_z);
    return a_z;
}


//// Ferrers' 3D bar potential (prolate spheroid)
// ref. Pfenniger, (1984), A&A, 134, 373 for k = 2
//      there is a sign error in coefficient W210, W021, W102 (by Vasiliev's SMILE reference)
// for typos, Olle & Pfenniger, (1998), A&A, 334, 829
// for jerk, see Appendix A of Rossi & Hurley, 2015, MNRAS, 454, 1453
const int FerrersIndex = 2; // 0: constant density bar, 1:, 2:
static double C_Ferrers[BAR_NUMB];
static double W_Ferrers[BAR_NUMB][4][4][4];
// Interior weights (lambda = 0) depend on the semiaxes alone. Store the
// full-grown shape separately from the weights used by the current evaluation.
typedef struct {
    double a2, b2, c2;
    bool valid;
    double W[4][4][4];
} FerrersInteriorWeights;

static FerrersInteriorWeights ferrers_interior[BAR_NUMB];
double FerrersBarLongAxisLength(const int BarIndex, double t){
    return BarParam[BarIndex].Rb;
}
double FerrersBarShortAxisLength(const int BarIndex, double t){
    if(BarParam[BarIndex].t0<=0.e0)
        return BarParam[BarIndex].bb;
    else{
        //return BarParam[BarIndex].ab*BarParam[BarIndex].bb/FerrersBarLongAxisLength(BarIndex,t);
        double fact = GetBarAmp(xi_t(BarIndex,t));
        //return 0.995*BarParam[BarIndex].ab-(BarParam[BarIndex].ab-BarParam[BarIndex].bb)*fact;
        double ab = FerrersBarLongAxisLength(BarIndex,t);
#if 1 
        double bb = BarParam[BarIndex].bb*ab/BarParam[BarIndex].ab;
#else
        double bb = BarParam[BarIndex].bb;
#endif
        return 0.995*ab-(ab-BarParam[BarIndex].bb)*fact;
    }
}
#include "lambda.c"

static double FerrersNormalizedMass(double ab, double bb, double cb){
    return 32.*PI*ab*bb*cb/105.;
}

void InitializeBarPotentialFerrers(const int BarIndex, StructDehnen2000 InputBarParam){

    double dt = 1.e-4*MWPOT_MYR;
    BarParam[BarIndex].BarModelID = InputBarParam.BarModelID;
    BarParam[BarIndex].mode       = InputBarParam.mode      ;
    BarParam[BarIndex].t0         = InputBarParam.t0        ;
    BarParam[BarIndex].t1         = InputBarParam.t1        ; // full amplitude time
    BarParam[BarIndex].te         = InputBarParam.te        ; // end time
    BarParam[BarIndex].Wb         = InputBarParam.Wb        ;
    BarParam[BarIndex].dWb        = InputBarParam.dWb       ;
    BarParam[BarIndex].Wbf        = InputBarParam.Wbf;
    BarParam[BarIndex].tdown      = InputBarParam.tdown;
    BarParam[BarIndex].tdamp      = InputBarParam.tdamp;
    BarParam[BarIndex].tbpx       = InputBarParam.tbpx;
    BarParam[BarIndex].phib0      = InputBarParam.phib;
    InitializeBarPositionAngle(BarIndex,InputBarParam.phib,dt);
    
    //// appendix A3 of Romeo-Gomez et al., 2011, MNRAS, 418, 1176
    // Gardner & Flynn, 2010, MNRAS, 405, 545
    if(InputBarParam.ab==InputBarParam.bb||InputBarParam.bb==InputBarParam.cb||InputBarParam.ab==InputBarParam.cb){
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr," Error: Set a != b ! = c\n");
        exit(1);
    }
    BarParam[BarIndex].ab         = InputBarParam.ab  ;
    BarParam[BarIndex].bb         = InputBarParam.bb  ;
    BarParam[BarIndex].cb         = InputBarParam.cb  ;
    BarParam[BarIndex].Mbar       = InputBarParam.Mbar;
    BarParam[BarIndex].Rb         = BarParam[BarIndex].ab;
    //FerrersBarNormalizedMass = 32.*PI*BarParam.ab*BarParam.bb*BarParam.cb/105.;
    //BarParam.rho0       = Rho0FerrersBar(BarParam.Mbar,0.0);
    C_Ferrers[BarIndex]           = 2.*PI*MWPOT_G
                                    *Rho0FerrersBar(BarIndex,BarParam[BarIndex].Mbar,0.0)*FerrersBarLongAxisLength(BarIndex,0.0)
                                    *FerrersBarShortAxisLength(BarIndex,0.0)*BarParam[BarIndex].cb;

    for(int i=0;i<4;i++)
        for(int j=0;j<4;j++)
            for(int k=0;k<4;k++)
                W_Ferrers[BarIndex][i][j][k] = 0.e0;
    SetFerrersInteriorWeights(BarIndex);
    
    if(MPIGetMyID() == MPI_ROOT_RANK){
        char ModelName[100];
        GetBarModelName(BarParam[BarIndex].BarModelID,ModelName);
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr,"  Bar = %s\n",ModelName);
        fprintf(stderr,"  t0 = %e Myr\n",BarParam[BarIndex].t0/MWPOT_MYR);
        fprintf(stderr,"  t1 = %f Myr\n",BarParam[BarIndex].t1/MWPOT_MYR);
        fprintf(stderr,"  te = %f Myr\n",BarParam[BarIndex].te/MWPOT_MYR);
        fprintf(stderr,"  Wb = %f km/s/kpc\n",BarParam[BarIndex].Wb/(MWPOT_KMS/MWPOT_KPC));
        fprintf(stderr,"  phib0 = %f deg\n",BarParam[BarIndex].phib0*RadToDeg);
        fprintf(stderr,"  phib  = %f deg\n",BarParam[BarIndex].phib*RadToDeg);
        if(BarParam[BarIndex].mode==ConstWb){
            fprintf(stderr,"  phib + Wb*te = %f deg\n",(BarParam[BarIndex].phib+BarParam[BarIndex].Wb*BarParam[BarIndex].te)*RadToDeg);
        }else if(BarParam[BarIndex].mode==LinearDownWb){
            fprintf(stderr,"  dWb = %f i.e. (Wi-Wf)/Wf\n",BarParam[BarIndex].dWb);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndex,BarParam[BarIndex].te,dt)*RadToDeg);
        }else if(BarParam[BarIndex].mode==ExpDownWb){
            fprintf(stderr,"  tdown= %f Gyr\n",BarParam[BarIndex].tdown/MWPOT_GYR);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndex,BarParam[BarIndex].te,dt)*RadToDeg);
        }else if(BarParam[BarIndex].mode==PeriodicWb){
            fprintf(stderr,"  dWb = %f \n",BarParam[BarIndex].dWb);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndex,BarParam[BarIndex].te,dt)*RadToDeg);
        }else{
            fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
            exit(1);
        }
        fprintf(stderr,"  Mb = %e Msun\n",BarParam[BarIndex].Mbar/MWPOT_MSUN);
        fprintf(stderr,"  Qm = %e Msun*kpc^2\n",QuadrupoleFerrersBar(BarIndex,BarParam[BarIndex].t1)/MWPOT_MSUN/SQ(MWPOT_KPC));
        fprintf(stderr,"  ab = %f kpc\n",BarParam[BarIndex].ab/MWPOT_KPC);
        fprintf(stderr,"  bb = %f kpc\n",BarParam[BarIndex].bb/MWPOT_KPC);
        fprintf(stderr,"  cb = %f kpc\n",BarParam[BarIndex].cb/MWPOT_KPC);
        //fprintf(stderr,"  rho0 = %f Msun/pc3\n",BarParam.rho0/(MWPOT_MSUN/CUBE(MWPOT_PC)));
        //fprintf(stderr,"  FerrersBarNormalizedMass = %e kpc^3\n",FerrersBarNormalizedMass/CUBE(MWPOT_KPC));
        fprintf(stderr,"  C_Ferrers = %e\n",C_Ferrers[BarIndex]);
        fprintf(stderr,"  sqrt(C_Ferrers/a) = %f km/s\n",sqrt(C_Ferrers[BarIndex]/BarParam[BarIndex].ab)/MWPOT_KMS);
    }

    return ;
}

static void FerrersEllipticIntegrals(double phi, double k, double *first, double *second){
    double s = sin(phi), s2 = SQ(s);
    double x = 1.-s2;
    // Let GSL handle the complete-integral limit and any arguments outside this branch.
    if(!(phi>=0. && phi<0.5*PI && k>=0. && k<1. && x>=DBL_EPSILON)){
        *first = IncompleteEllipticIntegralFirstKindF(phi,k);
        *second = IncompleteEllipticIntegralSecondKindE(phi,k);
        return;
    }

    // Carlson forms (DLMF 19.25.5 and 19.25.9), with the same order of operations as GSL.
    double y = 1.-SQ(k)*s2;
    double f = s*gsl_sf_ellint_RF(x,y,1.,GSL_PREC_DOUBLE);
    double rd = gsl_sf_ellint_RD(x,y,1.,GSL_PREC_DOUBLE);
    *first = f;
    *second = f - SQ(k)/3.*(s2*s)*rd;
}

static void FillFerrersWeights(double W[4][4][4], double a2, double b2, double c2,
                               double lamb, double phi, double kc){
    double delta = sqrt((a2+lamb)*(b2+lamb)*(c2+lamb));
    double Fince, Eince;
    FerrersEllipticIntegrals(phi,kc,&Fince,&Eince);

    // eq.(A15)
    W[0][0][0] = 2.*Fince/sqrt(a2-c2);
    // eq.(A16)
    W[1][0][0] = 2.*(Fince-Eince)/((a2-b2)*sqrt(a2-c2));
    // eq.(A18)
    W[0][0][1] = 2.*sqrt((b2+lamb)/((a2+lamb)*(c2+lamb)))/(b2-c2) - 2.*Eince/((b2-c2)*sqrt(a2-c2));
    // eq.(A19)
    W[0][1][0] = 2./delta - W[1][0][0] - W[0][0][1];

    // eq.(A20) of Pfenniger 1984; [1/kpc^5]
    W[1][1][0] = (W[0][1][0]-W[1][0][0])/(a2-b2);
    W[0][1][1] = (W[0][0][1]-W[0][1][0])/(b2-c2);
    W[1][0][1] = (W[1][0][0]-W[0][0][1])/(c2-a2);
    
    // [1/kpc^5]
    W[2][0][0] = (2./(delta*(a2+lamb)) - W[1][1][0] - W[1][0][1])/3.;
    W[0][2][0] = (2./(delta*(b2+lamb)) - W[0][1][1] - W[1][1][0])/3.;
    W[0][0][2] = (2./(delta*(c2+lamb)) - W[1][0][1] - W[0][1][1])/3.;
    
    // [1/kpc^7]
    W[1][1][1] = (W[1][1][0]-W[0][1][1])/(c2-a2);
    W[1][2][0] = (W[0][2][0]-W[1][1][0])/(a2-b2);
    W[0][1][2] = (W[0][0][2]-W[0][1][1])/(b2-c2);
    W[2][0][1] = (W[2][0][0]-W[1][0][1])/(c2-a2);
   
    // [1/kpc^7]
    // fixed sign error in coefficient W210, W021, W102 (by Vasiliev's SMILE reference)
    W[2][1][0] = -(W[2][0][0]-W[1][1][0])/(a2-b2);
    W[0][2][1] = -(W[0][2][0]-W[0][1][1])/(b2-c2);
    W[1][0][2] = -(W[0][0][2]-W[1][0][1])/(c2-a2);

    // [1/kpc^7]
    W[3][0][0] = (2./(delta*SQ(a2+lamb)) - W[2][1][0] - W[2][0][1])/5.;
    W[0][3][0] = (2./(delta*SQ(b2+lamb)) - W[0][2][1] - W[1][2][0])/5.;
    W[0][0][3] = (2./(delta*SQ(c2+lamb)) - W[1][0][2] - W[0][1][2])/5.;
}

static void SetFerrersInteriorWeights(const int BarIndex){
    FerrersInteriorWeights *interior = &ferrers_interior[BarIndex];
    double t = BarParam[BarIndex].t1;
    double ab = FerrersBarLongAxisLength(BarIndex,t);
    double bb = FerrersBarShortAxisLength(BarIndex,t);
    double a2 = SQ(ab), b2 = SQ(bb);
    double c2 = SQ(BarParam[BarIndex].cb);

    interior->valid = false;
    if(!(a2>b2 && b2>c2 && c2>0. && isfinite(a2))) return;
    double phi = asin(sqrt((a2-c2)/a2));
    double kc = sqrt((a2-b2)/(a2-c2));
    // Skip eager evaluation if the elliptic-integral arguments round to a singular limit.
    if(!(phi<0.5*PI && kc<1.)) return;

    FillFerrersWeights(interior->W,a2,b2,c2,0.,phi,kc);
    interior->a2 = a2;
    interior->b2 = b2;
    interior->c2 = c2;
    interior->valid = true;
}

double CalcCoefficientsForFerrersBar(const int BarIndex, double t, double x, double y, double z){
    double ab = FerrersBarLongAxisLength(BarIndex,t);
    double bb = FerrersBarShortAxisLength(BarIndex,t);
    double cb = BarParam[BarIndex].cb;
    double lamb = lamb_Ferrers(x,y,z,ab,bb,cb);
    double a2 = SQ(ab), b2 = SQ(bb), c2 = SQ(cb);

    // The mass can be changed independently of the weights.
    double rho0 = BarParam[BarIndex].Mbar/FerrersNormalizedMass(ab,bb,cb);
    C_Ferrers[BarIndex] = 2.*PI*MWPOT_G*rho0*ab*bb*cb;
    const FerrersInteriorWeights *interior = &ferrers_interior[BarIndex];
    if(lamb==0. && interior->valid && a2==interior->a2 && b2==interior->b2 && c2==interior->c2){
        memcpy(W_Ferrers[BarIndex],interior->W,sizeof interior->W);
        return lamb;
    }

    double phi = asin(sqrt((a2-c2)/(a2+lamb)));
    double kc = sqrt((a2-b2)/(a2-c2));
    if(b2<c2||isnan(lamb)){
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr," ERROR!!: lamb = %e: phi = %e kc = %e a2 = %e c2 = %e\n",lamb,phi,kc,a2,c2);
        fprintf(stderr," t = %e x,y,z = %e,%e,%e\n",t/MWPOT_YEAR,x/MWPOT_KPC,y/MWPOT_KPC,z/MWPOT_KPC);
        exit(1);
    }
    FillFerrersWeights(W_Ferrers[BarIndex],a2,b2,c2,lamb,phi,kc);
    return lamb;
}

double QuadrupoleFerrersBar(const int BarIndex, double t){
    // appendix A of Athanassoula et al., 2009, MNRAS, 394, 67
    double ab = FerrersBarLongAxisLength(BarIndex,t);
    double bb = FerrersBarShortAxisLength(BarIndex,t);
    return MtotFerrersBar(BarIndex)*(SQ(ab)-SQ(bb))/(5.+2.*FerrersIndex);
}

double MbarFromQuadrupoleFerrersBar(double ab, double bb, double Qb){
    return Qb*(5.+2.*FerrersIndex)/(SQ(ab)-SQ(bb));
}

void SetMtotFerrersBar(const int BarIndex, double rho0, double t){
    //BarParam[BarIndex].Mbar = Mbar;
    double ab = FerrersBarLongAxisLength(BarIndex,t);
    double bb = FerrersBarShortAxisLength(BarIndex,t);
    double FerrersBarNormalizedMass = FerrersNormalizedMass(ab,bb,BarParam[BarIndex].cb);
    BarParam[BarIndex].Mbar = FerrersBarNormalizedMass*rho0;
    return ;
}

double MtotFerrersBar(const int BarIndex){
    return BarParam[BarIndex].Mbar;
    // appendix A  of Athanassoula et al., 2009, MNRAS, 394, 67
    // appendix A3 of Romero-Gomez et al., 2011, MNRAS, 418, 1176
    // eq.(2) of Martinez-Barbosa et al. 2015, MNRAS, 446, 2474
    // for b = c
    //if(BarParam.bb!=BarParam.cb){
    //    fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
    //    fprintf(stderr," Ferrers Bar Error\n");
    //    exit(1);
    //}
    //double FerrersBarNormalizedMass = 32.*PI*BarParam.ab*BarParam.bb*BarParam.cb/105.;
    //return BarParam.rho0*FerrersBarNormalizedMass;
}

double Rho0FerrersBar(const int BarIndex, double Mbar, double t){
    // appendix A  of Athanassoula et al., 2009, MNRAS, 394, 67
    // appendix A3 of Romeo-Gomez et al., 2011, MNRAS, 418, 1176
    double ab = FerrersBarLongAxisLength(BarIndex,t);
    double bb = FerrersBarShortAxisLength(BarIndex,t);
    double FerrersBarNormalizedMass = FerrersNormalizedMass(ab,bb,BarParam[BarIndex].cb);
    return Mbar/FerrersBarNormalizedMass;
}

double RhoFerrersBar(const int BarIndex, double t, double x, double y, double z){
    double ab = FerrersBarLongAxisLength(BarIndex,t);
    double bb = FerrersBarShortAxisLength(BarIndex,t);
    double m2 = SQ(x/ab)+SQ(y/bb)+SQ(z/BarParam[BarIndex].cb);
    if(m2<=1.0) return Rho0FerrersBar(BarIndex,BarParam[BarIndex].Mbar,t)*pow(1.e0-m2,FerrersIndex);    
    else        return 0.e0;
}

double PotFerrersBar(const int BarIndex, double t, double x, double y, double z){
    // see eq(50)(51) of Vasiliev's SMILE reference
    if(FerrersIndex!=2){
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr," Ferrers Bar Error. Index != 2\n");
        exit(1);
    }
    double x2 = SQ(x);
    double y2 = SQ(y);
    double z2 = SQ(z);
    // eq.(A21) of Pfenniger 1984 (foe index=2)
    return -(W_Ferrers[BarIndex][0][0][0]-6.*x2*y2*z2*W_Ferrers[BarIndex][1][1][1]
            +x2*(x2*(3.*W_Ferrers[BarIndex][2][0][0]-x2*W_Ferrers[BarIndex][3][0][0])
                + 3.*(y2*(2.*W_Ferrers[BarIndex][1][1][0]-y2*W_Ferrers[BarIndex][1][2][0]-x2*W_Ferrers[BarIndex][2][1][0])-W_Ferrers[BarIndex][1][0][0]))
            +y2*(y2*(3.*W_Ferrers[BarIndex][0][2][0]-y2*W_Ferrers[BarIndex][0][3][0])
                + 3.*(z2*(2.*W_Ferrers[BarIndex][0][1][1]-z2*W_Ferrers[BarIndex][0][1][2]-y2*W_Ferrers[BarIndex][0][2][1])-W_Ferrers[BarIndex][0][1][0]))
            +z2*(z2*(3.*W_Ferrers[BarIndex][0][0][2]-z2*W_Ferrers[BarIndex][0][0][3])
                + 3.*(x2*(2.*W_Ferrers[BarIndex][1][0][1]-x2*W_Ferrers[BarIndex][2][0][1]-z2*W_Ferrers[BarIndex][1][0][2])-W_Ferrers[BarIndex][0][0][1]))
            )*C_Ferrers[BarIndex]/6.;
}

double ForceXFerrersBar(const int BarIndex, double t, double x, double y, double z){
    if(FerrersIndex!=2){
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr," Ferrers Bar Error. Index != 2\n");
        exit(1);
    }
    double x2 = SQ(x);
    double y2 = SQ(y);
    double z2 = SQ(z);
    // eq.(A22) of Pfenniger 1984 (for index=2) 
    return -(W_Ferrers[BarIndex][1][0][0]
            +x2*(x2*W_Ferrers[BarIndex][3][0][0]+2.*(y2*W_Ferrers[BarIndex][2][1][0]-W_Ferrers[BarIndex][2][0][0]))
            +y2*(y2*W_Ferrers[BarIndex][1][2][0]+2.*(z2*W_Ferrers[BarIndex][1][1][1]-W_Ferrers[BarIndex][1][1][0]))
            +z2*(z2*W_Ferrers[BarIndex][1][0][2]+2.*(x2*W_Ferrers[BarIndex][2][0][1]-W_Ferrers[BarIndex][1][0][1]))
            )*C_Ferrers[BarIndex]*x;
}

double ForceYFerrersBar(const int BarIndex, double t, double x, double y, double z){
    if(FerrersIndex!=2){
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr," Ferrers Bar Error. Index != 2\n");
        exit(1);
    }
    double x2 = SQ(x);
    double y2 = SQ(y);
    double z2 = SQ(z);
    // eq.(A22) of Pfenniger 1984 (for index=2) 
    return -(W_Ferrers[BarIndex][0][1][0]
            +x2*(x2*W_Ferrers[BarIndex][2][1][0]+2.*(y2*W_Ferrers[BarIndex][1][2][0]-W_Ferrers[BarIndex][1][1][0]))
            +y2*(y2*W_Ferrers[BarIndex][0][3][0]+2.*(z2*W_Ferrers[BarIndex][0][2][1]-W_Ferrers[BarIndex][0][2][0]))
            +z2*(z2*W_Ferrers[BarIndex][0][1][2]+2.*(x2*W_Ferrers[BarIndex][1][1][1]-W_Ferrers[BarIndex][0][1][1]))
            )*C_Ferrers[BarIndex]*y;
}

double ForceZFerrersBar(const int BarIndex, double t, double x, double y, double z){
    if(FerrersIndex!=2){
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr," Ferrers Bar Error. Index != 2\n");
        exit(1);
    }
    double x2 = SQ(x);
    double y2 = SQ(y);
    double z2 = SQ(z);
    // eq.(A22) of Pfenniger 1984 (for index=2) 
    return -(W_Ferrers[BarIndex][0][0][1]
            +x2*(x2*W_Ferrers[BarIndex][2][0][1]+2.*(y2*W_Ferrers[BarIndex][1][1][1]-W_Ferrers[BarIndex][1][0][1]))
            +y2*(y2*W_Ferrers[BarIndex][0][2][1]+2.*(z2*W_Ferrers[BarIndex][0][1][2]-W_Ferrers[BarIndex][0][1][1]))
            +z2*(z2*W_Ferrers[BarIndex][0][0][3]+2.*(x2*W_Ferrers[BarIndex][1][0][2]-W_Ferrers[BarIndex][0][0][2]))
            )*C_Ferrers[BarIndex]*z;
}

double ForceRFerrersBar(const int BarIndex, double t, double R, double phi, double z){
    if(FerrersIndex!=2){
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr," Ferrers Bar Error. Index != 2\n");
        exit(1);
    }
    double gamm = phi - BarPositionAngle(BarIndex,t,0.);
    double x_b  = R*cos(gamm);
    double y_b  = R*sin(gamm);
    double lamb = CalcCoefficientsForFerrersBar(BarIndex,t,x_b,y_b,z);
    return  ForceXFerrersBar(BarIndex,t,x_b,y_b,z)*cos(gamm) + ForceYFerrersBar(BarIndex,t,x_b,y_b,z)*sin(gamm);
}

double ForceAFerrersBar(const int BarIndex, double t, double R, double phi, double z){
    if(FerrersIndex!=2){
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr," Ferrers Bar Error. Index != 2\n");
        exit(1);
    }
    double gamm = phi - BarPositionAngle(BarIndex,t,0.);
    double x_b  = R*cos(gamm);
    double y_b  = R*sin(gamm);
    double lamb = CalcCoefficientsForFerrersBar(BarIndex,t,x_b,y_b,z);
    return -ForceXFerrersBar(BarIndex,t,x_b,y_b,z)*sin(gamm) + ForceYFerrersBar(BarIndex,t,x_b,y_b,z)*cos(gamm);
}

static inline void EvaluateFerrersBar(const int BarIndex, double t, double R, double phi, double z,
                                      double *rho, double *pot, double *a_R, double *a_phi, double *a_z){
    if(FerrersIndex!=2){
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr," Ferrers Bar Error. Index != 2\n");
        exit(1);
    }
    double gamm = phi - BarPositionAngle(BarIndex,t,0.);
    double cos_gamm = cos(gamm), sin_gamm = sin(gamm);
    double x_b = R*cos_gamm, y_b = R*sin_gamm;
    CalcCoefficientsForFerrersBar(BarIndex,t,x_b,y_b,z);
    double fx = ForceXFerrersBar(BarIndex,t,x_b,y_b,z);
    double fy = ForceYFerrersBar(BarIndex,t,x_b,y_b,z);
    *a_R   =  fx*cos_gamm + fy*sin_gamm;
    *a_phi = -fx*sin_gamm + fy*cos_gamm;
    *a_z   = ForceZFerrersBar(BarIndex,t,x_b,y_b,z);
    *pot   = PotFerrersBar(BarIndex,t,x_b,y_b,z);
    if(rho) *rho = RhoFerrersBar(BarIndex,t,x_b,y_b,z);
}

double PotAccFerrersBar(const int BarIndex, double t, double R, double phi, double z, double *pot, double *a_R, double *a_phi, double *a_z){
    EvaluateFerrersBar(BarIndex,t,R,phi,z,NULL,pot,a_R,a_phi,a_z);
    return 0;
}

double RhoPotAccFerrersBar(const int BarIndex, double t, double R, double phi, double z, double *rho, double *pot, double *a_R, double *a_phi, double *a_z){
    EvaluateFerrersBar(BarIndex,t,R,phi,z,rho,pot,a_R,a_phi,a_z);
    return 0;
}

void PotAccFerrersBarTotal(double t, double R, double phi, double z, double *pot, double *a_R, double *a_phi, double *a_z){
    //fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
    //exit(1);
    double p = 0.0, aR = 0.0, aA = 0.0, aZ = 0.0;
    *pot = *a_R = *a_phi = *a_z = 0.e0;
    for(int ib=0;ib<BAR_NUMB;ib++){
        if(BarParam[ib].BarModelID!=FerrersBarModel) continue;  // slot not initialised as a Ferrers bar
        PotAccFerrersBar(ib,t,R,phi,z,&p,&aR,&aA,&aZ);
        *pot   += p;
        *a_R   += aR;
        *a_phi += aA;
        *a_z   += aZ;
    }
    return ;
}

static double MrFerrersBarMonopoleBody(const int BarIndex, double m){
    return (0.5-(FerrersIndex/5.)*SQ(m)+(FerrersIndex*(FerrersIndex-1.)/14.)*SQ(m*m))*CUBE(m);
}

double RhoFerrersBarMonopole(const int BarIndex, double r){
    if(FerrersIndex!=2){
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr," Ferrers Bar Error. Index != 2\n");
        exit(1);
    }
    if(r<=FerrersBarLongAxisLength(BarIndex,0.e0)){
        double m = r/FerrersBarLongAxisLength(BarIndex,0.e0);
        double rho0 = BarParam[BarIndex].Mbar/(4.*PI*MrFerrersBarMonopoleBody(BarIndex,1.));
        return rho0*pow(1.-SQ(m),FerrersIndex)/CUBE(FerrersBarLongAxisLength(BarIndex,0.e0));
    }else
        return 0.e0;
}

double MrFerrersBarMonopole(const int BarIndex, double r){
    if(FerrersIndex!=2){
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr," Ferrers Bar Error. Index != 2\n");
        exit(1);
    }
    if(r<=FerrersBarLongAxisLength(BarIndex,0.e0)){
        double m = r/FerrersBarLongAxisLength(BarIndex,0.e0);
        double rho0 = BarParam[BarIndex].Mbar/(4.*PI*MrFerrersBarMonopoleBody(BarIndex,1.));
        return 4.*PI*rho0*MrFerrersBarMonopoleBody(BarIndex,m);
    }else
        return BarParam[BarIndex].Mbar; 
}

double ForceRFerrersBarMonopole(const int BarIndex, double r){
    if(FerrersIndex!=2){
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr," Ferrers Bar Error. Index != 2\n");
        exit(1);
    }
    return -MWPOT_G*MrFerrersBarMonopole(BarIndex,r)/SQ(r);
}


#if 1
//// Wegg & Gerhard 3D bar potential -- exponential profile
// ref. Ridley et al. MNRAS, (2017), 469, 2251
//  eq(6)(7)
static int ME_L_MAX = 6;
static int ME_M_MAX = 6;
static double RhoWeggGerhardBarSph(double r, double phi, double theta);
void InitializeBarPotentialWeggGerhard(const int BarIndex, StructDehnen2000 InputBarParam){

    double dt = 1.e-4*MWPOT_MYR;
    BarParam[BarIndex].BarModelID = InputBarParam.BarModelID;
    BarParam[BarIndex].mode       = InputBarParam.mode      ;
    BarParam[BarIndex].t0         = InputBarParam.t0        ;
    BarParam[BarIndex].t1         = InputBarParam.t1        ; // full amplitude time
    BarParam[BarIndex].te         = InputBarParam.te        ; // end time
    BarParam[BarIndex].Wb         = InputBarParam.Wb        ;
    BarParam[BarIndex].dWb        = InputBarParam.dWb       ;
    BarParam[BarIndex].Wbf        = InputBarParam.Wbf;
    BarParam[BarIndex].tdown      = InputBarParam.tdown;
    BarParam[BarIndex].tdamp      = InputBarParam.tdamp;
    BarParam[BarIndex].tbpx       = InputBarParam.tbpx;
    BarParam[BarIndex].phib0      = InputBarParam.phib;
    InitializeBarPositionAngle(BarIndex,InputBarParam.phib,dt);
    BarParam[BarIndex].ab         = InputBarParam.ab  ;
    BarParam[BarIndex].qb         = InputBarParam.qb  ;
    BarParam[BarIndex].rho0       = InputBarParam.rho0;

    if(MPIGetMyID() == MPI_ROOT_RANK){
        char ModelName[100];
        GetBarModelName(BarParam[BarIndex].BarModelID,ModelName);
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr,"  Bar = %s\n",ModelName);
        fprintf(stderr,"  t0 = %e Myr\n",BarParam[BarIndex].t0/MWPOT_MYR);
        fprintf(stderr,"  t1 = %f Myr\n",BarParam[BarIndex].t1/MWPOT_MYR);
        fprintf(stderr,"  te = %f Myr\n",BarParam[BarIndex].te/MWPOT_MYR);
        fprintf(stderr,"  Wb = %f km/s/kpc\n",BarParam[BarIndex].Wb/(MWPOT_KMS/MWPOT_KPC));
        fprintf(stderr,"  phib0 = %f deg\n",BarParam[BarIndex].phib0*RadToDeg);
        fprintf(stderr,"  phib  = %f deg\n",BarParam[BarIndex].phib*RadToDeg);
        if(BarParam[BarIndex].mode==ConstWb){
            fprintf(stderr,"  phib + Wb*te = %f deg\n",(BarParam[BarIndex].phib+BarParam[BarIndex].Wb*BarParam[BarIndex].te)*RadToDeg);
        }else if(BarParam[BarIndex].mode==LinearDownWb){
            fprintf(stderr,"  dWb = %f i.e. (Wi-Wf)/Wf\n",BarParam[BarIndex].dWb);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndex,BarParam[BarIndex].te,dt)*RadToDeg);
        }else if(BarParam[BarIndex].mode==ExpDownWb){
            fprintf(stderr,"  tdown= %f Gyr\n",BarParam[BarIndex].tdown/MWPOT_GYR);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndex,BarParam[BarIndex].te,dt)*RadToDeg);
        }else if(BarParam[BarIndex].mode==PeriodicWb){
            fprintf(stderr,"  dWb = %f \n",BarParam[BarIndex].dWb);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndex,BarParam[BarIndex].te,dt)*RadToDeg);
        }else{
            fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
            exit(1);
        }
        fprintf(stderr,"  ab = %f kpc\n",BarParam[BarIndex].ab/MWPOT_KPC);
        fprintf(stderr,"  qb = %f \n",BarParam[BarIndex].qb);
        fprintf(stderr,"  rho0 = %f Msun/pc3\n",BarParam[BarIndex].rho0/(MWPOT_MSUN/CUBE(MWPOT_PC)));
    }

    // for multipole expansion
    double dphi = 2.*PI/100.; 
    double dcos = 2./100.;
    double dlnrad = 0.02;
    double rlim[] = {1.*MWPOT_PC,20.*MWPOT_KPC};
    if(MPIGetMyID() == MPI_ROOT_RANK){
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr,"  (Lmax,M_max) = (%d,%d)\n",ME_L_MAX,ME_M_MAX);
        fprintf(stderr,"  (dlnrad,dphi,dcos) = (%f,%f,%f)\n",dlnrad,dphi,dcos);
    }
    //ResetMultipoleExpansion();
    InitializeMultipoleExpansion(ME_L_MAX,MIN(ME_M_MAX,ME_L_MAX),rlim,dlnrad,dphi,dcos,&RhoWeggGerhardBarSph);

    return ;
}

static double RhoWeggGerhardBarFrame(const int BarIndex, double xb, double yb, double zb){
    // eq.(6) Ridley et al. (2017), in the frame co-rotating with the bar
    return BarParam[BarIndex].rho0*exp(-sqrt(SQ(xb)+(SQ(yb)+SQ(zb))/SQ(BarParam[BarIndex].qb))/BarParam[BarIndex].ab);
}
double RhoWeggGerhardBar(const int BarIndex, double t, double R, double phi, double z){
    if(BarIndex!=0){
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        exit(1);
    }
    double gamm = phi - BarPositionAngle(BarIndex,t,0.);
    return RhoWeggGerhardBarFrame(BarIndex,R*cos(gamm),R*sin(gamm),z);
}

double RhoWeggGerhardDoubleExpBar(const int BarIndex, double t, double R, double phi, double z){
    if(BarIndex!=0){
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        exit(1);
    }
    // eq.(A3) Sormani et al. (2019)
    double gamm = phi - BarPositionAngle(BarIndex,t,0.);
    double xb   = R*cos(gamm);
    double yb   = R*sin(gamm);
    double zb   = z;
    double a    = sqrt(SQ(xb)+(SQ(yb)+SQ(zb))/SQ(BarParam[BarIndex].qb)); 
    return (16.*MWPOT_MSUN/CUBE(MWPOT_PC))*exp(-a/(0.3*MWPOT_KPC))
          +( 3.*MWPOT_MSUN/CUBE(MWPOT_PC))*exp(-a/(1.0*MWPOT_KPC));
}

static double RhoWeggGerhardBarSph(double r, double phi, double theta){
    // Spherical polar coordinates in the bar frame: RhoPotAccWeggGerhardBar()
    // evaluates the expansion at phi - BarPositionAngle(t), so the tabulated
    // density must have its major axis at phi = 0.
    int BarIndex = 0;
    double R = r*sin(theta);
    return RhoWeggGerhardBarFrame(BarIndex,R*cos(phi),R*sin(phi),r*cos(theta));
}

void RhoPotAccWeggGerhardBar(const int BarIndex, double t, double R, double phi, double z, double *rho, double *pot, double *a_R, double *a_phi, double *a_z){
    if(BarIndex!=0){
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        exit(1);
    }
    double gamm = phi - BarPositionAngle(BarIndex,t,0.);
    double xb   = R*cos(gamm);
    double yb   = R*sin(gamm);
    double zb   = z;
    double r    = sqrt(SQ(R)+SQ(zb));
    double the  = (r>0.e0) ? acos(z/r) : 0.5*PI;    // any direction at the centre
    double s = (r>0.e0) ? R/r : 1.e0, c = (r>0.e0) ? z/r : 0.e0;
    double rho_me, pot_me, a_me_rad, a_me_phi, a_me_the;
    double rho_l, pot_l, a_rad_l, a_phi_l, a_the_l;
    rho_me = pot_me = a_me_rad = a_me_phi = a_me_the = 0.e0;
#if 0
    //PotAccME(t,r,gamm,the,&rho_me,&pot_me,&a_me_rad,&a_me_phi,&a_me_the);
    for(int l=0; l<=ME_L_MAX; l++){
        for(int m=-MIN(l,ME_M_MAX); m<=MIN(l,ME_M_MAX); m++){
            PotAccMEComponent(l,m,r,gamm,the,&rho_l,&pot_l,&a_rad_l,&a_phi_l,&a_the_l);
            rho_me   += rho_l;
            pot_me   += pot_l;
            a_me_rad += a_rad_l;
            a_me_phi += a_phi_l;
            a_me_the += a_the_l;
        }
    }
#else
    double amp = GetBarAmp(xi_t(BarIndex,t))*GetBarDamp(BarIndex,t);
    for(int m=-ME_M_MAX; m<=ME_M_MAX; m++){
        PotAccMEComponentAzimuthalMoment(m,r,gamm,the,&rho_l,&pot_l,&a_rad_l,&a_phi_l,&a_the_l);
        if(m!=0){
            rho_l   *= amp;
            pot_l   *= amp;
            a_rad_l *= amp;
            a_phi_l *= amp;
            a_the_l *= amp;
        }
        rho_me   += rho_l;
        pot_me   += pot_l;
        a_me_rad += a_rad_l;
        a_me_phi += a_phi_l;
        a_me_the += a_the_l;
    }
#endif
    *rho   = rho_me;
    *pot   = pot_me;
    *a_R   = a_me_rad*s + a_me_the*c;
    *a_phi = a_me_phi;
    *a_z   = a_me_rad*c - a_me_the*s;
    return ;
}

#endif


#if 1
//// McGough's 3D bar potential -- exponential profile 
// ref. McGough et al. MNRAS, (2020), 493, 2676
enum { MCGOUGH_QUADRATURE_ORDER = 40 };
static struct {
    double nodes[MCGOUGH_QUADRATURE_ORDER], weights[MCGOUGH_QUADRATURE_ORDER];
} McGoughQuadrature[BAR_NUMB];
static double sigma_b[BAR_NUMB];
static double fact_McGough[BAR_NUMB]; // = 0.e0;
static double log_rho_McGough[BAR_NUMB];
static void CheckMcGouchBar(const int BarIndex);

static void SetMcGoughNormalization(int index){
    const StructDehnen2000 *bar = &BarParam[index];
    const double needle_norm = -2.*bar->bb*expm1(-bar->ab/bar->bb);
    fact_McGough[index] = MWPOT_G*bar->Mbar/needle_norm;
    log_rho_McGough[index] = bar->Mbar==0. ? -INFINITY :
        log(fabs(bar->Mbar))-log(needle_norm)-log(bar->qb)-3.*log(sqrt(2.*PI)*sigma_b[index]);
}

void InitializeBarPotentialMcGough(const int BarIndex, StructDehnen2000 InputBarParam){
    const char *error = McGoughParameterError(&InputBarParam);
    if(error){
        fprintf(stderr,"%s: %s\n",__func__,error);
        return;
    }

    double dt = 1.e-4*MWPOT_MYR;
    BarParam[BarIndex].BarModelID = McGoughBarModel;
    BarParam[BarIndex].mode       = InputBarParam.mode      ;
    BarParam[BarIndex].t0         = InputBarParam.t0        ;
    BarParam[BarIndex].t1         = InputBarParam.t1        ; // full amplitude time
    BarParam[BarIndex].te         = InputBarParam.te        ; // end time
    BarParam[BarIndex].Wb         = InputBarParam.Wb        ;
    BarParam[BarIndex].Rb         = InputBarParam.ab        ;
    BarParam[BarIndex].dWb        = InputBarParam.dWb       ;
    BarParam[BarIndex].Wbf        = InputBarParam.Wbf;
    BarParam[BarIndex].tdown      = InputBarParam.tdown;
    BarParam[BarIndex].tdamp      = InputBarParam.tdamp;
    BarParam[BarIndex].tbpx       = InputBarParam.tbpx;
    BarParam[BarIndex].phib0      = InputBarParam.phib;
    InitializeBarPositionAngle(BarIndex,InputBarParam.phib,dt);
    
    BarParam[BarIndex].Mbar       = InputBarParam.Mbar;
    BarParam[BarIndex].ab         = InputBarParam.ab  ;   // 2.8887 kpc; length of the bar
    BarParam[BarIndex].bb         = InputBarParam.bb  ;   // 0.3513 kpc; rate of exp decay along the major axis
    BarParam[BarIndex].qb         = InputBarParam.qb  ;   // 0.9307; flattening parameter q = sqrt(1-eps^2), eps = 0.3657
    BarParam[BarIndex].sigma2     = InputBarParam.sigma2; // (0.1865 kpc)^2
    sigma_b[BarIndex]             = sqrt(BarParam[BarIndex].sigma2);

    SetMcGoughNormalization(BarIndex);
    gsl_integration_glfixed_table *rule = gsl_integration_glfixed_table_alloc(MCGOUGH_QUADRATURE_ORDER);
    if(!rule){
        fprintf(stderr,"%s: cannot allocate the quadrature rule\n",__func__);
        exit(EXIT_FAILURE);
    }
    for(int i=0; i<MCGOUGH_QUADRATURE_ORDER; i++)
        gsl_integration_glfixed_point(0.,1.,i,&McGoughQuadrature[BarIndex].nodes[i],
                                      &McGoughQuadrature[BarIndex].weights[i],rule);
    gsl_integration_glfixed_table_free(rule);
    
    if(MPIGetMyID() == MPI_ROOT_RANK){
        char ModelName[100];
        GetBarModelName(BarParam[BarIndex].BarModelID,ModelName);
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr,"  Bar = %s\n",ModelName);
        fprintf(stderr,"  t0 = %e Myr\n",BarParam[BarIndex].t0/MWPOT_MYR);
        fprintf(stderr,"  t1 = %f Myr\n",BarParam[BarIndex].t1/MWPOT_MYR);
        fprintf(stderr,"  te = %f Myr\n",BarParam[BarIndex].te/MWPOT_MYR);
        fprintf(stderr,"  Wb = %f km/s/kpc\n",BarParam[BarIndex].Wb/(MWPOT_KMS/MWPOT_KPC));
        fprintf(stderr,"  phib = %f deg\n",BarParam[BarIndex].phib*RadToDeg);
        if(BarParam[BarIndex].mode==ConstWb){
            fprintf(stderr,"  phib + Wb*te = %f deg\n",(BarParam[BarIndex].phib+BarParam[BarIndex].Wb*BarParam[BarIndex].te)*RadToDeg);
        }else if(BarParam[BarIndex].mode==LinearDownWb){
            fprintf(stderr,"  dWb = %f i.e. (Wi-Wf)/Wf\n",BarParam[BarIndex].dWb);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndex,BarParam[BarIndex].te,dt)*RadToDeg);
        }else if(BarParam[BarIndex].mode==ExpDownWb){
            fprintf(stderr,"  tdown= %f Gyr\n",BarParam[BarIndex].tdown/MWPOT_GYR);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndex,BarParam[BarIndex].te,dt)*RadToDeg);
        }else if(BarParam[BarIndex].mode==PeriodicWb){
            fprintf(stderr,"  dWb = %f \n",BarParam[BarIndex].dWb);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndex,BarParam[BarIndex].te,dt)*RadToDeg);
        }else{
            fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
            exit(1);
        }
        fprintf(stderr,"  Mbar  = %e Msun\n",BarParam[BarIndex].Mbar/MWPOT_MSUN);
        fprintf(stderr,"  a     = %f kpc \n",BarParam[BarIndex].ab/MWPOT_KPC);
        fprintf(stderr,"  b     = %f kpc \n",BarParam[BarIndex].bb/MWPOT_KPC);
        fprintf(stderr,"  q     = %f \n",BarParam[BarIndex].qb);
        fprintf(stderr,"  sigma = %f kpc \n",sigma_b[BarIndex]/MWPOT_KPC);
        fprintf(stderr,"  sigm2 = %f kpc2 \n",BarParam[BarIndex].sigma2/SQ(MWPOT_KPC));
        fprintf(stderr,"  fact  = %f km/s\n",sqrt(fact_McGough[BarIndex])/MWPOT_KMS);
        fprintf(stderr,"  Integration: Gauss-Legendre (%d points)\n",MCGOUGH_QUADRATURE_ORDER);

        CheckMcGouchBar(BarIndex);
    }
//#ifdef USE_MPI
//    MPI_Barrier(MPI_COMM_WORLD);
//#endif
    
    return ;
}

static double McGoughShiftIntegral(int index, double x, double k, bool reflect,
                                  double *moment, double *log_peak){
    const StructDehnen2000 *bar = &BarParam[index];
    const double *nodes = McGoughQuadrature[index].nodes;
    const double *weights = McGoughQuadrature[index].weights;
    const double a = bar->ab, inv_b = 1./bar->bb, k2 = SQ(k);
    // Find the peak on the positive half of the needle. With reflection,
    // x is nonnegative, so the same peak bounds the reflected contribution.
    const double peak = k2*x>inv_b ? fmin(a,x-inv_b/k2) : 0.;
    const double slope = peak>0. && peak<a ? 0. : inv_b-k2*(x-peak);
    *log_peak = -peak*inv_b-0.5*SQ(k*(x-peak));

    // Truncate the tails past ten Gaussian widths or a decrease of exp(-40).
    double width = fmin(a,10./k);
    if(fabs(slope)*width>40.)
        width = 40./fabs(slope);
    const double lower_offset = -fmin(peak,width);
    const double span = fmin(a-peak,width)-lower_offset;
    double integral = 0., first_moment = 0.;
    for(int j=0; j<MCGOUGH_QUADRATURE_ORDER; j++){
        const double offset = lower_offset+span*nodes[j];
        const double s = peak+offset;
        const double positive = weights[j]*exp(-slope*offset-0.5*SQ(k*offset));
        if(moment){
            // expm1 preserves the difference of opposite shifts near the short axis.
            const double opposite_exponent = -2.*k2*x*s;
            const double difference = -positive*expm1(opposite_exponent);
            first_moment += s*difference;
            integral += 2.*positive-difference;
        }else if(reflect){
            integral += positive*(1.+exp(-2.*k2*x*s));
        }else{
            integral += positive;
        }
    }
    if(moment) *moment = span*first_moment;
    return span*integral;
}

static void McGoughDiagnosticProfiles(int index, double x, double *g, double *gs, double *ga){
    const double sigma = sigma_b[index];
    const double log_scale = -0.5*SQ(sigma/BarParam[index].bb);
    // Completing the square in eq. (10) gives a Gaussian convolved over the
    // positive half of the needle, with an overall exp(log_scale) factor.
    // The normalized Gaussian integrates to 2 over both halves combined.
    if(exp(log(2.)+log_scale)==0.){
        *g = *gs = *ga = 0.;
        return;
    }
    double log_peak, reflected_log_peak;
    const double integral = McGoughShiftIntegral(index,x,1./sigma,false,NULL,&log_peak);
    const double reflected = McGoughShiftIntegral(index,-x,1./sigma,false,NULL,&reflected_log_peak);
    const double log_g = log_peak+log(integral);
    const double log_reflected = reflected_log_peak+log(reflected);
    const double log_norm = log_scale+log(sqrt(2./PI)/sigma);
    *g = exp(log_norm+log_g);

    // Combine the two convolutions before rounding to linear-space doubles.
    if(log_g==log_reflected){
        *gs = exp(log_norm+log_g+log(2.));
        *ga = 0.;
    }else{
        const double log_larger = log_norm+fmax(log_g,log_reflected);
        const double difference = log_g-log_reflected;
        const double log_ratio = -fabs(difference);
        *gs = exp(log_larger+log1p(exp(log_ratio)));
        *ga = copysign(exp(log_larger+log(-expm1(log_ratio))),difference);
    }
}

static void EvaluateMcGoughBar(int index, double t, double R, double phi, double z,
                              double *pot, double *a_R, double *a_phi, double *a_z){
    const StructDehnen2000 *bar = &BarParam[index];
    const double log_amplitude = GetBarLogAmplitude(index,t);
    if(log_amplitude==-INFINITY || bar->Mbar==0.){
        if(pot)   *pot = 0.;
        if(a_R)   *a_R = 0.;
        if(a_phi) *a_phi = 0.;
        if(a_z)   *a_z = 0.;
        return;
    }
    const double *nodes = McGoughQuadrature[index].nodes;
    const double *weights = McGoughQuadrature[index].weights;
    const double phase = phi-BarPositionAngle(index,t,0.);
    const double cosine = cos(phase), sine = sin(phase);
    const double signed_x = R*cosine, x = fabs(signed_x), y = R*sine;
    const double sigma = sigma_b[index];
    const double q = bar->qb;
    const bool oblate = q<1., prolate = q>1.;
    const double eccentricity = oblate ? sqrt((1.-q)*(1.+q)) : sqrt(q-1.)*sqrt(q+1.);
    const bool need_moment = a_R || a_phi;

    // Eq. (16): convolve the Gaussian field over shifts in [-a,a].
    // Beyond ten Gaussian widths the m-integrand is suppressed by at least exp(-50).
    const double distance = hypot(hypot(fmax(0.,x-bar->ab),y),z/fmax(1.,q));
    const double m_max = distance>10.*sigma ? 10.*sigma/distance : 1.;
    // For an oblate Gaussian, use m=tanh(u)/eccentricity. The logarithmic
    // coordinate resolves the narrow vertical-force layer near m=1.
    double upper = m_max;
    if(oblate){
        const double endpoint = eccentricity*m_max;
        if(endpoint<0.5){
            upper = atanh(endpoint);
        }else{
            // Keep the endpoint's sech(u) even when eccentricity rounds to one.
            const double shape_root = hypot(sqrt((1.-m_max)*(1.+m_max)),q*m_max);
            upper = log1p(endpoint)-log(shape_root);
        }
    }else if(prolate){
        // m=sinh(u)/eccentricity resolves the peak near m=0 and
        // absorbs sqrt(1+(eccentricity*m)^2) into the Jacobian.
        upper = asinh(eccentricity*m_max);
    }
    // Bound each panel's span in the logarithmic coordinate.
    const int panels = MAX(1,(int)ceil(upper/4.));
    const double step = upper/panels;
    const double jacobian = eccentricity>0. ? step/eccentricity : step;
    double potential = 0., radial = 0., azimuthal = 0., vertical = 0.;
    for(int panel=0; panel<panels; panel++){
        for(int i=0; i<MCGOUGH_QUADRATURE_ORDER; i++){
            const double node = nodes[i];
            const double u = step*(panel+SQ(node)*(3.-2.*node));
            double m = u, shape_root = 1.;
            if(oblate){
                m = tanh(u)/eccentricity;
                // sech(u), without forming cosh(u) or squaring a tiny q.
                const double shrink = exp(log(2.)-u);
                shape_root = shrink/(1.+0.25*SQ(shrink));
            }else if(prolate){
                m = sinh(u)/eccentricity;
                shape_root = cosh(u);
            }
            const double height = z/shape_root;
            const double k = m/sigma, k2 = SQ(k);
            double weight = weights[i]*jacobian*(6.*node*(1.-node))*exp(-0.5*(SQ(k*y)+SQ(k*height)));
            if(weight==0.) continue;

            double moment = 0., log_peak;
            const double integral = McGoughShiftIntegral(index,x,k,true,need_moment ? &moment : NULL,&log_peak);
            weight *= exp(log_peak);
            moment = copysign(moment,signed_x);
            const double planar_weight = oblate ? weight*shape_root : weight;
            // The oblate Jacobian cancels one factor of 1/sech(u) in a_z.
            if(a_z)   vertical  += (oblate ? weight : planar_weight/shape_root)*k2*integral*height;
            if(pot)   potential += planar_weight*integral;
            if(a_R)   radial    += planar_weight*k2*(R*integral-cosine*moment);
            if(a_phi) azimuthal += planar_weight*k2*moment;
        }
    }
    const double scale = -fact_McGough[index]*sqrt(2./PI)/sigma;
    // Apply the amplitude in two factors so damping cannot underflow before the field.
    const double half_amplitude = exp(0.5*log_amplitude);
    if(pot)   *pot   = (scale*potential*half_amplitude)*half_amplitude;
    if(a_R)   *a_R   = (scale*radial*half_amplitude)*half_amplitude;
    if(a_phi) *a_phi = (scale*sine*azimuthal*half_amplitude)*half_amplitude;
    if(a_z)   *a_z   = (scale*vertical*half_amplitude)*half_amplitude;
}

double RhoMcGoughBar(int index, double t, double R, double phi, double z){
    // Eq. (12) as a direct convolution of the Gaussian density and the needle.
    const StructDehnen2000 *bar = &BarParam[index];
    const double log_amplitude = GetBarLogAmplitude(index,t);
    if(log_amplitude==-INFINITY || bar->Mbar==0.) return 0.;
    const double phase = phi-BarPositionAngle(index,t,0.);
    const double x = fabs(R*cos(phase)), y = R*sin(phase);
    const double sigma = sigma_b[index];
    double log_peak;
    const double integral = McGoughShiftIntegral(index,x,1./sigma,true,NULL,&log_peak);
    const double transverse = -0.5*(SQ(y/sigma)+SQ(z/bar->qb/sigma));
    // Combine the normalization and all exponents before rounding the density.
    const double log_density = log_rho_McGough[index]+log(integral)+log_peak+transverse+log_amplitude;
    return copysign(exp(log_density),bar->Mbar);
}

void PotAccMcGoughBar(int index, double t, double R, double phi, double z,
                     double *pot, double *a_R, double *a_phi, double *a_z){
    EvaluateMcGoughBar(index,t,R,phi,z,pot,a_R,a_phi,a_z);
}

double PotMcGoughBar(int index, double t, double R, double phi, double z){
    double pot;
    EvaluateMcGoughBar(index,t,R,phi,z,&pot,NULL,NULL,NULL);
    return pot;
}

double ForceRMcGoughBar(int index, double t, double R, double phi, double z){
    double a_R;
    EvaluateMcGoughBar(index,t,R,phi,z,NULL,&a_R,NULL,NULL);
    return a_R;
}

double ForceAMcGoughBar(int index, double t, double R, double phi, double z){
    double a_phi;
    EvaluateMcGoughBar(index,t,R,phi,z,NULL,NULL,&a_phi,NULL);
    return a_phi;
}

double ForceZMcGoughBar(int index, double t, double R, double phi, double z){
    double a_z;
    EvaluateMcGoughBar(index,t,R,phi,z,NULL,NULL,NULL,&a_z);
    return a_z;
}

double RhoPotAccMcGoughBar(int index, double t, double R, double phi, double z,
                          double *rho, double *pot, double *a_R, double *a_phi, double *a_z){
    EvaluateMcGoughBar(index,t,R,phi,z,pot,a_R,a_phi,a_z);
    *rho = RhoMcGoughBar(index,t,R,phi,z);
    return 0.;
}

static void CheckMcGouchBar(const int BarIndex){
    // Retain the filename used by existing diagnostic scripts.
    FILE *out_check = fopen("CheckMcGouchBar_SIMP.dat","w");
    if(!out_check) return;
    double t = BarParam[BarIndex].te;
    double rho, pot, a_R, a_phi, a_z;
    for(int i=0;i<1000;i++){
        double dx  = 2.*BarParam[BarIndex].ab/1000;
        double x   = -BarParam[BarIndex].ab + i*dx;
        double R   = fabs(x);
        double phi = BarParam[BarIndex].phib0;
        double z   = 0.e0;
        RhoPotAccMcGoughBar(BarIndex,t,R,phi,z,&rho,&pot,&a_R,&a_phi,&a_z);
        double g, gs, ga;
        McGoughDiagnosticProfiles(BarIndex,x,&g,&gs,&ga);
        fprintf(out_check,"%e ",x/MWPOT_KPC);
        fprintf(out_check,"%e %e %e ",g,gs,ga);
        fprintf(out_check,"%e ",rho/(MWPOT_MSUN/CUBE(MWPOT_PC)));   // Msun/pc^3
        fprintf(out_check,"%e ",pot/SQ(MWPOT_KMS));   // (km/s)^2
        fprintf(out_check,"%e %e %e ",a_R,a_phi,a_z);   // (km/s)^2/kpc
        fprintf(out_check,"%e ",sqrt(-R*a_R)/MWPOT_KMS);   // km/s
        RhoPotAccMcGoughBar(BarIndex,t,R,phi+0.5*PI,z,&rho,&pot,&a_R,&a_phi,&a_z);
        fprintf(out_check,"%e ",rho/(MWPOT_MSUN/CUBE(MWPOT_PC)));   // Msun/pc^3
        fprintf(out_check,"%e ",pot/SQ(MWPOT_KMS));   // (km/s)^2
        fprintf(out_check,"%e %e %e ",a_R,a_phi,a_z);   // (km/s)^2/kpc
        fprintf(out_check,"%e ",sqrt(-R*a_R)/MWPOT_KMS);   // km/s
        fprintf(out_check,"\n");
    }
    fclose(out_check);
    return ;
}
#endif


//// Williams & Evans 3D bar potential -- flattish profile (early-type bar)
// ref. Williams & Evans MNRAS,(2020), 469, 4414
static double fact_Williams_rho[BAR_NUMB]; // = 0.e0;
static double fact_Williams_pot[BAR_NUMB]; // = 0.e0;
static void SetWilliamsEvansNormalization(int index){
    const StructDehnen2000 *bar = &BarParam[index];
    fact_Williams_rho[index] = SQ(bar->V0)/(8.*PI*MWPOT_G*bar->ab);
    fact_Williams_pot[index] = SQ(bar->V0)/(4.*bar->ab);
}

void InitializeBarPotentialWilliamsEvans(const int BarIndex, StructDehnen2000 InputBarParam){
    const char *error = WilliamsEvansParameterError(&InputBarParam);
    if(error){
        fprintf(stderr,"%s: %s\n",__func__,error);
        return;
    }

    // ref -- void InitializeBarPotentialMcGough(StructDehnen2000 InputBarParam);
    double dt = 1.e-4*MWPOT_MYR;
    BarParam[BarIndex].BarModelID = WilliamsBarModel;
    BarParam[BarIndex].mode       = InputBarParam.mode      ;
    BarParam[BarIndex].t0         = InputBarParam.t0        ;
    BarParam[BarIndex].t1         = InputBarParam.t1        ; // full amplitude time
    BarParam[BarIndex].te         = InputBarParam.te        ; // end time
    BarParam[BarIndex].Wb         = InputBarParam.Wb        ;
    BarParam[BarIndex].Rb         = InputBarParam.Rb        ;
    BarParam[BarIndex].dWb        = InputBarParam.dWb       ;
    BarParam[BarIndex].Wbf        = InputBarParam.Wbf;
    BarParam[BarIndex].tdown      = InputBarParam.tdown;
    BarParam[BarIndex].tdamp      = InputBarParam.tdamp;
    BarParam[BarIndex].tbpx       = InputBarParam.tbpx;
    BarParam[BarIndex].phib0      = InputBarParam.phib;
    InitializeBarPositionAngle(BarIndex,InputBarParam.phib,dt);
    
    BarParam[BarIndex].V0         = InputBarParam.V0;
    BarParam[BarIndex].ab         = InputBarParam.ab;   // half length of the bar
    BarParam[BarIndex].qb         = InputBarParam.qb;   // flattening parameter q
    
    SetWilliamsEvansNormalization(BarIndex);
    
    if(MPIGetMyID() == MPI_ROOT_RANK){
        char ModelName[100];
        GetBarModelName(BarParam[BarIndex].BarModelID,ModelName);
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr,"  Bar = %s\n",ModelName);
        fprintf(stderr,"  t0 = %e Myr\n",BarParam[BarIndex].t0/MWPOT_MYR);
        fprintf(stderr,"  t1 = %f Myr\n",BarParam[BarIndex].t1/MWPOT_MYR);
        fprintf(stderr,"  te = %f Myr\n",BarParam[BarIndex].te/MWPOT_MYR);
        fprintf(stderr,"  Wb = %f km/s/kpc\n",BarParam[BarIndex].Wb/(MWPOT_KMS/MWPOT_KPC));
        fprintf(stderr,"  phib = %f deg\n",BarParam[BarIndex].phib*RadToDeg);
        if(BarParam[BarIndex].mode==ConstWb){
            fprintf(stderr,"  phib + Wb*te = %f deg\n",(BarParam[BarIndex].phib+BarParam[BarIndex].Wb*BarParam[BarIndex].te)*RadToDeg);
        }else if(BarParam[BarIndex].mode==LinearDownWb){
            fprintf(stderr,"  dWb = %f i.e. (Wi-Wf)/Wf\n",BarParam[BarIndex].dWb);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndex,BarParam[BarIndex].te,dt)*RadToDeg);
        }else if(BarParam[BarIndex].mode==ExpDownWb){
            fprintf(stderr,"  tdown= %f Gyr\n",BarParam[BarIndex].tdown/MWPOT_GYR);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndex,BarParam[BarIndex].te,dt)*RadToDeg);
        }else if(BarParam[BarIndex].mode==PeriodicWb){
            fprintf(stderr,"  dWb = %f \n",BarParam[BarIndex].dWb);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndex,BarParam[BarIndex].te,dt)*RadToDeg);
        }else{
            fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
            exit(1);
        }
        fprintf(stderr,"  V0    = %f km/s\n",BarParam[BarIndex].V0/MWPOT_KMS);
        fprintf(stderr,"  a     = %f kpc \n",BarParam[BarIndex].ab/MWPOT_KPC);
        fprintf(stderr,"  q     = %f \n",BarParam[BarIndex].qb);
        fprintf(stderr,"  fact_rho = %e \n",fact_Williams_rho[BarIndex]);
        fprintf(stderr,"  fact_pot = %e \n",fact_Williams_pot[BarIndex]);
    }

    return ;
}

enum WilliamsEvansQuantity{
    WilliamsEvansDensity, WilliamsEvansPotential,
    WilliamsEvansRadial, WilliamsEvansAzimuthal, WilliamsEvansVertical
};

static const double WilliamsEvansPotentialOffset = 49.481059088356339;

// Positive nodes of the 12-point Gauss-Legendre rule. Each node is evaluated
// at both shifts to average the logarithmic kernel over the whole needle.
static const double WilliamsEvansRule[][2] = {
    {0.12523340851146891, 0.24914704581340279},
    {0.36783149899818019, 0.23349253653835481},
    {0.58731795428661745, 0.20316742672306592},
    {0.76990267419430469, 0.16007832854334623},
    {0.90411725637047486, 0.10693932599531843},
    {0.98156063424671925, 0.04717533638651183},
};

static double WilliamsEvansDensityWeight(double q, double inv_q2, double core, double y, double z){
    const double polar = q<1. ? fma(2.*q,q,-1.)*inv_q2 : 2.-inv_q2;
    return (2.+inv_q2)*SQ(core)+inv_q2*SQ(y)+polar*SQ(z);
}

static double WilliamsEvansShortNeedle(const StructDehnen2000 *bar, enum WilliamsEvansQuantity quantity,
                                      double R, double cosine, double sine, double height, double radius){
    const double r = R/radius, x = r*cosine, y = r*sine;
    const double a = bar->ab/radius, core = bar->Rb/radius, z = height/radius;
    const double transverse = SQ(core)+SQ(y)+SQ(z);
    const double inv_q2 = SQ(1./bar->qb);
    const double density_base = WilliamsEvansDensityWeight(bar->qb,inv_q2,core,y,z);
    const double force_scale = -SQ(bar->V0)/radius;
    double integral = 0.;
    for(size_t i=0; i<sizeof WilliamsEvansRule/sizeof *WilliamsEvansRule; i++){
        const double node = WilliamsEvansRule[i][0], weight = WilliamsEvansRule[i][1];
        const double shift = a*node;
        const double xm = SQ(x-shift), xp = SQ(x+shift);
        const double dm = xm+transverse, dp = xp+transverse;
        double paired;
        switch(quantity){
            case WilliamsEvansDensity:
                paired = 0.5*((density_base+inv_q2*xm)/SQ(dm)+(density_base+inv_q2*xp)/SQ(dp));
                break;
            case WilliamsEvansPotential:
                paired = 0.5*(log(dm)+log(dp));
                break;
            case WilliamsEvansAzimuthal:
                // Pair the shifts using D(x+shift)-D(x-shift)=4*x*shift.
                paired = SQ(node)/(dm*dp);
                break;
            case WilliamsEvansRadial:
                paired = 0.5*((r-cosine*shift)/dm+(r+cosine*shift)/dp);
                break;
            case WilliamsEvansVertical:
                paired = 0.5*(1./dm+1./dp);
                break;
            default:
                return NAN;
        }
        integral += weight*paired;
    }

    switch(quantity){
        case WilliamsEvansDensity:   return (-force_scale/radius)/(4.*PI*MWPOT_G)*integral;
        case WilliamsEvansPotential: return SQ(bar->V0)*(WilliamsEvansPotentialOffset+1.+log(radius)+0.5*integral);
        case WilliamsEvansRadial:    return force_scale*integral;
        case WilliamsEvansAzimuthal: return force_scale*(2.*x*sine*SQ(a)*integral);
        case WilliamsEvansVertical:  return force_scale*(z/bar->qb)*integral;
    }
    return NAN;
}

static double WilliamsEvansSincDeficit(double angle){
    if(angle>=0.25) return 1.-sin(angle)/angle;
    const double angle2 = SQ(angle);
    return angle2*(1./6.+angle2*(-1./120.+angle2*(1./5040.+angle2*(-1./362880.+angle2/39916800.))));
}

static double WilliamsEvansField(const int index, double t, double R, double phi, double z,
                                enum WilliamsEvansQuantity quantity){
    const double half_amplitude = exp(0.5*GetBarLogAmplitude(index,t));
    if(half_amplitude==0.) return 0.;
    const StructDehnen2000 *bar = &BarParam[index];
    const double phase = phi-BarPositionAngle(index,t,0.);
    const double cosine = cos(phase), sine = sin(phase);
    const double x = R*cosine, y = R*sine, height = z/bar->qb;
    const double T = hypot(hypot(bar->Rb,y),height);
    const double radius = hypot(x,T);
    if(bar->ab<=0.125*radius){
        // Here the kernel is smooth over the needle. Integrating its average
        // avoids small endpoint differences and cancellation in a_phi.
        const double field = WilliamsEvansShortNeedle(bar,quantity,R,cosine,sine,height,radius);
        return (field*half_amplitude)*half_amplitude;
    }

    // Evaluate the endpoint differences with dimensionless coordinates.
    const double scale = fmax(bar->ab,radius);
    const double xs = fabs(x)/scale, a = bar->ab/scale, ts = T/scale;
    const double lo = (fabs(x)-bar->ab)/scale, hi = xs+a;
    const double angle_denominator = fma(lo,hi,SQ(ts));
    const double angle = atan2(2.*a*ts,angle_denominator);
    double field;
    if(quantity==WilliamsEvansVertical){
        field = -2.*fact_Williams_pot[index]*((height/T)/bar->qb)*angle;
    }else{
        const double r_lo = hypot(lo,ts), r_hi = hypot(hi,ts);
        if(quantity==WilliamsEvansDensity){
            const double inv_q2 = SQ(1./bar->qb);
            const double transverse = WilliamsEvansDensityWeight(bar->qb,inv_q2,bar->Rb/T,y/T,height/T);
            // The chi=T*tan(theta) substitution gives positive cos^2 and
            // sin^2 integrals. Compute their small parts without subtraction.
            const double cos_sum = (ts/r_lo)*(ts/r_hi)-(lo/r_lo)*(hi/r_hi);
            const double sin_sum = 2.*(ts/r_lo)*(xs/r_hi);
            const double plus = cos_sum<0. ? SQ(sin_sum)/(1.-cos_sum) : 1.+cos_sum;
            const double minus = cos_sum>0. ? SQ(sin_sum)/(1.+cos_sum) : 1.-cos_sum;
            const double deficit = WilliamsEvansSincDeficit(angle);
            const double average = 0.5*((transverse+inv_q2)*deficit
                                       +(transverse*plus+inv_q2*minus)*(1.-deficit));
            // At small angles atan(u)/u is 1 to double precision. Cancel T
            // analytically so angle/T still works when T/scale rounds to zero.
            const double angle_per_T = angle_denominator>0. && angle<1.e-8
                                     ? (2.*a/angle_denominator)/scale : angle/T;
            field = fact_Williams_rho[index]*(angle_per_T*average);
        }else{
            const double ratio = (4.*a*xs)/SQ(r_lo);
            const double difference = isfinite(ratio) ? log1p(ratio) : 2.*(log(r_hi)-log(r_lo));
            if(quantity==WilliamsEvansPotential){
                field = SQ(bar->V0)*(WilliamsEvansPotentialOffset+log(scale)+0.5*(log(r_lo)+log(r_hi))
                                     + xs*difference/(4.*a)+ts*angle/(2.*a));
            }else{
                const double fx = -fact_Williams_pot[index]*copysign(difference,x);
                const double fy = -2.*fact_Williams_pot[index]*(y/T)*angle;
                field = quantity==WilliamsEvansRadial ? fx*cosine+fy*sine : -fx*sine+fy*cosine;
            }
        }
    }
    return (field*half_amplitude)*half_amplitude;
}

double RhoWilliamsEvansBar(const int BarIndex, double t, double R, double phi, double z){
    return WilliamsEvansField(BarIndex,t,R,phi,z,WilliamsEvansDensity);
}

double PotWilliamsEvansBar(const int BarIndex, double t, double R, double phi, double z){
    return WilliamsEvansField(BarIndex,t,R,phi,z,WilliamsEvansPotential);
}

double ForceRWilliamsEvansBar(const int BarIndex, double t, double R, double phi, double z){
    return WilliamsEvansField(BarIndex,t,R,phi,z,WilliamsEvansRadial);
}

double ForceAWilliamsEvansBar(const int BarIndex, double t, double R, double phi, double z){
    return WilliamsEvansField(BarIndex,t,R,phi,z,WilliamsEvansAzimuthal);
}

double ForceZWilliamsEvansBar(const int BarIndex, double t, double R, double phi, double z){
    return WilliamsEvansField(BarIndex,t,R,phi,z,WilliamsEvansVertical);
}


#if 1
//// Dwek's 3D bar potential
// ref. Dwek et al. ApJ, 445, 716, (1995)
//      Zhao, MNRAS, 283, 149, (1996)
//      Wang et al., MNRAS, 427, 1429, (2012)
static const int BarIndexDwek = 0;
static int first_wang2012 = true;
static double x0_Dwek  ; // = 1.49*MWPOT_KPC;
static double y0_Dwek  ; // = 0.58*MWPOT_KPC;
static double z0_Dwek  ; // = 0.40*MWPOT_KPC;
static double q2_Dwek  ; // = 0.36;
static double Mbar_Dwek; // = 2.e+10*MWPOT_MSUN;
static double rs_Dwek  ; // = 1.e0*MWPOT_KPC;
static double Rho0_Dwek; // density normalization
static double A_Wang2012[4][7][7];
static double BarPhaseWang2012(double t, double phi){
    //double phib = BarParam.phib + BarParam.Wb*t;    // azimuth angle at R = R0
    double phib = BarPositionAngle(BarIndexDwek,t,0.);
    return phi-phib;
}
static double NormarizedRhoDwekWangBar(double t, double R, double phi, double z){
    // eq. (1)-(3) of Wang et al. (2012)
    //phi += BarParam.phib + BarParam.Wb*t;    // azimuth angle at R = R0
    double gamm = BarPhaseWang2012(t,phi);
    double xb = R*cos(gamm);
    double yb = R*sin(gamm);
    double zb = z;
    double r1 = pow(SQ(SQ(xb/x0_Dwek)+SQ(yb/y0_Dwek))+pow(zb/z0_Dwek,4.0),0.25);
    double r2 = sqrt((q2_Dwek*(SQ(xb)+SQ(yb))+SQ(zb))/SQ(z0_Dwek)); 
    if(r2==0.e0)    return INFINITY;
    return exp(-0.5*SQ(r1)) + pow(r2,-1.85)*exp(-r2);
}
static double DwekMassIntegral(void){
    // In bar coordinates, set u=(x/x0)^2+(y/y0)^2 and v=(z/z0)^2.
    // Polar integration over (u,v) gives the Gaussian's full-space integral.
    double gaussian = (SQ(PI)/SQRT_2)*(GammaFunc(0.25)/GammaFunc(0.75))*x0_Dwek*y0_Dwek*z0_Dwek;
    // In spheroid-scaled coordinates the nucleus has radial weight r2^0.15 exp(-r2).
    double cusp_radius = z0_Dwek/sqrt(q2_Dwek);
    double cusp = 4.*PI*GammaFunc(1.15)*SQ(cusp_radius)*z0_Dwek;
    return gaussian+cusp;
}

enum { DWEK_PROJECTION_ORDER = 96 };

// Integrate rho times the potential basis in the bar frame (Wang et al., eq. 9).
// Each component uses coordinates scaled by its own axes to resolve thin shapes.
static void ProjectDwekDensityComponent(double a, double b, double c, bool cusp,
                                        const double nodes[], const double weights[], double mass_integral){
    double radii[DWEK_PROJECTION_ORDER], radial_weights[DWEK_PROJECTION_ORDER];
    for(int k=0; k<DWEK_PROJECTION_ORDER; k++){
        double v = nodes[k];
        // Set u=64*v^4 for the cusp so its u^0.15 mass integrand is smooth at zero.
        double u = cusp ? 64.*SQ(SQ(v)) : 12.*v;
        radii[k] = u;
        radial_weights[k] = cusp ? weights[k]*256.*CUBE(v)*pow(u,0.15)*exp(-u)
                                 : weights[k]*12.*SQ(u)*exp(-0.5*SQ(u));
    }

    bool axisymmetric = a==b;
    int azimuth_count = axisymmetric ? 1 : DWEK_PROJECTION_ORDER;
    // Fold the eight octants into the solid-angle weight and use the density API's mass integral.
    double volume_factor = 2.*SQ(PI)*a*b*c/mass_integral;
    for(int i=0; i<DWEK_PROJECTION_ORDER; i++){
        double polar = 0.5*PI*nodes[i];
        double mu = cos(polar), transverse = sin(polar);
        // Rescale the boxy Gaussian along each ray to exp(-u^2/2).
        double stretch = cusp ? 1. : 1./sqrt(hypot(SQ(transverse),SQ(mu)));
        for(int j=0; j<azimuth_count; j++){
            double azimuth = axisymmetric ? 0. : 0.5*PI*nodes[j];
            double x = a*transverse*cos(azimuth), y = b*transverse*sin(azimuth), z = c*mu;
            double ray = hypot(hypot(x,y),z);
            double direction_cos = z/ray;
            double bar_azimuth = atan2(y,x);
            double radius_scale = ray*stretch/rs_Dwek;
            double angular_weight = volume_factor*weights[i]*transverse*CUBE(stretch);
            if(!axisymmetric) angular_weight *= weights[j];

            double radial_moments[4][4] = {{0.}};
            for(int k=0; k<DWEK_PROJECTION_ORDER; k++){
                double s = radius_scale*radii[k];
                double inv = 1./(1.+s);
                double xi = (s-1.)*inv;
                double envelope = inv*radial_weights[k];
                double degree_step = SQ((s*inv)*inv);
                for(int l=0; l<=6; l+=2){
                    for(int n=0; n<=3-l/2; n++)
                        radial_moments[l/2][n] += envelope*GegenbauerFunc(n,2.*l+1.5,xi);
                    envelope *= degree_step;
                }
            }
            for(int l=0; l<=6; l+=2){
                for(int m=0; m<=(axisymmetric ? 0 : l); m+=2){
                    double angular = angular_weight*AssociatedLegendreFunc(l,m,direction_cos)*cos(m*bar_azimuth);
                    for(int n=0; n<=3-l/2; n++)
                        A_Wang2012[n][l][m] += angular*radial_moments[l/2][n];
                }
            }
        }
    }
}

static void UpdateDwekExpansion(double mass_integral){
    // Project every shape from its density so the coefficients vary continuously with the parameters.
    gsl_integration_glfixed_table *rule = gsl_integration_glfixed_table_alloc(DWEK_PROJECTION_ORDER);
    if(!rule){
        fprintf(stderr,"%s: cannot allocate the quadrature rule\n",__func__);
        exit(EXIT_FAILURE);
    }
    double nodes[DWEK_PROJECTION_ORDER], weights[DWEK_PROJECTION_ORDER];
    for(int i=0; i<DWEK_PROJECTION_ORDER; i++)
        gsl_integration_glfixed_point(0.,1.,i,&nodes[i],&weights[i],rule);
    gsl_integration_glfixed_table_free(rule);

    memset(A_Wang2012,0,sizeof A_Wang2012);
    ProjectDwekDensityComponent(x0_Dwek,y0_Dwek,z0_Dwek,false,nodes,weights,mass_integral);
    double cusp_radius = z0_Dwek/sqrt(q2_Dwek);
    ProjectDwekDensityComponent(cusp_radius,cusp_radius,z0_Dwek,true,nodes,weights,mass_integral);

    // Divide the projection by the radial and angular basis norms (eqs. 11-12).
    for(int l=0; l<=6; l+=2){
        double lambda = 2.*l+1.5;
        for(int n=0; n<=3-l/2; n++){
            double K = 0.5*n*(n+4.*l+3.)+(l+1.)*(2.*l+1.);
            double radial_norm = ldexp(K*GammaFunc(n+2.*lambda)/
                (Factorial(n)*(n+lambda)*SQ(GammaFunc(lambda))),-8*l-6);
            for(int m=0; m<=l; m+=2){
                double angular_norm = (m==0 ? 4. : 2.)*PI*Factorial(l+m)/((2.*l+1.)*Factorial(l-m));
                A_Wang2012[n][l][m] /= radial_norm*angular_norm;
            }
        }
    }
}

void InitializeBarPotentialDwekWang(StructWang2012 MWParamWang2012){
    const char *error = DwekWangShapeError(&MWParamWang2012);
    if(!error)
        error = LinearBarRotationError(MWParamWang2012.mode,MWParamWang2012.te);
    if(error){
        fprintf(stderr,"%s: %s\n",__func__,error);
        return;
    }

    double dt = 1.e-4*MWPOT_MYR;
    //double Vc = 220, R0 = 8.0;
    //double te = 5.0*MWPOT_GYR;
    //BarParam.mode       = ConstWb;
    BarParam[BarIndexDwek].mode       = MWParamWang2012.mode;
    BarParam[BarIndexDwek].te         = MWParamWang2012.te;
    BarParam[BarIndexDwek].t1         = 1.0*MWPOT_GYR;  // full amplitude time
    BarParam[BarIndexDwek].BarModelID = DwekBarModel;
    BarParam[BarIndexDwek].Wb         = MWParamWang2012.Wb;
    BarParam[BarIndexDwek].dWb        = MWParamWang2012.dWb ;
    BarParam[BarIndexDwek].Wbf        = MWParamWang2012.Wbf;
    BarParam[BarIndexDwek].tdown      = MWParamWang2012.tdown;
    BarParam[BarIndexDwek].phib0      = MWParamWang2012.phib;
    // Keep the Dwek model's 90-degree offset in its dynamical orientation.
    SetBarPositionAngle(BarIndexDwek,MWParamWang2012.phib+90.0*DegToRad,dt);

    if(MPIGetMyID() == MPI_ROOT_RANK){
        char ModelName[100];
        GetBarModelName(BarParam[BarIndexDwek].BarModelID,ModelName);
        fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
        fprintf(stderr,"Bar parameters\n");
        fprintf(stderr," Bar = %s\n",ModelName);
        fprintf(stderr," t1 = %e Myr\n",BarParam[BarIndexDwek].t1/MWPOT_MYR);
        fprintf(stderr," te = %e Myr\n",BarParam[BarIndexDwek].te/MWPOT_MYR);
        fprintf(stderr," Wb = %f km/s/kpc\n",BarParam[BarIndexDwek].Wb/(MWPOT_KMS/MWPOT_KPC));
        fprintf(stderr," phib0 = %f deg\n",MWParamWang2012.phib*RadToDeg);
        if(BarParam[BarIndexDwek].mode==ConstWb){
            fprintf(stderr,"  phib + Wb*te = %f deg\n",(BarParam[BarIndexDwek].phib+BarParam[BarIndexDwek].Wb*BarParam[BarIndexDwek].te)*RadToDeg);
        }else if(BarParam[BarIndexDwek].mode==LinearDownWb){
            fprintf(stderr,"  dWb = %f i.e. (Wi-Wf)/Wf\n",BarParam[BarIndexDwek].dWb);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndexDwek,BarParam[BarIndexDwek].te,dt)*RadToDeg);
        }else if(BarParam[BarIndexDwek].mode==ExpDownWb){
            fprintf(stderr,"  tdown= %f Gyr\n",BarParam[BarIndexDwek].tdown/MWPOT_GYR);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndexDwek,BarParam[BarIndexDwek].te,dt)*RadToDeg);
        }else if(BarParam[BarIndexDwek].mode==PeriodicWb){
            fprintf(stderr,"  dWb = %f \n",BarParam[BarIndexDwek].dWb);
            fprintf(stderr,"  phib + Wb*te = %f deg\n",CalcCurrentBarPositionAngle(BarIndexDwek,BarParam[BarIndexDwek].te,dt)*RadToDeg);
        }else{
            fprintf(stderr," #%s():Line%d:%s\n",__FUNCTION__,__LINE__,__FILE__);
            exit(1);
        }
    }

    // The bar parameters are refreshed on every call so that re-initialising
    // with a different mass or shape takes effect. The density integral only
    // depends on the shape, so it is recomputed only when the shape changes.
    bool shape_changed = first_wang2012
                      || x0_Dwek!=MWParamWang2012.x0 || y0_Dwek!=MWParamWang2012.y0
                      || z0_Dwek!=MWParamWang2012.z0 || q2_Dwek!=MWParamWang2012.q2;
    bool basis_changed = shape_changed || rs_Dwek!=MWParamWang2012.rs;
    x0_Dwek   = MWParamWang2012.x0;
    y0_Dwek   = MWParamWang2012.y0;
    z0_Dwek   = MWParamWang2012.z0;
    q2_Dwek   = MWParamWang2012.q2;
    Mbar_Dwek = MWParamWang2012.Mb;
    rs_Dwek   = MWParamWang2012.rs;
    static double normalized_mass_Dwek = 0.e0;
    if(shape_changed)
        normalized_mass_Dwek = DwekMassIntegral();
    Rho0_Dwek = MWParamWang2012.Mb/normalized_mass_Dwek;
    if(basis_changed)
        UpdateDwekExpansion(normalized_mass_Dwek);
    RefreshSpiralCircularVelocityTables(MWModelWang2012);

    if(first_wang2012==true){
        if(MPIGetMyID() == MPI_ROOT_RANK){
            fprintf(stderr," rho0 = %e Msun/kpc3\n",Rho0_Dwek/(MWPOT_MSUN/CUBE(MWPOT_KPC)));
            fprintf(stderr," x0 = %f kpc\n",x0_Dwek/MWPOT_KPC);
            fprintf(stderr," y0 = %f kpc\n",y0_Dwek/MWPOT_KPC);
            fprintf(stderr," z0 = %f kpc\n",z0_Dwek/MWPOT_KPC);
        }

        first_wang2012 = false;
    }

    return ;
}
double RhoDwekWangBar(double t, double R, double phi, double z){
    // eq. (1)-(3) of Wang et al. (2012)
    double normalized_density = NormarizedRhoDwekWangBar(t,R,phi,z);
    if(Rho0_Dwek==0. && isinf(normalized_density)) return 0.;
    return Rho0_Dwek*normalized_density;
}

double PotAccDwekWangBar(double t, double R, double phi, double z, double *Pot, double *a_R, double *a_phi, double *a_z){
    double phase = BarPhaseWang2012(t,phi);
    double scale = MWPOT_G*Mbar_Dwek/rs_Dwek;
    double r = hypot(R,z);
    double s = r/rs_Dwek;
    double xg = (s-1.)/(s+1.);
    double cos_theta = r==0.e0 ? 1.e0 : z/r;
    double sin_theta = r==0.e0 ? 0.e0 : R/r;
    double sin2_theta = SQ(sin_theta);
    // For even m, P_l^m(x) = (2m-1)!! sin(theta)^m C_(l-m)^(m+1/2)(x).
    // Keep the sine from R/r so the angular terms survive when z/r rounds to +/-1.
    const double legendre_scale_over_sin[] = {0., 3.*sin_theta,
        105.*sin_theta*sin2_theta, 10395.*sin_theta*SQ(sin2_theta)};

    double pot = 0.e0, d_dr = 0.e0, d_dphi_over_sin = 0.e0, d_dtheta = 0.e0;
    for(int m=0; m<=6; m+=2){
        double cos_mphi = cos(m*phase);
        double sin_mphi = sin(m*phase);
        double legendre_scale = m==0 ? 1. : sin_theta*legendre_scale_over_sin[m/2];
        for(int l=m; l<=6; l+=2){
            double radial = pow(s,l)*pow(1.+s,-2*l-1);
            double radial_deriv = -(2*l+1)*radial/(1.+s);
            if(l>0)
                radial_deriv += l*pow(s,l-1)*pow(1.+s,-2*l-1);

            double angular = GegenbauerFunc(l-m,m+0.5,cos_theta);
            double dAngular_dtheta = -(2.*m+1.)*sin_theta*GegenbauerFunc(l-m-1,m+1.5,cos_theta);
            double Plm = legendre_scale*angular;
            double Plm_over_sin = legendre_scale_over_sin[m/2]*angular;
            double dPlm_dtheta = m*cos_theta*Plm_over_sin + legendre_scale*dAngular_dtheta;
            double lambda = 2.*l+1.5;
            for(int n=0; n<=3-l/2; n++){
                double coeff = A_Wang2012[n][l][m];
                double Gn = GegenbauerFunc(n,lambda,xg);
                double dGn = 2.*lambda*GegenbauerFunc(n-1,lambda+1.,xg);
                double basis = radial*Gn;
                double d_basis = radial_deriv*Gn + 2.*radial*dGn/SQ(1.+s);
                pot      += coeff*basis*Plm*cos_mphi;
                d_dr     += coeff*d_basis*Plm*cos_mphi/rs_Dwek;
                d_dphi_over_sin -= coeff*basis*Plm_over_sin*m*sin_mphi;
                d_dtheta += coeff*basis*dPlm_dtheta*cos_mphi;
            }
        }
    }

    *Pot = -scale*pot;
    double a_r = r==0.e0 ? 0.e0 : scale*d_dr;
    double a_theta = r==0.e0 ? 0.e0 : scale*d_dtheta/r;
    *a_R = a_r*sin_theta + a_theta*cos_theta;
    *a_phi = r==0.e0 ? 0.e0 : scale*d_dphi_over_sin/r;
    *a_z = a_r*cos_theta - a_theta*sin_theta;

    return 0.e0;
}

double PotDwekWangBar(double t, double R, double phi, double z){
    double pot, a_R, a_phi, a_z;
    PotAccDwekWangBar(t,R,phi,z,&pot,&a_R,&a_phi,&a_z);
    return pot;
}
double ForceRDwekWangBar(double t, double R, double phi, double z){
    double pot, a_R, a_phi, a_z;
    PotAccDwekWangBar(t,R,phi,z,&pot,&a_R,&a_phi,&a_z);
    return a_R;
}
double ForceADwekWangBar(double t, double R, double phi, double z){
    double pot, a_R, a_phi, a_z;
    PotAccDwekWangBar(t,R,phi,z,&pot,&a_R,&a_phi,&a_z);
    return a_phi;
}
double ForceZDwekWangBar(double t, double R, double phi, double z){
    double pot, a_R, a_phi, a_z;
    PotAccDwekWangBar(t,R,phi,z,&pot,&a_R,&a_phi,&a_z);
    return a_z;
}
#endif
