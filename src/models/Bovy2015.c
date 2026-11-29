// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

#include "config.h"
#include "SolarMotionParameters.h"
#include "MilkyWayPotential.h"
#include "SphericalPotential.h"
#include "DiskPotential.h"
#include "SpiralPotential.h"
#include "BarPotential.h"
#include "StackelAxisymmetric.h"
#include "MilkyWayPotentialInternal.h"
#include <gsl/gsl_sf_gamma.h>

// Shape factors of the truncated power-law bulge. The mass and scale radius
// can change after initialization, so they are read for each evaluation.
static struct {
    double mass_exponent, potential_exponent;
    double inner_shape, outer_shape;
    double gamma_inner, gamma_at_cutoff;
} bulge_shape;

static double BovyBulgeAmplitude(double radius_power){
    return MWParamBovy2015.Mb/(2.0*PI*radius_power*bulge_shape.gamma_at_cutoff);
}

static double DensityBovyBulge(double r){
    double radius = MWParamBovy2015.Rb;
    double amp = BovyBulgeAmplitude(pow(radius,bulge_shape.mass_exponent));
    return amp*pow(r,-MWParamBovy2015.s_b)*exp(-SQ(r/radius));
}

static void PotForceBovyBulge(double r, double *potential, double *force){
    bool need_potential = potential && MWParamBovy2015.Mb!=0.;
    bool need_force = force && r!=0.;
    if(potential) *potential = 0.;
    if(force) *force = 0.;
    if(!need_potential && !need_force) return;

    double radius = MWParamBovy2015.Rb;
    double radius_power = pow(radius,bulge_shape.mass_exponent);
    double amp = BovyBulgeAmplitude(radius_power);
    double x = SQ(r/radius);
    double gamma_lower = r==0. ? 0. : gsl_sf_gamma_inc_P(bulge_shape.inner_shape,x)*bulge_shape.gamma_inner;

    // Match the operation order of the generic truncated power-law functions.
    if(need_potential){
        double inner = r==0. ? 0. : radius_power*gamma_lower/r;
        double outer = pow(radius,bulge_shape.potential_exponent)*gsl_sf_gamma_inc(bulge_shape.outer_shape,x);
        *potential = -2.0*PI*MWPOT_G*amp*(inner + outer);
    }
    if(need_force){
        double enclosed_mass = 2.0*PI*amp*radius_power*gamma_lower;
        *force = -MWPOT_G*enclosed_mass/SQ(r);
    }
}

static double ProjectBovyBulgeForce(double r, double coordinate){
    if(r==0.) return 0.;
    double force;
    PotForceBovyBulge(r,NULL,&force);
    return force*coordinate/r;
}

void InitializeMilkyWayPotentialBovy2015(void){
    /// ref. (galpy), Bovy, ApJS, 216, 20, (2015)
    ///      Table 1
    
    MWParamBovy2015.R0    = 8.5*MWPOT_KPC;
    MWParamBovy2015.SolarMotionID = SolarMotionSchonrich2009;

    // disk: Miyamoto-Nagai potential
    MWParamBovy2015.Md  = 6.8e+10*MWPOT_MSUN;
    MWParamBovy2015.ad  = 3.0*MWPOT_KPC;
    MWParamBovy2015.bd  = 280.0*MWPOT_PC;
   
    // bulge: power-law
    MWParamBovy2015.Mb  = 5.0e+9*MWPOT_MSUN;
    MWParamBovy2015.Rb  = 1.9*MWPOT_KPC;
    MWParamBovy2015.s_b = 1.8;
    double slope = MWParamBovy2015.s_b;
    bulge_shape.mass_exponent = 3.0-slope;
    bulge_shape.potential_exponent = 2.0-slope;
    bulge_shape.inner_shape = 1.5-0.5*slope;
    bulge_shape.outer_shape = 1.0-0.5*slope;
    bulge_shape.gamma_inner = gsl_sf_gamma(bulge_shape.inner_shape);
    bulge_shape.gamma_at_cutoff = gsl_sf_gamma_inc_P(bulge_shape.inner_shape,100.)*bulge_shape.gamma_inner;
    
    // halo: NFW
    MWParamBovy2015.Mh   = 8.0e+11*MWPOT_MSUN;
    MWParamBovy2015.Rh   = 16.0*MWPOT_KPC;
    MWParamBovy2015.Cnfw = 15.3;
    if(MPIGetMyID() == MPI_ROOT_RANK){
        double R_her = HernquistScaleLengthFromNFW(MWParamBovy2015.Rh,MWParamBovy2015.Cnfw);
        fprintf(stderr," R_Hernquist = %e \n",R_her/MWPOT_KPC);
    }

    RefreshSpiralCircularVelocityTables(MWModelBovy2015);
    return ;
}


double DensityBovy2015(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    double rvir = MWParamBovy2015.Cnfw*MWParamBovy2015.Rh;
    double Rhoh = RhoNFW(r,MWParamBovy2015.Mh,rvir,MWParamBovy2015.Cnfw);
    double Rhob = DensityBovyBulge(r);
    double Rhod = RhoMiyamotoNagai1(R,z,MWParamBovy2015.Md,MWParamBovy2015.ad,MWParamBovy2015.bd);
    return Rhoh + Rhob + Rhod;
}

double PotBovy2015(double R, double z){
    double r = sqrt(SQ(R)+SQ(z));
    double rvir = MWParamBovy2015.Cnfw*MWParamBovy2015.Rh;
    double Rhoh = PotNFW(r,MWParamBovy2015.Mh,rvir,MWParamBovy2015.Cnfw);
    double Rhob;
    PotForceBovyBulge(r,&Rhob,NULL);
    double Rhod = PotMiyamotoNagai1(R,z,MWParamBovy2015.Md,MWParamBovy2015.ad,MWParamBovy2015.bd);
    return PotSMBH(r,GMsmbh) + Rhoh + Rhob + Rhod;
}

double ForceRBovy2015(double R, double z){
    double r    = sqrt(SQ(R)+SQ(z));
    double rvir = MWParamBovy2015.Rh*MWParamBovy2015.Cnfw;
    double Frs  = ForceSMBH(r,GMsmbh)*R/r;
    double Frh  = ForceRNFW(R,z,MWParamBovy2015.Mh,rvir,MWParamBovy2015.Cnfw);
    double Frb  = ProjectBovyBulgeForce(r,R);
    double Frd  = ForceRMiyamotoNagai1(R,z,MWParamBovy2015.Md,MWParamBovy2015.ad,MWParamBovy2015.bd);
    return Frs + Frh + Frb + Frd;
}
double ForceZBovy2015(double R, double z){
    double r    = sqrt(SQ(R)+SQ(z));
    double rvir = MWParamBovy2015.Rh*MWParamBovy2015.Cnfw;
    double Fzs  = ForceSMBH(r,GMsmbh)*z/r;
    double Fzh  = ForceZNFW(R,z,MWParamBovy2015.Mh,rvir,MWParamBovy2015.Cnfw);
    double Fzb  = ProjectBovyBulgeForce(r,z);
    double Fzd  = ForceZMiyamotoNagai1(R,z,MWParamBovy2015.Md,MWParamBovy2015.ad,MWParamBovy2015.bd);
    return Fzs + Fzh + Fzb + Fzd;
}

void PotForceBovy2015(double R, double z, double *pot, double *fR, double *fZ){
    const StructBovy2015 *model = &MWParamBovy2015;
    double r = sqrt(SQ(R)+SQ(z));
    double rvir = model->Cnfw*model->Rh;

    double disk_pot = 0., disk_fR = 0., disk_fZ = 0.;
    if(model->Md!=0.){
        // Miyamoto–Nagai disk: share the denominator between the potential and both forces.
        double zeta = sqrt(SQ(z)+SQ(model->bd));
        double azeta = model->ad+zeta;
        double d2 = SQ(R)+SQ(azeta);
        double minus_gm = -MWPOT_G*model->Md;
        double force_factor = pow(d2,-1.5);
        disk_pot = minus_gm/sqrt(d2);
        disk_fR = minus_gm*R*force_factor;
        if(z!=0.)
            disk_fZ = minus_gm*z*(azeta/zeta)*force_factor;
    }

    double halo_pot = PotNFW(r,model->Mh,rvir,model->Cnfw);
    double bulge_pot, bulge_force;
    PotForceBovyBulge(r,&bulge_pot,&bulge_force);
    *pot = PotSMBH(r,GMsmbh) + halo_pot + bulge_pot + disk_pot;
    *fR = *fZ = 0.;
    if(R==0. && z==0.) return;

    // The spherical components need one radial force each, then two projections.
    double smbh_force = ForceSMBH(r,GMsmbh);
    double halo_force = ForceNFW(r,model->Mh,rvir,model->Cnfw);
    if(R!=0.)
        *fR = smbh_force*R/r + halo_force*R/r + bulge_force*R/r + disk_fR;
    if(z!=0.)
        *fZ = smbh_force*z/r + halo_force*z/r + bulge_force*z/r + disk_fZ;
}

double CircularVelocityBovy2015(double R){
    double z = 0.e0;
    double rvir = MWParamBovy2015.Rh*MWParamBovy2015.Cnfw;
    double Vcs  = -R*ForceSMBH(R,GMsmbh);
    double Vch  = -R*ForceRNFW(R,z,MWParamBovy2015.Mh,rvir,MWParamBovy2015.Cnfw);
    double Vcb  = -R*ProjectBovyBulgeForce(sqrt(SQ(R)),R);
    double Vcd  = -R*ForceRMiyamotoNagai1(R,z,MWParamBovy2015.Md,MWParamBovy2015.ad,MWParamBovy2015.bd);
    return sqrt(Vcs + Vch + Vcb + Vcd); ///MWPOT_KMS;
}
