// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

#include "config.h"
#include "MilkyWayPotential.h"
#include "MilkyWayPotentialInternal.h"
#include "StackelAxisymmetric.h"

#define GravConst (MWPOT_G)

// B = alpha+gamma-R2-z2
// C = alpha*gamma-gamma*R2-alpha*z2
static double B(double R, double z, double alpha, double gamma){
    return alpha+gamma-SQ(R)-SQ(z);
}
static double C(double R, double z, double alpha, double gamma){
    return alpha*gamma-gamma*SQ(R)-alpha*SQ(z);
}
static double CoordinateDiscriminant(double R, double z, double alpha, double gamma){
    double focus2 = gamma-alpha;
    return hypot(SQ(R)+SQ(z)-focus2,2.*R*sqrt(focus2));
}

static double SpheroidalCoordinate_lam(double R, double z, double alpha, double gamma){
    return 0.5*(-B(R,z,alpha,gamma)+CoordinateDiscriminant(R,z,alpha,gamma));
}
static double SpheroidalCoordinate_nu(double R, double z, double alpha, double gamma){
    return C(R,z,alpha,gamma)/SpheroidalCoordinate_lam(R,z,alpha,gamma);
}

static double FFunc(double tau, double M, double gamma){
    // Kuzmin-Kutuzov form of f(tau).
    return GravConst*M*(sqrt(tau)-sqrt(-gamma));
}

static double PotStackel(double lam, double nu, double M){
    return -GravConst*M/(sqrt(lam)+sqrt(nu));
}

static double dPotStackelFromRoots(double GM, double x, double axisScale2, double rootProduct, double rootSumCubed){
    return GM*x*(1.+axisScale2/rootProduct)/rootSumCubed;
}

static double dPotStackel(double lam, double nu, double M, double x, double axisScale2){
    // lam + nu = -B, lam * nu = C. Differentiate sqrt(lam) + sqrt(nu)
    // using those identities, including where the two coordinates coincide.
    double root_lam = sqrt(lam), root_nu = sqrt(nu);
    return dPotStackelFromRoots(GravConst*M,x,axisScale2,root_lam*root_nu,CUBE(root_lam+root_nu));
}


void IntegralsForStackel(double pos[], double vel[], double Mt, double alpha, double gamma, double *Pot, double Int[]){
    // Appendix A of Bienayme (1999), A&A, 341, 86
    // Appendix A of Bienayme et al. (2015), A&A, 581, A123
    
    double R   = sqrt(SQ(pos[0])+SQ(pos[1]));
    double z   = pos[2];
    double lam = SpheroidalCoordinate_lam(R,z,alpha,gamma);
    double nu  = SpheroidalCoordinate_nu(R,z,alpha,gamma);
    if(nu+gamma<0.e0)
        nu += -(nu+gamma);
    double z02 = gamma-alpha;    // foci of the confocal ellipsoids (prolate spheroidal coordinate)
    
    // eq.(A6) of Bienayme (1999)
    *Pot = PotStackel(lam,nu,Mt);
    double E   = *Pot + 0.5*NORM2(vel);   // eq(A3)
    double Lx  = pos[1]*vel[2] - pos[2]*vel[1];
    double Ly  = pos[2]*vel[0] - pos[0]*vel[2];
    double Lz  = pos[0]*vel[1] - pos[1]*vel[0];  // eq(A4)
    double Psi = ((nu+gamma)*FFunc(lam,Mt,gamma)-(lam+gamma)*FFunc(nu,Mt,gamma))/((gamma-alpha)*(lam-nu));
    
    // I1, I2, I3
    Int[0] = E;  // eq(A3) 
    Int[1] = Lz; // eq(A4)
    Int[2] = Psi - 0.5*(SQ(Lx)+SQ(Ly))/z02 - 0.2*SQ(vel[2]);    // eq(A5)

    return ;
}


////////////////////////////////////////////
// 2 Components Stackel Model (ref. Batsleer & Dejonghe (1994))
static void Polar2SpheroidalCoordinate(double R, double z, double aD, double cD, double aH, double cH,
                                       double *lamD, double *nuD, double *lamH, double *nuH){
    // eq(6) of Batsleer & Dejonghe (1994)
    double alphaD = -SQ(aD);
    double alphaH = -SQ(aH);
    double gammaD = -SQ(cD);
    double gammaH = -SQ(cH);
    double q      = alphaH - alphaD; // eq(6)

    *lamD = SpheroidalCoordinate_lam(R,z,alphaD,gammaD);
    *nuD  = C(R,z,alphaD,gammaD)/(*lamD);
    if(*nuD+gammaD<0.e0)
        *nuD += -(*nuD+gammaD);

    *lamH = *lamD - q;
    *nuH  = *nuD  - q;
    if(*nuH+gammaH<0.e0)
        *nuH += -(*nuH+gammaH);

    return ;
}

double PotBatsleerDejonghe1994(double R, double z, double aD, double cD, double aH, double cH, double k, double Mt){
    double lamD, nuD, lamH, nuH;
    Polar2SpheroidalCoordinate(R,z,aD,cD,aH,cH,&lamD,&nuD,&lamH,&nuH);
    return k*PotStackel(lamD,nuD,Mt) + (1.-k)*PotStackel(lamH,nuH,Mt);
}

void PotForceBatsleerDejonghe1994(double R, double z, double aD, double cD, double aH, double cH,
                                  double k, double Mt, double *pot, double *fR, double *fZ){
    double lamD, nuD, lamH, nuH;
    Polar2SpheroidalCoordinate(R,z,aD,cD,aH,cH,&lamD,&nuD,&lamH,&nuH);
    double rootLamD = sqrt(lamD), rootNuD = sqrt(nuD);
    double rootLamH = sqrt(lamH), rootNuH = sqrt(nuH);
    double sumD = rootLamD+rootNuD, productD = rootLamD*rootNuD;
    double sumH = rootLamH+rootNuH, productH = rootLamH*rootNuH;
    double sumCubedD = CUBE(sumD), sumCubedH = CUBE(sumH);
    double GM = GravConst*Mt;
    *pot = k*(-GM/sumD) + (1.-k)*(-GM/sumH);
    *fR = -k*dPotStackelFromRoots(GM,R,SQ(cD),productD,sumCubedD)
          - (1.-k)*dPotStackelFromRoots(GM,R,SQ(cH),productH,sumCubedH);
    *fZ = -k*dPotStackelFromRoots(GM,z,SQ(aD),productD,sumCubedD)
          - (1.-k)*dPotStackelFromRoots(GM,z,SQ(aH),productH,sumCubedH);
}

double RhoBatsleerDejonghe1994(double R, double z, double aD, double cD, double aH, double cH, double k, double Mt){
    return 0.e0;
}

double ForceRBatsleerDejonghe1994(double R, double z, double aD, double cD, double aH, double cH, double k, double Mt){
    double gammaD = -SQ(cD);
    double gammaH = -SQ(cH);
    double lamD, nuD, lamH, nuH;
    Polar2SpheroidalCoordinate(R,z,aD,cD,aH,cH,&lamD,&nuD,&lamH,&nuH);
    return -k*dPotStackel(lamD,nuD,Mt,R,-gammaD) - (1.-k)*dPotStackel(lamH,nuH,Mt,R,-gammaH);
}

double ForceZBatsleerDejonghe1994(double R, double z, double aD, double cD, double aH, double cH, double k, double Mt){
    double alphaD = -SQ(aD);
    double alphaH = -SQ(aH);
    double lamD, nuD, lamH, nuH;
    Polar2SpheroidalCoordinate(R,z,aD,cD,aH,cH,&lamD,&nuD,&lamH,&nuH);
    return -k*dPotStackel(lamD,nuD,Mt,z,-alphaD) - (1.-k)*dPotStackel(lamH,nuH,Mt,z,-alphaH);
}

double ForceRBatsleerDejonghe1994Halo(double R, double z, double aD, double cD, double aH, double cH, double k, double Mt){
    double gammaH = -SQ(cH);
    double lamD, nuD, lamH, nuH;
    Polar2SpheroidalCoordinate(R,z,aD,cD,aH,cH,&lamD,&nuD,&lamH,&nuH);
    return -(1.-k)*dPotStackel(lamH,nuH,Mt,R,-gammaH);
}

double ForceZBatsleerDejonghe1994Halo(double R, double z, double aD, double cD, double aH, double cH, double k, double Mt){
    double alphaH = -SQ(aH);
    double lamD, nuD, lamH, nuH;
    Polar2SpheroidalCoordinate(R,z,aD,cD,aH,cH,&lamD,&nuD,&lamH,&nuH);
    return -(1.-k)*dPotStackel(lamH,nuH,Mt,z,-alphaH);
}

double ForceRBatsleerDejonghe1994Disk(double R, double z, double aD, double cD, double aH, double cH, double k, double Mt){
    double gammaD = -SQ(cD);
    double lamD, nuD, lamH, nuH;
    Polar2SpheroidalCoordinate(R,z,aD,cD,aH,cH,&lamD,&nuD,&lamH,&nuH);
    return -k*dPotStackel(lamD,nuD,Mt,R,-gammaD);
}

double ForceZBatsleerDejonghe1994Disk(double R, double z, double aD, double cD, double aH, double cH, double k, double Mt){
    double alphaD = -SQ(aD);
    double lamD, nuD, lamH, nuH;
    Polar2SpheroidalCoordinate(R,z,aD,cD,aH,cH,&lamD,&nuD,&lamH,&nuH);
    return -k*dPotStackel(lamD,nuD,Mt,z,-alphaD);
}



////////////////////////////////////////////
// 3 Components Stackel Model (ref. Famaey & Dejonghe (2003))
static void Polar2SpheroidalCoordinate3(double R, double z, ParamStackel *thin, ParamStackel *thick, ParamStackel *halo){
    // eq(13) of Famaey & Dejonghe (2003)

    double alphaThin  = -SQ(thin->a );
    double alphaThick = -SQ(thick->a);
    double alphaHalo  = -SQ(halo->a );
    double gammaThin  = -SQ(thin->c );
    double gammaThick = -SQ(thick->c);
    double gammaHalo  = -SQ(halo->c );
    double q1         = alphaThin - alphaThick; // eq(13)
    double q2         = alphaThin - alphaHalo ; // eq(13)
    //double q1         = alphaThick - alphaThin; // eq(13)
    //double q2         = alphaHalo  - alphaThin; // eq(13)
    //fprintf(stderr," (R,z) = (%f,%f)\n",R/MWPOT_KPC,z/MWPOT_KPC);
    //fprintf(stderr," -> alpha(thin,thick,halo) = (%f,%f,%f)\n",alphaThin/SQ(MWPOT_KPC),alphaThick/SQ(MWPOT_KPC),alphaHalo/SQ(MWPOT_KPC));
    //fprintf(stderr," -> gamma(thin,thick,halo) = (%f,%f,%f)\n",gammaThin/SQ(MWPOT_KPC),gammaThick/SQ(MWPOT_KPC),gammaHalo/SQ(MWPOT_KPC));
    //fprintf(stderr," -> (q1,q2) = (%f,%f)\n",q1/SQ(MWPOT_KPC),q2/SQ(MWPOT_KPC));
 
    thin->lam  = SpheroidalCoordinate_lam(R,z,alphaThin,gammaThin);
    thin->nu   = SpheroidalCoordinate_nu (R,z,alphaThin,gammaThin);
    if(thin->nu+gammaThin<0.e0){
        //fprintf(stderr," thin: nu = %e gamma = %e\n",thin->nu/SQ(MWPOT_KPC),gammaThin/SQ(MWPOT_KPC));
        thin->nu  += -(thin->nu+gammaThin);
    }
   
    thick->lam = thin->lam + q1;
    thick->nu  = thin->nu  + q1;
    if(thick->nu+gammaThick<0.e0){
        //fprintf(stderr," thick: nu = %e gamma = %e\n",thick->nu/SQ(MWPOT_KPC),gammaThick/SQ(MWPOT_KPC));
        thick->nu += -(thick->nu+gammaThick);
    }
    
    halo->lam  = thin->lam + q2;
    halo->nu   = thin->nu  + q2;
    if(halo->nu+gammaHalo<0.e0){
        //fprintf(stderr," halo: nu = %e gamma = %e\n",halo->nu/SQ(MWPOT_KPC),gammaHalo/SQ(MWPOT_KPC));
        halo->nu  += -(halo->nu+gammaHalo);
    }

    return ;
}

double PotFamaeyDejonghe2003(double R, double z, double Mt, ParamStackel thin, ParamStackel thick, ParamStackel  halo){
    Polar2SpheroidalCoordinate3(R,z,&thin,&thick,&halo);
    return thin.k *PotStackel(thin.lam ,thin.nu ,Mt)
         + thick.k*PotStackel(thick.lam,thick.nu,Mt)
         + halo.k *PotStackel(halo.lam ,halo.nu ,Mt);
}

double ForceRFamaeyDejonghe2003(double R, double z, double Mt, ParamStackel thin, ParamStackel thick, ParamStackel  halo){
    double gammaThin  = -SQ(thin.c );
    double gammaThick = -SQ(thick.c);
    double gammaHalo  = -SQ(halo.c );
    Polar2SpheroidalCoordinate3(R,z,&thin,&thick,&halo);
    return -thin.k *dPotStackel(thin.lam ,thin.nu ,Mt,R,-gammaThin)
           -thick.k*dPotStackel(thick.lam,thick.nu,Mt,R,-gammaThick)
           -halo.k *dPotStackel(halo.lam ,halo.nu ,Mt,R,-gammaHalo);
}

double ForceZFamaeyDejonghe2003(double R, double z, double Mt, ParamStackel thin, ParamStackel thick, ParamStackel  halo){
    double alphaThin  = -SQ(thin.a );
    double alphaThick = -SQ(thick.a);
    double alphaHalo  = -SQ(halo.a );
    Polar2SpheroidalCoordinate3(R,z,&thin,&thick,&halo);
    return -thin.k *dPotStackel(thin.lam ,thin.nu ,Mt,z,-alphaThin)
           -thick.k*dPotStackel(thick.lam,thick.nu,Mt,z,-alphaThick)
           -halo.k *dPotStackel(halo.lam ,halo.nu ,Mt,z,-alphaHalo);
}

double ForceRFamaeyDejonghe2003Thin(double R, double z, double Mt, ParamStackel thin, ParamStackel thick, ParamStackel  halo){
    double gammaThin  = -SQ(thin.c );
    Polar2SpheroidalCoordinate3(R,z,&thin,&thick,&halo);
    return -thin.k *dPotStackel(thin.lam ,thin.nu ,Mt,R,-gammaThin);
}

double ForceRFamaeyDejonghe2003Thick(double R, double z, double Mt, ParamStackel thin, ParamStackel thick, ParamStackel  halo){
    double gammaThick = -SQ(thick.c);
    Polar2SpheroidalCoordinate3(R,z,&thin,&thick,&halo);
    return -thick.k*dPotStackel(thick.lam,thick.nu,Mt,R,-gammaThick);
}

double ForceRFamaeyDejonghe2003Halo(double R, double z, double Mt, ParamStackel thin, ParamStackel thick, ParamStackel  halo){
    double gammaHalo  = -SQ(halo.c );
    Polar2SpheroidalCoordinate3(R,z,&thin,&thick,&halo);
    return -halo.k *dPotStackel(halo.lam ,halo.nu ,Mt,R,-gammaHalo);
}
