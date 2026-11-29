// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

#include "config.h"
#include "Integrators.h"


void GetIntegratorSchemeName(int ModelID, char *fname){
    if(ModelID==IntegrationLeapFrog)
         sprintf(fname,"LeapFrog");
    if(ModelID==IntegrationRK4th)
        sprintf(fname,"4th_Runge-Kutta");
    if(ModelID==IntegrationRK6th)
        sprintf(fname,"6th_Runge-Kutta");
    if(ModelID==IntegrationDP54)
        sprintf(fname,"Dormand-Price_54");
    if(ModelID==Integration4thSymplectic)
        sprintf(fname,"4th_symplectic");
    if(ModelID==Integration6thSymplectic)
        sprintf(fname,"6th_symplectic");
    if(ModelID==Integration4thHermite)
        sprintf(fname,"4th_Hermite");
    if(ModelID==IntegrationRotating)
        sprintf(fname,"RotatingFrame");
    return ;
}

double MWPotKick(double p, double a, double dt){
    return p + dt*a;
}
double MWPotDrift(double q, double p, double dt){
    return q + dt*p;
}
double MWPotIntegratorLeapFrog(double t, double dt, double *q, double *p, double *a, double *pot, 
                        void (*force_func)(double t, double *q, double *a, double *pot)){
#if 1   // K(dt/2)-D(dt)-K(dt/2) method
    double q0[3], p0[3], a0[3], p12[3];
    for(int dim=0; dim<3; dim++){
        q0[dim] = q[dim];
        p0[dim] = p[dim];
        a0[dim] = a[dim];
    }

    // kick: v(i+1/2) = v(i) + a(i)*dt/2
    for(int dim=0; dim<3; dim++)
        p12[dim] = MWPotKick(p0[dim],a0[dim],0.5*dt);
    // drift: x(i+1) = x(i) + v(i+1/2)*dt
    for(int dim=0; dim<3; dim++)
        q[dim]  = MWPotDrift(q0[dim],p12[dim],dt);
    // calc. a(i+1)
    force_func(t+dt,q,a,pot);
    // kick: v(i+1) = v(i+1/2) + a(i+1)*dt/2
    for(int dim=0; dim<3; dim++)
        p[dim]  = MWPotKick(p12[dim],a[dim],0.5*dt);

    return t+dt;
#else   // D(dt/2)-K(dt)-D(dt/2) method
    double q12[3], a12[3], pot12;
    double q0[3], p0[3];
    for(int dim=0; dim<3; dim++){
        q0[dim] = q[dim];
        p0[dim] = p[dim];
    }

    // drift: x(i+1/2) = x(i) + v(i)*dt/2
    for(int dim=0; dim<3; dim++)
        q12[dim] = MWPotDrift(q0[dim],p0[dim],0.5*dt);
    // kick: v(i+1) = v(i) + a(i+1/2)*dt
    force_func(t+0.5*dt,q12,a12,pot12);    // a(i+1/2)
    for(int dim=0; dim<3; dim++)
        p[dim] = MWPotKick(p0[dim],a12[dim],dt);
    // drift: x(i+1) = x(i+1/2) + v(i+1)*dt/2
    for(int dim=0; dim<3; dim++)
        q[dim] = MWPotDrift(q12[dim],p[dim],0.5*dt);

    return t+dt;
#endif
}

static void get_force_rot_frame(double *x, double *v_rot, double *a_in, double *a_rot, double Wp){
    a_rot[0] = a_in[0] + SQ(Wp)*x[0] + 2.*Wp*v_rot[1];
    a_rot[1] = a_in[1] + SQ(Wp)*x[1] - 2.*Wp*v_rot[0];
    a_rot[2] = a_in[2];
    return ;
}
static void get_force_jerk_rot_frame(double *x, double *v_rot, double *a_in, double *jerk_in, double *a_rot, double *jerk_rot, double Wp){
    a_rot[0] = a_in[0] + SQ(Wp)*x[0] + 2.*Wp*v_rot[1];
    a_rot[1] = a_in[1] + SQ(Wp)*x[1] - 2.*Wp*v_rot[0];
    a_rot[2] = a_in[2];

    // eq(5) of Berentzen & Athanassoula, 2012, MNRAS, 419, 3244
    jerk_rot[0] = jerk_in[0] + SQ(Wp)*v_rot[0] + 2.*Wp*a_rot[1];
    jerk_rot[1] = jerk_in[1] + SQ(Wp)*v_rot[1] - 2.*Wp*a_rot[0];
    jerk_rot[2] = jerk_in[2];

    return ;
}
double MWPotIntegratorRotatingFrame(double t, double dt, double *q, double *p, double *a, double *pot, double Wp,
                        void (*force_func)(double t, double *q, double *a, double *pot)){
    double q0[3], p0[3], a0[3], p12[3], a1[3];
    for(int dim=0; dim<3; dim++){
        q0[dim] = q[dim];
        p0[dim] = p[dim];
        a0[dim] = a[dim];
    }
#if 0 
    /// eq.(33) of Pfenniger & Friedli (1991), A&A, 270, 561
    double xi   = 0.5*Wp*dt;
    double facB = 1./(1.+SQ(xi));
    double facC = dt/(1.+SQ(xi));
    double B[2][2], C[2][2];
    B[0][0] = facB*(1-SQ(xi));
    B[1][0] = facB*( 2*xi   );
    B[0][1] = facB*(-2*xi   );
    B[1][1] = facB*(1-SQ(xi));
    C[0][0] = facC*(1. );
    C[1][0] = facC*( xi);
    C[0][1] = facC*(-xi);
    C[1][1] = facC*(1. );
    // kick: v(i+1/2) = v(i) + a(i)*dt/2
    p12[0] = B[0][0]*p0[0]+B[1][0]*p0[1] + (C[0][0]*a0[0]+C[1][0]*a0[1])*0.5;
    p12[1] = B[0][1]*p0[0]+B[1][1]*p0[1] + (C[0][1]*a0[0]+C[1][1]*a0[1])*0.5;
    p12[2] = p0[2] + a0[2]*dt*0.5;
    // drift: x(i+1) = x(i) + v(i+1/2)*dt
    q[0]   = B[0][0]*q0[0]+B[1][0]*q0[1] + C[0][0]*p12[0]+C[1][0]*p12[1];
    q[1]   = B[0][1]*q0[0]+B[1][1]*q0[1] + C[0][1]*p12[0]+C[1][1]*p12[1];
    q[2]   = q0[2] + p12[2]*dt;
    // calc. a(i+1)
    force_func(t+dt,q,a,pot);
    for(int dim=0; dim<3; dim++)
        a1[dim] = a[dim];
    // kick: v(i+1) = v(i+1/2) + a(i+1)*dt/2
    p[0]   = B[0][0]*p12[0]+B[1][0]*p12[1] + (C[0][0]*a1[0]+C[1][0]*a1[1])*0.5;
    p[1]   = B[0][1]*p12[0]+B[1][1]*p12[1] + (C[0][1]*a1[0]+C[1][1]*a1[1])*0.5;
    p[2]   = p12[2] + a1[2]*dt*0.5;
#else
    if(Wp==0.e0){ //// leapfrog method
        // kick: v(i+1/2) = v(i) + a(i)*dt/2
        for(int dim=0; dim<3; dim++)
            p12[dim] = MWPotKick(p0[dim],a0[dim],0.5*dt);
        // drift: x(i+1) = x(i) + v(i+1/2)*dt
        for(int dim=0; dim<3; dim++)
            q[dim]  = MWPotDrift(q0[dim],p12[dim],dt);
        // calc. a(i+1)
        force_func(t+dt,q,a,pot);
        for(int dim=0; dim<3; dim++)
            a1[dim] = a[dim];
        // kick: v(i+1) = v(i+1/2) + a(i+1)*dt/2
        for(int dim=0; dim<3; dim++)
            p[dim]  = MWPotKick(p12[dim],a1[dim],0.5*dt);
    }else{
        //fprintf(stderr," Wp = %f\n",Wp/(MWPOT_KMS/MWPOT_KPC));
#if 0
        // appendix of Martinez-Barbosa et al., 2015, MNRAS, 446, 823
        double rot = 2.*Wp*dt;
        double fx  = 0.5*(a0[0]+SQ(Wp)*q0[0])/Wp;
        double fy  = 0.5*(a0[1]+SQ(Wp)*q0[1])/Wp;
        // kick: v(i+1) <- v(i)
        p[0] = (p0[0]-fy)*cos(rot) + (p0[1]+fx)*sin(rot) + fy;
        p[1] = (p0[0]-fy)*sin(rot) + (p0[1]+fx)*cos(rot) - fx;
        p[2] =  p0[2] + a0[2]*dt;
        // drift: x(i+1) = x(i) + v(i+1)*dt
        for(int dim=0; dim<3; dim++)
            q[dim] = q0[dim] + p[dim]*dt;

        force_func(t+dt,q,a,pot);
#else
        // kick: v(i+1/2) = v(i) + a(i)*dt/2
        get_force_rot_frame(q0,p0,a,a0,Wp); // a(inertia) -> a0(rot) 
        for(int dim=0; dim<3; dim++)
            p12[dim] = MWPotKick(p0[dim],a0[dim],0.5*dt);
        // drift: x(i+1) = x(i) + v(i+1/2)*dt
        for(int dim=0; dim<3; dim++)
            q[dim]  = MWPotDrift(q0[dim],p12[dim],dt);
        // calc. a(i+1)
        force_func(t+dt,q,a,pot);
        // kick: v(i+1) = v(i+1/2) + a(i+1)*dt/2
        get_force_rot_frame(q,p12,a,a1,Wp); // a(inertia) -> a1(rot) predictor w/ v(i+1/2)
        for(int dim=0; dim<3; dim++)
            p[dim]  = MWPotKick(p12[dim],a1[dim],0.5*dt);   // v(i+1) predictor
        // kick: v(i+1) = v(i+1/2) + a(i+1)*dt/2
        get_force_rot_frame(q,p,a,a1,Wp); // a(inertia) -> a1(rot) w/ v(i+1)
        for(int dim=0; dim<3; dim++)
            p[dim]  = MWPotKick(p12[dim],a1[dim],0.5*dt);
#endif
    }
#endif
    return t+dt;
}

double MWPotIntegratorRungeKutta4th(double t, double dt, double *q, double *p, double *a, double *pot, 
                        void (*force_func)(double t, double *q, double *a, double *pot)){

    double x0[3], x1[3], x2[3], x3[3];
	double v0[3], v1[3], v2[3], v3[3];
	double a0[3], a1[3], a2[3], a3[3];
    double pot0, pot1, pot2, pot3;
	
    for(int dim=0;dim<3;dim++){
	    x0[dim] = q[dim];
	    v0[dim] = p[dim];
        a0[dim] = a[dim];
    }
    pot0 = *pot;    
	
    for(int dim=0;dim<3;dim++){
	    x1[dim] = x0[dim] + 0.5*dt*v0[dim];
	    v1[dim] = v0[dim] + 0.5*dt*a0[dim];
    }
    force_func(t+0.5*dt,x1,a1,&pot1);
	
    for(int dim=0;dim<3;dim++){
	    x2[dim] = x0[dim] + 0.5*dt*v1[dim];
	    v2[dim] = v0[dim] + 0.5*dt*a1[dim];
    }
    force_func(t+0.5*dt,x2,a2,&pot2);
	
    for(int dim=0;dim<3;dim++){
	    x3[dim] = x0[dim] + dt*v2[dim];
	    v3[dim] = v0[dim] + dt*a2[dim];
    }
    force_func(t+dt,x3,a3,&pot3);
	
    for(int dim=0;dim<3;dim++){
	    q[dim] = x0[dim] + dt*(v0[dim] + 2.*v1[dim] + 2.*v2[dim] + v3[dim])/6.;
	    p[dim] = v0[dim] + dt*(a0[dim] + 2.*a1[dim] + 2.*a2[dim] + a3[dim])/6.;
    }
    force_func(t+dt,q,a,pot);

    return t+dt;
}


static inline double IntegrateSymplectic(double t, double dt, double *q, double *p, double *a, double *pot,
                                         void (*force_func)(double, double *, double *, double *),
                                         void (*context_force)(double, double *, double *, double *, void *),
                                         void *context, const double drift[], const double kick[], int kicks){
    double stage_time = t;
    double stage_acc[3], stage_pot;
    for(int stage=0; stage<kicks; stage++){
        double drift_step = drift[stage]*dt;
        for(int dim=0; dim<3; dim++)
            q[dim] = MWPotDrift(q[dim],p[dim],drift_step);
        stage_time += drift_step;

        if(context_force)
            context_force(stage_time,q,stage_acc,&stage_pot,context);
        else
            force_func(stage_time,q,stage_acc,&stage_pot);
        double kick_step = kick[stage]*dt;
        for(int dim=0; dim<3; dim++)
            p[dim] = MWPotKick(p[dim],stage_acc[dim],kick_step);
    }

    for(int dim=0; dim<3; dim++)
        q[dim] = MWPotDrift(q[dim],p[dim],drift[kicks]*dt);
    if(context_force)
        context_force(t+dt,q,a,pot,context);
    else
        force_func(t+dt,q,a,pot);
    return t+dt;
}

static const double symplectic4_drift[] = {
    0.6756035959798289, -0.1756035959798288, -0.1756035959798288, 0.6756035959798289
};
static const double symplectic4_kick[] = {
    1.3512071919596578, -1.7024143839193153, 1.3512071919596578
};

double MWPotIntegratorSymplectic4th(double t, double dt, double *q, double *p, double *a, double *pot,
                        void (*force_func)(double t, double *q, double *a, double *pot)){
    return IntegrateSymplectic(t,dt,q,p,a,pot,force_func,NULL,NULL,symplectic4_drift,symplectic4_kick,3);
}

double MWPotIntegratorSymplectic4thWithContext(double t, double dt, double *q, double *p, double *a, double *pot,
                        void (*force_func)(double t, double *q, double *a, double *pot, void *context),
                        void *context){
    return IntegrateSymplectic(t,dt,q,p,a,pot,NULL,force_func,context,symplectic4_drift,symplectic4_kick,3);
}

double MWPotIntegratorSymplectic6th(double t, double dt, double *q, double *p, double *a, double *pot,
                        void (*force_func)(double t, double *q, double *a, double *pot)){
    static const double drift[] = {
        0.392256805238780, 0.510043411918458, -0.471053385409758, 0.0687531682525198,
        0.0687531682525198, -0.471053385409758, 0.510043411918458, 0.392256805238780
    };
    static const double kick[] = {
        0.784513610477560, 0.235573213359357, -1.177679984178871, 1.31518632068391,
        -1.177679984178871, 0.235573213359357, 0.784513610477560
    };
    return IntegrateSymplectic(t,dt,q,p,a,pot,force_func,NULL,NULL,drift,kick,7);
}


// Jerk da/dt along the orbit through (q, p) at time t, from a central difference over h.
// It includes both v.grad(a) and any explicit time dependence of the force (e.g. a rotating bar).
// Exactly one of force4 (with potential) and force3 (without) is used.
static void JerkAlongOrbit(double t, double h, double *q, double *p, double *jk,
                           void (*force4)(double t, double *q, double *a, double *pot),
                           void (*force3)(double t, double *q, double *a)){
    double qp[3], qm[3], ap[3], am[3], pot;
    for(int dim=0;dim<3;dim++){
        qp[dim] = q[dim] + h*p[dim];
        qm[dim] = q[dim] - h*p[dim];
    }
    if(force4!=NULL){
        force4(t+h,qp,ap,&pot);
        force4(t-h,qm,am,&pot);
    }else{
        force3(t+h,qp,ap);
        force3(t-h,qm,am);
    }
    for(int dim=0;dim<3;dim++)
        jk[dim] = (ap[dim]-am[dim])/(2.*h);
    return ;
}
// step of the central difference relative to the time step: its error ~ (h/T)^2 is far below
// the O(dt^5) truncation error of the Hermite step, and round-off ~ eps/h stays negligible
#define HERMITE_JERK_STEP (1.e-3)

void MWPotHermite4thInitialJerk(double t, double dt, double *q, double *p, double *jk,
                        void (*force_func)(double t, double *q, double *a, double *pot)){
    JerkAlongOrbit(t,HERMITE_JERK_STEP*dt,q,p,jk,force_func,NULL);
    return ;
}

/// ref. Makino & Aarseth, 1992, PASJ, 44,141
//       section 3.4.4 of Binney & Tremaine 2008
void MWPotPredictHermite4th(double dt, double *q0, double *p0, double *a0, double *jk0, double *q_pre, double *p_pre){
    // x_p = x0 + v0*dt + a0*dt^2/2 + jk0*dt^3/6
    // v_p = v0 + a0*dt + jk0*dt^2/2
    double dt2 = SQ(dt);
    double dt3 = dt*dt2;
    for(int dim=0;dim<3;dim++){
        q_pre[dim] = q0[dim] + dt*p0[dim] + dt2*a0[dim] /2. + dt3*jk0[dim]/6.;
        p_pre[dim] = p0[dim] + dt*a0[dim] + dt2*jk0[dim]/2.;
    }
    return ;
}
void MWPotCorrectHermite4th(double dt, double *q_pre, double *p_pre, double *a0, double *jk0, double *q1, double *p1, double *a1, double *jk1){
    double dt2 = SQ(dt);
    double dt3 = dt*dt2;
    double dt4 = dt*dt3;
    double dt5 = dt*dt4;
#if 1
    // coefficient; eq(6) of Makino & Aarseth 1992
    double a0_2[3], a0_3[3];
    for(int dim=0;dim<3;dim++){
        a0_2[dim] = 2.*(-3.*(a0[dim]-a1[dim])-dt*(2.*jk0[dim]+jk1[dim]))/dt2;
        a0_3[dim] = 6.*( 2.*(a0[dim]-a1[dim])+dt*(   jk0[dim]+jk1[dim]))/dt3;
    }
    // correcdor; eq(6) of Makino & Aarseth 1992
    double q_cor[3], p_cor[3];
    for(int dim=0;dim<3;dim++){
        q1[dim] = q_pre[dim] + dt4*a0_2[dim]/24. + dt5*a0_3[dim]/120.0;
        p1[dim] = p_pre[dim] + dt3*a0_2[dim]/6.  + dt4*a0_3[dim]/24.  ;
    }
#else
    // eq.(3.17c,d) of Binney & Tremaine 2008
    for(int dim=0;dim<3;dim++){
        p1[dim] = p0[dim] + (a0[dim]+a1[dim])*dt/2. + (jk0[dim]-jk1[dim])*dt2/12.;
        q1[dim] = q0[dim] + (7.*a0[dim]+3.*a1[dim])*dt2/20. + (3*jk0[dim]-2.*jk1[dim])*dt3/60.;
    }
#endif
    return ;
}
double MWPotIntegratorHermite4th(double t, double dt, double *q, double *p, double *a, double *jk, double *pot,
                        void (*force_func)(double t, double *q, double *a, double *pot)){

    double dt2 = SQ(dt);
    double dt3 = dt*dt2;
    double dt4 = dt*dt3;
    double dt5 = dt*dt4;
    double q0[3], p0[3], a0[3], jk0[3], pot0;
    double q1[3], p1[3], a1[3], jk1[3], pot1;
    pot0 = *pot;
    for(int dim=0; dim<3; dim++){
        q0 [dim] = q [dim];
        p0 [dim] = p [dim];
        a0 [dim] = a [dim];
        jk0[dim] = jk[dim];
    }

    // predictor
    double q_pre[3], p_pre[3];
    MWPotPredictHermite4th(dt,q0,p0,a0,jk0,q_pre,p_pre);

    // eval. a1, jk1 at the predicted position (PEC scheme); a first-order estimate
    // (a1-a0)/dt of the jerk would reduce the method to third order
    force_func(t+dt,q_pre,a1,&pot1);
    JerkAlongOrbit(t+dt,HERMITE_JERK_STEP*dt,q_pre,p_pre,jk1,force_func,NULL);
   
    // corrector
    MWPotCorrectHermite4th(dt,q_pre,p_pre,a0,jk0,q1,p1,a1,jk1);
    
    for(int dim=0;dim<3;dim++){
        q [dim] = q1 [dim];
        p [dim] = p1 [dim];
        a [dim] = a1 [dim];
        jk[dim] = jk1[dim];
    }
    *pot = pot1;
     
    return t+dt;
}


/// ref. Fujii et al., 2007, PASJ, 59, 1095
// Bridge scheme: half kick by the external force, a 4th-order Hermite step under the internal
// force (force_func), and another half kick by the external force; second order in dt overall.
// a_ext is the external acceleration at (t, q) on input and at (t+dt, q) on output.
double MWPotIntegratorBridge(double t, double dt, double *q, double *p, double *a_ext,
                        void (*ext_force)(double t, double *q, double *a),
                        void (*force_func)(double t, double *q, double *a)){
    /// eq.(25); 1st kick by the external force
    for(int dim=0; dim<3; dim++)
        p[dim] = MWPotKick(p[dim],a_ext[dim],0.5*dt);

    /// eq.(26)(27); 4th Hermite step under the internal force
    double h = HERMITE_JERK_STEP*dt;
    double a0[3], jk0[3], a1[3], jk1[3], q_pre[3], p_pre[3];
    force_func(t,q,a0);
    JerkAlongOrbit(t,h,q,p,jk0,NULL,force_func);
    MWPotPredictHermite4th(dt,q,p,a0,jk0,q_pre,p_pre);
    force_func(t+dt,q_pre,a1);
    JerkAlongOrbit(t+dt,h,q_pre,p_pre,jk1,NULL,force_func);
    MWPotCorrectHermite4th(dt,q_pre,p_pre,a0,jk0,q,p,a1,jk1);

    /// eq.(28); 2nd kick by the external force at the new position
    ext_force(t+dt,q,a_ext);
    for(int dim=0; dim<3; dim++)
        p[dim] = MWPotKick(p[dim],a_ext[dim],0.5*dt);

    return t+dt;
}
