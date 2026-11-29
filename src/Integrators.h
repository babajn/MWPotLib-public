// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef __INTEGRATORS_H_INCLUDED__
#define __INTEGRATORS_H_INCLUDED__

enum {
    IntegrationLeapFrog,        // LeapFrog method (2nd-order symplectic method)
    IntegrationRK4th,           // 4th-order Runge-Kutta method
    IntegrationRK6th,           // 6th-order Runge-Kutta method
    IntegrationDP54,            // Dormand-Price 5(4) method
    Integration4thSymplectic,   // 4th-order symplectic method (Forest & Ruth 1990, eq(4.9)) 
    Integration6thSymplectic,   // 6th-order symplectic method (Kinoshita et al. 1991)
    Integration4thHermite,      // 4th-order Hermite method (Makino & Aarseth 1992)
    IntegrationRotating,        // Rotating Frame LeapFrog method (2nd-order symplectic method)
    NumberOfIntegrationMethods,
};

#endif  //__INTEGRATORS_H_INCLUDED__


void GetIntegratorSchemeName(int ModelID, char *fname);

double MWPotIntegratorLeapFrog(double t, double dt, double *q, double *p, double *a, double *pot, 
                        void (*force_func)(double t, double *q, double *a, double *pot));
double MWPotIntegratorRotatingFrame(double t, double dt, double *q, double *p, double *a, double *pot, double Wp,
                        void (*force_func)(double t, double *q, double *a, double *pot));
double MWPotIntegratorRungeKutta4th(double t, double dt, double *q, double *p, double *a, double *pot, 
                        void (*force_func)(double t, double *q, double *a, double *pot));
double MWPotIntegratorSymplectic4th(double t, double dt, double *q, double *p, double *a, double *pot, 
                        void (*force_func)(double t, double *q, double *a, double *pot));
// Passes context to each force evaluation, including the final one at t+dt.
double MWPotIntegratorSymplectic4thWithContext(double t, double dt, double *q, double *p, double *a, double *pot,
                        void (*force_func)(double t, double *q, double *a, double *pot, void *context),
                        void *context);
double MWPotIntegratorSymplectic6th(double t, double dt, double *q, double *p, double *a, double *pot, 
                        void (*force_func)(double t, double *q, double *a, double *pot));
// 4th-order Hermite (PEC): on output a, jk and pot refer to the predicted position at t+dt,
// as in Makino & Aarseth (1992). Set the initial jk with MWPotHermite4thInitialJerk().
double MWPotIntegratorHermite4th(double t, double dt, double *q, double *p, double *a, double *jk, double *pot,
                        void (*force_func)(double t, double *q, double *a, double *pot));
void MWPotHermite4thInitialJerk(double t, double dt, double *q, double *p, double *jk,
                        void (*force_func)(double t, double *q, double *a, double *pot));
// Bridge scheme (Fujii et al. 2007): a_ext = ext_force(t, q) on input, ext_force(t+dt, q) on output.
double MWPotIntegratorBridge(double t, double dt, double *q, double *p, double *a_ext,
                        void (*ext_force)(double t, double *q, double *a),
                        void (*force_func)(double t, double *q, double *a));

