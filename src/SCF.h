// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later


// Particle masses, radii, times and dimensional results use the build's native units.
// All angles are in radians.
void InitializeMultipoleCoefficientsHernquistOstriker1992(int n, int l, int m);
void ResetMultipoleCoefficientsHernquistOstriker1992(void);
void CalcMultipoleCoefficientsHernquistOstriker1992(int Npar, double *mass, double *r, double *phi, double *theta);
// At r=0, the outputs are limits along the ray specified by phi and theta.
// On the polar axis at r>0, the angular accelerations are limits at fixed phi.
void RhoPotAccHernquistOstriker1992(double t, double r, double phi, double theta, 
                                    double *rho, double *pot, double *a_rad, double *a_phi, double *a_theta);

void InitializeMultipoleCoefficientsAokiIye1978(void);
void ResetMultipoleCoefficientsAokiIye1978(void);
void CalcMultipoleCoefficientsAokiIye1978(int Npar, double *mass, double *R, double *phi, double *z);
void RhoPotAccAokiIye1978(double t, double R, double phi, double z, 
                                    double *rho, double *pot, double *a_R, double *a_phi, double *a_z);
void RhoPotAccAokiIye1978ThickDisk(double t, double R, double phi, double z, 
                          double *rho, double *pot, double *a_R, double *a_phi, double *a_z);
void RhoPotAccAokiIye1978ThickDiskMPI(double t, double R, double phi, double z, 
                          double *rho, double *pot, double *a_R, double *a_phi, double *a_z);
