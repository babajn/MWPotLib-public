// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

void ResetMultipoleExpansion(void);
// rlim and the density callback use the build's native length and density units.
// dlnrad is the logarithmic step in decades. Angles are in radians.
void InitializeMultipoleExpansion(int lmax, int mmax, double rlim[], double dlnrad, double dphi, double dcos, double(*rho_fun)(double r, double phi, double theta));
void PotAccME(double t, double r, double phi, double theta, double *rho, double *pot, double *a_rad, double *a_phi, double *a_theta);
void PotAccMEComponent(int l, int m, double r, double phi, double theta, double *rho, double *pot, double *a_rad, double *a_phi, double *a_theta);
void PotAccMEComponentAzimuthalMoment(int m, double r, double phi, double theta, double *rho, double *pot, double *a_rad, double *a_phi, double *a_theta);
void PotAccMEComponentMeridionalMoment(int l, double r, double phi, double theta, double *rho, double *pot, double *a_rad, double *a_phi, double *a_theta);
