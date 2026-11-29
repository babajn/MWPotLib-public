// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later


int KroneckerDelt(int i, int j);

double Factorial(int n);
double GammaFunc(double x);

double LegendreFunc(int l, double x);
double AssociatedLegendreFunc(int l, int m, double x);
double AssociatedLegendreFuncNormalized(int l, int m, double x);
double AssociatedLegendreFunc_deriv(int l, int m, double x);
double AssociatedLegendreFuncNormalized_deriv(int l, int m, double x);

double SphecialHarmonicsFunc(int l, int m, double x);
double SphecialHarmonicsFunc_deriv(int l, int m, double x);
double SphecialHarmonicsFuncYlm_cos(int l, int m, double theta, double phi);
double SphecialHarmonicsFuncYlm_cos_deriv_phi(int l, int m, double theta, double phi);
double SphecialHarmonicsFuncYlm_cos_deriv_theta(int l, int m, double theta, double phi);
double SphecialHarmonicsFuncYlm_sin(int l, int m, double theta, double phi);
double SphecialHarmonicsFuncYlm_sin_deriv_phi(int l, int m, double theta, double phi);
double SphecialHarmonicsFuncYlm_sin_deriv_theta(int l, int m, double theta, double phi);

double GegenbauerFunc(int n, double lambda, double x);

double BesselFuncJ(int m, double x);
double ModifiedBesselI(int n, double x);
double ModifiedBesselI0(double x);
double ModifiedBesselI1(double x);
double ModifiedBesselK(int n, double x);
double ModifiedBesselK0(double x);
double ModifiedBesselK1(double x);

double CompleteEllipticIntegralFirstKindK(double k);
double CompleteEllipticIntegralSecondKindE(double k);

double IncompleteEllipticIntegralFirstKindF(double x, double k);
double IncompleteEllipticIntegralSecondKindE(double x, double k);
