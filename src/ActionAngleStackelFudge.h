// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

void InitializeActionForStackelPotential(int ModelID);
#ifdef TACT_STACKEL_FUDGE
void DetermineStackelFudgeBoundary(double E, double Lz, double I3);
void GetOrbitalPatametersMackerethBoby2018(double *rperi, double *rapo, double *zmax, double *ecc);
void DetermineStackelFudgeReferencePoint(double E, double Lz, double I3);
double StackelFudgeU(double u);
double StackelFudgeV(double v);
double PotentialStackelFudge(double u, double v);
double Momentum_u_StackelFudge(double u, double E, double Lz, double I3);
double Momentum_v_StackelFudge(double v, double E, double Lz, double I3);
double ActionJr_StackelFudge(double E, double Lz, double I3);
double ActionJz_StackelFudge(double E, double Lz, double I3);
void CalcActionWithStackelFudge(double x[3], double v[3], double *Jr, double *Jphi, double *Jz);
#else
void CalcActionWithStackelFudge(double x[], double v[], double *Jr, double *Jphi, double *Jz, void *params);
#endif

