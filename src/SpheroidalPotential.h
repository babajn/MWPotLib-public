// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

// Nuclear stellar disk (NSD) models. The gravitational fields return NaN until implemented.
double RhoNSDLaunhardt2002(double R, double z, double rho0[2], double R0[2], double z0, double nR, double nz);
void PotAccNSDLaunhardt2002(double R, double z, double rho[2], double R0[2], double z0, double nR, double nz, double *aR, double *az, double *pot);
double PotNSDLaunhardt2002(double R, double z, double rho[2], double R0[2], double z0, double nR, double nz);
double ForceRNSDLaunhardt2002(double R, double z, double rho[2], double R0[2], double z0, double nR, double nz);
double ForceZNSDLaunhardt2002(double R, double z, double rho[2], double R0[2], double z0, double nR, double nz);
double RhoNSDChatzopoulos2015(double R, double z, double rho0, double a0, double q, double gamma);
void PotAccNSDChatzopoulos2015(double R, double z, double rho0, double a0, double q, double gamma, double *aR, double *az, double *pot);
double PotNSDChatzopoulos2015(double R, double z, double rho0, double a0, double q, double gamma);
double ForceRNSDChatzopoulos2015(double R, double z, double rho0, double a0, double q, double gamma);
double ForceZNSDChatzopoulos2015(double R, double z, double rho0, double a0, double q, double gamma);
double RhoNSDGallegoCano2020(double R, double z, double rho0[2], double R0[2], double n[2], double q);
void PotAccNSDGallegoCano2020(double R, double z, double rho0[2], double R0[2], double n[2], double q, double *aR, double *az, double *pot);
double PotNSDGallegoCano2020(double R, double z, double rho0[2], double R0[2], double n[2], double q);
double ForceRNSDGallegoCano2020(double R, double z, double rho0[2], double R0[2], double n[2], double q);
double ForceZNSDGallegoCano2020(double R, double z, double rho0[2], double R0[2], double n[2], double q);
