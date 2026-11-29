// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

double SemiMajorAxisKepler(double L, double ecc, double Mb);
double PotKepler(double r, double Mc);
double EnergyKepler(double L, double ecc, double Mb);
double ForceKepler(double r, double Mc);
double ForceRKepler(double R, double z, double Mc);
double ForceZKepler(double R, double z, double Mc);
double PeriodRadialKepler(double L, double ecc, double Mb);
double PeriodAzimuthalKepler(double L, double ecc, double Mb);
double ActionRadialKepler(double E, double L, double Lz, double Mb);
double ActionAzimuthalKepler(double E, double L, double Lz, double Mb);
double ActionLatitudinalKepler(double E, double L, double Lz, double Mb);
void ActionKepler(double E, double L, double Lz, double Mb, double *Jr, double *Jphi, double *Jtheta);
double FrequencyRadialKepler(double E, double L, double Lz, double Mb);
double FrequencyAzimuthalKepler(double E, double L, double Lz, double Mb);
double FrequencyLatitudinalKepler(double E, double L, double Lz, double Mb);
void FrequencyKepler(double E, double L, double Lz, double Mb, double *Omega_r, double *Omega_phi, double *Omega_theta);

double MrHomogeneous(double r, double Mc, double Rc);
double RhoHomogeneous(double r, double Mc, double Rc);
double PotHomogeneous(double r, double Mc, double Rc);
double ForceHomogeneous(double r, double Mc, double Rc);
double ForceRHomogeneous(double R, double z, double Mc, double Rc);
double ForceZHomogeneous(double R, double z, double Mc, double Rc);
double FrequencyHomogeneous(double r, double Mc, double Rc);
double PeriodRadialHomogeneous(double r, double Mc, double Rc);
double PeriodAzimuthalHomogeneous(double r, double Mc, double Rc);

double MrIsochrone(double r, double Mb, double Rb);
double RhoIsochrone(double r, double Mb, double Rb);
double PotIsochrone(double r, double Mb, double Rb);
double ForceIsochrone(double r, double Mb, double Rb);
double ForceRIsochrone(double R, double z, double Mb, double Rb);
double ForceZIsochrone(double R, double z, double Mb, double Rb);
double PeriodRadialIsochrone(double L, double E, double Mb, double Rb);
double PeriodAzimuthalIsochrone(double L, double E, double Mb, double Rb);
double ActionRadialIsochrone(double E, double L, double Lz, double Mb, double Rb);
double ActionAzimuthalIsochrone(double E, double L, double Lz, double Mb, double Rb);
double ActionLatitudinalIsochrone(double E, double L, double Lz, double Mb, double Rb);
void ActionIsochrone(double E, double L, double Lz, double Mb, double Rb, double *Jr, double *Jphi, double *Jtheta);
double FrequencyRadialIsochrone(double E, double L, double Lz, double Mb, double Rb);
double FrequencyAzimuthalIsochrone(double E, double L, double Lz, double Mb, double Rb);
double FrequencyLatitudinalIsochrone(double E, double L, double Lz, double Mb, double Rb);
void FrequencyIsochrone(double E, double L, double Lz, double Mb, double Rb, double *Omega_r, double *Omega_phi, double *Omega_theta);

double MrPlummer(double r, double Mc, double Rc);
double RhoPlummer(double r, double Mc, double Rc);
double PotPlummer(double r, double Mc, double Rc);
double ForcePlummer(double r, double Mc, double Rc);
double ForceRPlummer(double R, double z, double Mc, double Rc);
double ForceZPlummer(double R, double z, double Mc, double Rc);

double MrModifiedHubble(double r, double rho0, double Rc);
double RhoModifiedHubble(double r, double rho0, double Rc);
double PotModifiedHubble(double r, double rho0, double Rc);
double ForceModifiedHubble(double r, double rho0, double Rc);
double ForceRModifiedHubble(double R, double z, double rho0, double Rc);
double ForceZModifiedHubble(double R, double z, double rho0, double Rc);

double MrBurkert(double r, double Mc, double Rc);
double RhoBurkert(double r, double Mc, double Rc);
double PotBurkert(double r, double Mc, double Rc);
double ForceBurkert(double r, double Mc, double Rc);
double ForceRBurkert(double R, double z, double Mc, double Rc);
double ForceZBurkert(double R, double z, double Mc, double Rc);

double MrPowerLaw(double r, double Mc, double Rc, double alpha);
double RhoPowerLaw(double r, double Mc, double Rc, double alpha);
double PotPowerLaw(double r, double Mc, double Rc, double alpha);
double ForcePowerLaw(double r, double Mc, double Rc, double alpha);
double ForceRPowerLaw(double R, double z, double Mc, double Rc, double alpha);
double ForceZPowerLaw(double R, double z, double Mc, double Rc, double alpha);

double MrTruncatedPowerLaw(double r, double Mc, double Rc, double alpha);
double RhoTruncatedPowerLaw(double r, double Mc, double Rc, double alpha);
double PotTruncatedPowerLaw(double r, double Mc, double Rc, double alpha);
double ForceTruncatedPowerLaw(double r, double Mc, double Rc, double alpha);
double ForceRTruncatedPowerLaw(double R, double z, double Mc, double Rc, double alpha);
double ForceZTruncatedPowerLaw(double R, double z, double Mc, double Rc, double alpha);

double MrHernquist(double r, double Mb, double Rb);
double RhoHernquist_0(double Mb, double Rb);
double RhoHernquist(double r, double Mb, double Rb);
double SigvHernquist(double r, double Mb, double Rb);
double PotHernquist(double r, double Mb, double Rb);
double ForceHernquist(double r, double Mb, double Rb);
double ForceRHernquist(double R, double z, double Mb, double Rb);
double ForceZHernquist(double R, double z, double Mb, double Rb);
double MrHernquistQ(double R, double z, double Mb, double Rmj, double Rmn);
double RhoHernquistQ(double R, double z, double Mb, double Rmj, double Rmn);

double HernquistScaleLengthFromNFW(double Rs, double Cnfw);
double NFWScaleLengthFromHernquits(double Rb, double Cnfw);

double MrNFW(double r, double Mh, double Rh, double Cnfw);
double RhoNFW_0(double Mh, double Rh, double Cnfw);
double RhoNFW(double r, double Mh, double Rh, double Cnfw);
double Vcdm2NFW(double r, double Mh, double Rh, double Cnfw);
double SigvNFW(double r, double Mh, double Rh, double Cnfw);
double PotNFW(double r, double Mh, double Rh, double Cnfw);
double ForceNFW(double r, double Mh, double Rh, double Cnfw);
double ForceRNFW(double R, double z, double Mh, double Rh, double Cnfw);
double ForceZNFW(double R, double z, double Mh, double Rh, double Cnfw);

double RhoNFW_Rs(double r, double Mh, double Rs);
double PotNFW_Rs(double r, double Mh, double Rs);
double Vcdm2NFW_Rs(double r, double Mh, double Rs);
double SigvNFW_Rs(double r, double Mh, double Rs);
double ForceNFW_Rs(double r, double Mh, double Rs);
double ForceRNFW_Rs(double R, double z, double Mh, double Rs);
double ForceZNFW_Rs(double R, double z, double Mh, double Rs);

double MrLogarithmic(double r, double Vh, double Rh);
double RhoLogarithmic(double r, double Vh, double Rh);
double PotLogarithmic(double r, double Vh, double Rh);
double ForceLogarithmic(double r, double Vh, double Rh);
double ForceRLogarithmic(double R, double z, double Vh, double Rh);
double ForceZLogarithmic(double R, double z, double Vh, double Rh);

double RhoLogarithmicQ(double R, double z, double Vh, double Rh, double q);
double PotLogarithmicQ(double R, double z,  double Vh, double Rh, double q);
double ForceRLogarithmicQ(double R, double z, double Vh, double Rh, double q);
double ForceZLogarithmicQ(double R, double z, double Vh, double Rh, double q);


double MrAM1986(double r, double Mh, double Rh);
double RhoAM1986(double r, double Mh, double Rh);
double PotAM1986(double r, double Mh, double Rh);
double ForceAM1986(double r, double Mh, double Rh);
double ForceRAM1986(double R, double z, double Mh, double Rh);
double ForceZAM1986(double R, double z, double Mh, double Rh);

double MrAS1991(double r, double Mh, double Rh);
double RhoAS1991(double r, double Mh, double Rh);
double PotAS1991(double r, double Mh, double Rh);
double ForceAS1991(double r, double Mh, double Rh);
double ForceRAS1991(double R, double z, double Mh, double Rh);
double ForceZAS1991(double R, double z, double Mh, double Rh);

double RhoWE1999(double r, double Mh, double Rh);
double PotWE1999(double r, double Mh, double Rh);
double ForceWE1999(double r, double Mh, double Rh);
double ForceRWE1999(double R, double z, double Mh, double Rh);
double ForceZWE1999(double R, double z, double Mh, double Rh);
