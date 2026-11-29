// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef	__SOLARMOTIONPARAMETERS_H_INCLUDED__
#define	__SOLARMOTIONPARAMETERS_H_INCLUDED__

enum {
    SolarMotionDehnenBinney1998,
    SolarMotionSchonrich2009,
    SolarMotionMihalasBinney1981,
    //SolarMotionMcMillan2011,
    //SolarMotionBoby2012,
    NumberOfSolarMotion,
};

void GetSolarMotionModelName(int SolarMotionID, char *fname);
void SetSolarPeculiarMotion(double *U, double *V, double *W, int SolarMotionID);
/* The angular velocity is returned in km/s/kpc in all builds. */
double GetSolarAngularVelocity(void);
double RotaionVelocityLSR(double R0, int SolarMotionID);
void SetSolarMotion(double x[], double v[], double R0, double z0, int SolarMotionID);

#endif
