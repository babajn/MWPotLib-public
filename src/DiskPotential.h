// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

double RhoMestelDisk(double R, double z, double Md, double q);
double PotMestelDisk(double R, double z, double Md, double q);

double Rho2DExpDisk(double R, double Md, double Rd);
double PotExpDisk(double R, double Md, double Rd);
double ForceRExpDisk(double R, double Md, double Rd);
double CircularVelocityExpDisk(double R, double Md, double Rd);

double RhoExpDiskThick(double R, double z, double Md, double Rd, double hz);
double PotExpDiskThick(double R, double z, double Md, double Rd, double hz);

double RhoExpDiskSpherical(double r, double Md, double b0, double a0);
double PotExpDiskSpherical(double r, double Md, double b0, double a0);
double ForceRExpDiskSpherical(double R, double z, double Md, double b0, double c0);
double ForceZExpDiskSpherical(double R, double z, double Md, double b0, double c0);

double Rho2DKuzminToomreDisk(double R, double Md, double Rd);
double PotKuzminToomreDisk(double R, double z, double Md, double Rd);
double ForceRKuzminToomreDisk(double R, double z, double Md, double Rd);
double ForceZKuzminToomreDisk(double R, double z, double Md, double Rd);

double Rho2DKuzminToomreDisk3D(double R, double z, double Md, double Rd, double Zd);
void PotAccKuzminToomreDisk3D(double R, double z, double Md, double Rd, double Zd, double *pot, double *a_R, double *a_z);
double PotKuzminToomreDisk3D(double R, double z, double Md, double Rd, double Zd);
double ForceRKuzminToomreDisk3D(double R, double z, double Md, double Rd, double Zd);
double ForceZKuzminToomreDisk3D(double R, double z, double Md, double Rd, double Zd);

double RhoSatohDisk(double R, double z, double Md, double a, double b);
double PotSatohDisk(double R, double z, double Md, double a, double b);
double ForceRSatohDisk(double R, double z, double Md, double a, double b);
double ForceZSatohDisk(double R, double z, double Md, double a, double b);

double RhoBinneyLogarithmicDisk(double R, double z, double V0, double Rc, double q);
double PotBinneyLogarithmicDisk(double R, double z, double V0, double Rc, double q);
double ForceRBinneyLogarithmicDisk(double R, double z, double V0, double Rc, double q);
double ForceZBinneyLogarithmicDisk(double R, double z, double V0, double Rc, double q);

double RhoMiyamotoNagaiDisk(double R, double z, double Md, double a, double b);
double RhoMiyamotoNagai1(double R, double z, double Md, double a, double b);
double RhoMiyamotoNagai2(double R, double z, double Md, double a, double b);
double RhoMiyamotoNagai3(double R, double z, double Md, double a, double b);
double RhoMiyamotoNagaiFlynn1996(double R, double z, double Md[], double a[], double b[]);
double RhoMiyamotoNagaiBarros2016(double R, double z, double Md[], double a[], double b[], int MNid);
double RhoMiyamotoNagaiBaba2018(double R, double z, double Md[], double a[], double b[]);
double PotMiyamotoNagaiDisk(double R, double z, double Md, double a, double b);
double PotMiyamotoNagai1(double R, double z, double Md, double a, double b);
double PotMiyamotoNagai2(double R, double z, double Md, double a, double b);
double PotMiyamotoNagai3(double R, double z, double Md, double a, double b);
double PotMiyamotoNagaiFlynn1996(double R, double z, double Md[], double a[], double b[]);
double PotMiyamotoNagaiBarros2016(double R, double z, double Md[], double a[], double b[], int MNid);
double PotMiyamotoNagaiBaba2018(double R, double z, double Md[], double a[], double b[]);
double ForceRMiyamotoNagaiFlynn1996(double R, double z, double Md[], double a[], double b[]);
double ForceZMiyamotoNagaiFlynn1996(double R, double z, double Md[], double a[], double b[]);
double ForceRMiyamotoNagaiBarros2016(double R, double z, double Md[], double a[], double b[], int MNid);
double ForceZMiyamotoNagaiBarros2016(double R, double z, double Md[], double a[], double b[], int MNid);
double ForceRMiyamotoNagaiBaba2018(double R, double z, double Md[], double a[], double b[]);
double ForceZMiyamotoNagaiBaba2018(double R, double z, double Md[], double a[], double b[]);
double ForceRMiyamotoNagaiDisk(double R, double z, double Md, double a, double b);
double ForceZMiyamotoNagaiDisk(double R, double z, double Md, double a, double b);
double ForceRMiyamotoNagai1(double R, double z, double Md, double a, double b);
double ForceZMiyamotoNagai1(double R, double z, double Md, double a, double b);
double ForceRMiyamotoNagai2(double R, double z, double Md, double a, double b);
double ForceZMiyamotoNagai2(double R, double z, double Md, double a, double b);
double ForceRMiyamotoNagai3(double R, double z, double Md, double a, double b);
double ForceZMiyamotoNagai3(double R, double z, double Md, double a, double b);


