// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

typedef struct StructDiskDistributionFunctionShu1969_tag{
    int ModelID;    // MW Model ID
    double R0;      // solar position, ~8.3 kpc

    double n0;      // density at sun
    double sigmaR0; // radial vel. disp. at sun, 27 (thin), 48 (thick) km/s (BM11, Table 1)
    double sigmaZ0; // vertical vel. disp. at sun, 20 (thin), 44 (thick) km/s (BM11, Table 1)
    double Rd;      // scale radius for density, 2.4 (thin), 2.5 (thick) kpc (BM11, Table 1)
    double RsigR;   // scale radius for sigmaR, 8 kpc (Trick+2016, Table 2)
    double RsigZ;   // scale radius for sigmaZ, 7 kpc (Trick+2016, Table 2) 
} StructDFShu1969;

typedef struct StructDiskDistributionFunctionBinney2010_tag{
    int ModelID;    // MW Model ID
    double R0;      // solar position, ~8.3 kpc
    double L0;      // cut-off Lz to supress counter-rot, ~10 kpc*km/s (BM11, Table 1)

    /// pDF: 5 (6)  free parameters for qDF (Trick+2016)
    double n0;      // density at sun
    double sigmaR0; // radial vel. disp. at sun, 27 (thin), 48 (thick) km/s (BM11, Table 1)
    double sigmaZ0; // vertical vel. disp. at sun, 20 (thin), 44 (thick) km/s (BM11, Table 1)
    double Rd;      // scale radius for density, 2.4 (thin), 2.5 (thick) kpc (BM11, Table 1)
    double RsigR;   // scale radius for sigmaR, 8 kpc (Trick+2016, Table 2)
    double RsigZ;   // scale radius for sigmaZ, 7 kpc (Trick+2016, Table 2) 
} StructqDFBinney2010;

typedef struct StructDiskDistributionFunctionBinney2014_tag{
    int ModelID;    // MW Model ID
    double R0;      // solar position, ~8.3 kpc

    double Mb;
    double Rb;

    // parameters for DF
    double a_phi0;
    double a_theta0;
    //double a_r;
    //double a_phi;
    //double a_theta;
} StructDFBinney2014;

typedef struct StructDiskDistributionFunctionSandersBinney2015_tag{
    int ModelID;    // MW Model ID
    double R0;      // solar position, ~8.3 kpc

    // parameters for DF
    double p;
    double J0;
    double a_phi;
    double a_theta;
} StructDFSandersBinney2015;

typedef struct StructDiskDistributionFunctionWilliamsEvans2015_tag{
    int ModelID;    // MW Model ID
    double R0;      // solar position, ~8.3 kpc

    // parameters for DF
    double a;
    double b;
    double r0;
    double qz;  // flattened in the z-direction (Sanders & Evans 2015, eq.16)
    double J0;  // scale action, = (G*M*r0)^0.5 
    double JT;  // evolution scale from T0 to T1;
    double T0;
    double T1;
}StructDFWilliamsEvans2015;

typedef struct StructSpheticalDistributionFunction_tag{
    //int ModelID;    // MW Model ID
    //double R0;      // solar position, ~8.3 kpc

    // parameters for DF
    double Mb;
    double a;
    double sig2;    // = kB*T/m (velocity dispersion); King model
}StructDFSpherical;


double DF_Shu1969(double E, double Lz, StructDFShu1969 Param);
double DF_BienaymeSechaud1997(double ER, double Lz, double Ez, StructDFShu1969 Param);
double DF_Bienayme1999(double E, double Lz, double I3, StructDFShu1969 Param);
double DF_Dehnen1999(double E, double L, StructDFShu1969 Param);
double DF_BinneyMcMillan2011(double Jr, double Jz, double Lz, StructqDFBinney2010 Param);
double DF_Henon1960(double Jr, double Jphi, double Jtheta, StructDFBinney2014 Param);
double DF_Binney2014(double Jr, double Jphi, double Jtheta, StructDFBinney2014 Param);
double DF_SandersBinney2015(double Jr, double Jphi, double Jtheta, StructDFSandersBinney2015 Param);
double DF_WilliamnsEvans2015(double Jr, double Jphi, double Jtheta, StructDFWilliamsEvans2015 Param);

double DF_Hernquist(double E, StructDFSpherical Param);
