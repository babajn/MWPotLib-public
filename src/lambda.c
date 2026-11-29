// (c) Naoki Nakatsuno, 2019
#include <float.h>

static double lamb_Ferrers(double x, double y, double z, double ab, double bb, double cb){
    // The lower limit is zero inside and on the surface, up to roundoff in m².
    double m2 = SQ(x/ab)+SQ(y/bb)+SQ(z/cb);
    if(m2<=1.+4.*DBL_EPSILON)
        return 0.e0;

    // Outside, solve lambda^3 + B*lambda^2 + C*lambda + D = 0.
    // The coefficients depend only on the position and semiaxes.
    double a2 = SQ(ab), b2 = SQ(bb), c2 = SQ(cb);
    double x2 = SQ(x), y2 = SQ(y), z2 = SQ(z);
    double B = a2 + b2 + c2 - x2 - y2 - z2;
    double C = SQ(ab*bb) + SQ(bb*cb) + SQ(cb*ab)
               - x2*(b2+c2) - y2*(c2+a2) - z2*(a2+b2);
    double D = SQ(ab*bb*cb) - SQ(x*bb*cb) - SQ(y*ab*cb) - SQ(z*ab*bb);

    // Start beyond the larger stationary point and keep the original Newton tolerance.
    double discriminant = sqrt(SQ(B)-3.*C);
    double seed = (-B+discriminant)/3. + discriminant/3.;
    double lamb_o = seed+seed;
    double lamb_n = lamb_o-seed;
    int counter = 0;
    while(fabs((lamb_n-lamb_o)/lamb_o)>1.e-7){
        lamb_o = lamb_n;
        double value = CUBE(lamb_o) + B*SQ(lamb_o) + C*lamb_o + D;
        double derivative = 3.*SQ(lamb_o) + 2.*B*lamb_o + C;
        lamb_n = -value/derivative + lamb_o;
        counter++;
    }
    if(lamb_n<0.){
        fprintf(stderr,"# counter = %d (x,y,z) = (%e,%e,%e) lamb = %e\n",
                counter,x/MWPOT_KPC,y/MWPOT_KPC,z/MWPOT_KPC,lamb_n/SQ(MWPOT_KPC));
        exit(1);
    }
    return lamb_n;
}
