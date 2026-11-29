// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

#include "config.h"
#include "tools.h"
#include <float.h>
#include <gsl/gsl_min.h>

typedef struct {
    double (*function)(double, double, int);
    double angular_momentum;
    int model;
} MinimizationParameters;

static double EvaluateObjective(double radius, void *context){
    const MinimizationParameters *parameters = context;
    double value = parameters->function(radius,parameters->angular_momentum,parameters->model);
    // The effective potential can be singular at the inner endpoint.
    return isfinite(value) ? value : DBL_MAX;
}

double GoldenSection(double lower, double guess, double upper, double (*func)(double,double,int),
                     double tolerance, double *xmin, double angular_momentum, int model){
    if(!xmin)
        return NAN;
    *xmin = NAN;
    double width = upper-lower;
    if(!func || !isfinite(width) || width<0. || !isfinite(tolerance) || tolerance<=0.)
        return NAN;

    MinimizationParameters parameters = {func,angular_momentum,model};
    gsl_function objective = {EvaluateObjective,&parameters};
    double f_lower = EvaluateObjective(lower,&parameters);
    double f_upper = EvaluateObjective(upper,&parameters);
    double boundary = f_lower<=f_upper ? lower : upper;
    double f_boundary = fmin(f_lower,f_upper);
    if(!(lower<guess && guess<upper))
        guess = lower+0.5*width;
    double f_guess = EvaluateObjective(guess,&parameters);

    // GSL needs a point whose value is strictly below both endpoint values.
    for(int step=0; step<64 && f_guess>=f_boundary; step++){
        double next = guess+0.5*(boundary-guess);
        if(next==guess || next==boundary)
            break;
        guess = next;
        f_guess = EvaluateObjective(guess,&parameters);
    }
    if(f_guess>=f_boundary){
        if(f_boundary==DBL_MAX)
            return NAN;
        *xmin = boundary;
        return f_boundary;
    }

    *xmin = guess;
    gsl_min_fminimizer *solver = gsl_min_fminimizer_alloc(gsl_min_fminimizer_brent);
    if(!solver)
        return f_guess;

    const double abs_tolerance = tolerance*width;
    // Brent's minimum step scales with the square root of machine epsilon.
    const double rel_tolerance = fmax(tolerance,4.*sqrt(DBL_EPSILON));
    if(gsl_min_fminimizer_set_with_values(solver,&objective,guess,f_guess,
                                         lower,f_lower,upper,f_upper)==GSL_SUCCESS){
        for(int step=0; step<100; step++){
            double a = gsl_min_fminimizer_x_lower(solver);
            double b = gsl_min_fminimizer_x_upper(solver);
            if(gsl_min_test_interval(a,b,abs_tolerance,rel_tolerance)!=GSL_CONTINUE ||
               gsl_min_fminimizer_iterate(solver)!=GSL_SUCCESS)
                break;
        }
        *xmin = gsl_min_fminimizer_x_minimum(solver);
        f_guess = gsl_min_fminimizer_f_minimum(solver);
    }
    gsl_min_fminimizer_free(solver);
    return f_guess;
}
