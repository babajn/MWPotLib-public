// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef __CONFIG_H_INCLUDED__
#define __CONFIG_H_INCLUDED__

#define USE_MPI

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdbool.h>
#include <tgmath.h>
#include <assert.h>

#ifdef USE_MPI
#include <mpi.h>
#endif
#include "MPIParameters.h"

#include "Astro.h"
#include "MWPotNativeUnits.h"
#include "tools.h"

#define TINY    (1.e-30)

//#include <cpgplot.h>
//#include "PGPlotOperations.h"
//#include "palett.h"

//extern double GravConst = 1.e0;

//#include <chealpix.h>
//#include <fitsio.h>

#include <gsl/gsl_poly.h>
#include <gsl/gsl_sf_erf.h>
#include <gsl/gsl_sf_gegenbauer.h>
#include <gsl/gsl_sf_legendre.h>
#include <gsl/gsl_sf_bessel.h>
#include <gsl/gsl_sf_erf.h>
#include <gsl/gsl_sf_gamma.h>
#include <gsl/gsl_sf_ellint.h>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_math.h>
#include <gsl/gsl_roots.h>
//#include <gsl/gsl_rng.h>
//#include <gsl/gsl_randist.h>
//#include "RandomNumberGenerator.h"
//gsl_rng *RandomGenerator;

//#include "AstrometryLibrary.h"

enum {
    MPI_ROOT_RANK,
};

#endif
