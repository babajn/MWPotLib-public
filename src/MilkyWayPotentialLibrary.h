// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

#include <gsl/gsl_poly.h>
#include <gsl/gsl_sf_erf.h>
#include <gsl/gsl_sf_gegenbauer.h>
#include <gsl/gsl_sf_legendre.h>
#include <gsl/gsl_sf_bessel.h>
#include <gsl/gsl_sf_erf.h>
#include <gsl/gsl_sf_gamma.h>

#include "SolarMotionParameters.h"
#include "MilkyWayPotential.h"
#include "SphericalPotential.h"
#include "DiskPotential.h"
#include "SpiralPotential.h"
#include "BarPotential.h"
#include "DynamicalFriction.h"
#include "Integrators.h"
#include "StackelAxisymmetric.h"
#include "ActionAngleStackelFudge.h"
#include "DistributionFunctions.h"
#include "SpecialFunctions.h"
#include "SCF.h"
#include "MultipoleExpansion.h"
#include "MWPotUnits.h"

