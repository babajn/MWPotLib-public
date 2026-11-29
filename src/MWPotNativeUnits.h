// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef MWPOT_NATIVE_UNITS_H_INCLUDED
#define MWPOT_NATIVE_UNITS_H_INCLUDED

#include "Constants.h"

/* Coherent Galactic units: kpc, km/s, solar mass, and kpc/(km/s). */
#define MWPOT_KPC 1.0
#define MWPOT_KMS 1.0
#define MWPOT_MSUN 1.0
#define MWPOT_PC 1.e-3

#define MWPOT_TIME_UNIT_MYR 977.813951206781
#define MWPOT_MYR (1.0/MWPOT_TIME_UNIT_MYR)
#define MWPOT_GYR (1.e3*MWPOT_MYR)
#define MWPOT_YEAR (1.e-6*MWPOT_MYR)

/* Gravitational constant in kpc (km/s)^2 per solar mass. */
#define MWPOT_G 4.300920229378918e-6

#endif
