// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later


double GoldenSection(double lower, double guess, double upper, double (*func)(double,double,int),
                     double tolerance, double *xmin, double angular_momentum, int model);
