CC = mpicc
CFLAGS ?= -O3
GSL_CONFIG ?= $(HOME)/lib/gsl/bin/gsl-config
GSL_CFLAGS ?= $(shell pkg-config --cflags gsl 2>/dev/null || "$(GSL_CONFIG)" --cflags 2>/dev/null)
GSL_LIBS ?= $(shell pkg-config --libs gsl 2>/dev/null || "$(GSL_CONFIG)" --libs 2>/dev/null || echo "-lgsl -lgslcblas")

SRCDIR = src
MODELS  = Flynn1996 Irrgang2013 Pouliasis2017 Barros2016 Wang2012 Bovy2015 Watkins2018 \
          DierickxLoeb2017 Jilkova2012 Johnston1995 Batsleer1994 Famaey2003 \
          Athanassoula1992 BinneyLogarithmic Baba2018
SOURCES = MilkyWayPotential.c MilkyWayPotentialPlot.c $(MODELS:%=models/%.c) \
          SphericalPotential.c DiskPotential.c \
          SpheroidalPotential.c BarPotential.c SpiralPotential.c \
          SolarMotionParameters.c DynamicalFriction.c DistributionFunctions.c \
          ActionAngleStackelFudge.c StackelAxisymmetric.c Integrators.c SCF.c \
          MultipoleExpansion.c MWPotUnits.c SpecialFunctions.c tools.c MPIParameters.c
OBJECTS = $(addprefix $(SRCDIR)/,$(SOURCES:.c=.o))
LIB     = libMWPot.a

TESTS    = test/regression_test test/regression_perturbations
EXAMPLES = examples/rotation_curve examples/orbit examples/actions examples/bar_spiral_orbit examples/scf \
           examples/benchmark
PROGRAMS = $(TESTS) $(EXAMPLES)

.PHONY: all check examples run-examples benchmark clean tag
all: $(LIB)

$(LIB): $(OBJECTS)
	$(AR) rcs $@ $^

%.o: %.c
	$(CC) -I$(SRCDIR) $(CPPFLAGS) $(GSL_CFLAGS) -std=c99 $(CFLAGS) -MMD -MP -c $< -o $@

# tests and examples: one source file each, linked against the library
$(PROGRAMS): %: %.o $(LIB)
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ $^ $(GSL_LIBS) $(LDLIBS) -lm

check: $(TESTS)
	./test/regression_test
	./test/regression_perturbations

examples: $(EXAMPLES)

# runs every example with its default arguments; the output goes to examples/output/
run-examples: $(EXAMPLES)
	mkdir -p examples/output
	./examples/rotation_curve   > examples/output/rotation_curve.dat
	./examples/orbit            > examples/output/orbit.dat
	./examples/actions          > examples/output/actions.dat
	./examples/bar_spiral_orbit > examples/output/bar_spiral_orbit.dat
	./examples/scf              > examples/output/scf.dat

# takes about 30 s; see examples/benchmark.ipynb
benchmark: examples/benchmark
	mkdir -p examples/output
	./examples/benchmark > examples/output/benchmark.dat

clean:
	$(RM) $(OBJECTS) $(OBJECTS:.o=.d) $(LIB) $(PROGRAMS) $(PROGRAMS:=.o) $(PROGRAMS:=.d)

tag:
	ctags $(SRCDIR)/*.[ch] $(SRCDIR)/models/*.c

-include $(OBJECTS:.o=.d) $(PROGRAMS:=.d)
