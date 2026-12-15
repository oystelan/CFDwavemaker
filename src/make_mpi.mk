# MPI build (NO OpenMP -- it's either/or: mixing MPI ranks with OpenMP threads
# in the library is asking for trouble).  Distributes the lsGridSpline
# second-order kinematics computation across MPI ranks (each rank computes a
# block, then MPI_Allgatherv).  The host CFD owns MPI_Init/Finalize; this
# library only uses the existing context.  OMPI_SKIP_MPICXX avoids a link
# dependency on OpenMPI's deprecated C++ bindings (-lmpi_cxx).
#
# SWD is included (like the default build): each MPI rank is a separate
# process with its own swd reader object, so the swd+lsgrid path (wavetype
# 34) fills its column block per rank and assembles with MPI_Allgatherv.
BUILD_DIR += ../builds/linux64/
SWD_INCL = ../swd/inc
VERSION := $(strip $(shell cat VERSION))
CC      := mpicxx
CCFLAGS := -O2 -fPIC -pthread -std=c++11 -DMPI_enable=1 -DOMPI_SKIP_MPICXX -DSWD_enable=1 -I$(SWD_INCL) -DCFDWM_VERSION=\"v$(VERSION)\"
LDFLAGS := -L./ -L../swd/lib
LIBS += -lm -lgfortran

# netCDF reader for the [current data] section (NorKyst800 files). Default
# on; needs libnetcdf (hint: nc-config --cflags --libs). With
# NETCDF_enable=0 the section is still parsed but refused at initialization.
# Every MPI rank reads the (small) file itself; no communication is involved.
# Clients linking the STATIC library must add -lnetcdf themselves.
NETCDF_enable ?= 1
ifeq ($(NETCDF_enable),1)
CCFLAGS += -DNETCDF_enable=1
LIBS += -lnetcdf
endif

TARGETS:= CFDwavemaker
TARGETS_SHARED_MPI:= $(addsuffix _v$(VERSION)_mpi.so, $(TARGETS))
TARGETS_STATIC_MPI:= $(addsuffix _v$(VERSION)_mpi.a, $(TARGETS))

# Object files carry a .mpi.o suffix so they never collide with the OpenMP
# build's plain .o files in the same directory. Before this, a
# `make -f make_mpi.mk` after `make -f make_openmp.mk` found the OpenMP
# objects up to date and silently packed them (compiled WITHOUT
# MPI_enable) into the "mpi" library: every rank then behaved as rank 0 of
# 1, parsed the whole [seabed] mesh itself and printed the full log.
SRC    := Stokes5 FentonStream Irregular Utils Wavemaker SpectralWaveData input_reader lsgrid_spline sigma_fft fftw_stubs seabed current probes $(TARGETS)
OBJ    := $(addsuffix .mpi.o, $(SRC))

.PHONY: clean mpi

all: $(TARGETS_SHARED_MPI) $(TARGETS_STATIC_MPI)

clean:
	rm -f $(OBJ) *f90.o *F90.o

mpi: $(TARGETS_SHARED_MPI) $(TARGETS_STATIC_MPI)

$(OBJ):: %.mpi.o : %.cpp
	@mkdir -p $(BUILD_DIR)
	$(CC) -c -o $@ $< $(CCFLAGS) $(EXTRA_FLAGS)

$(TARGETS_SHARED_MPI): $(OBJ)
	cp ../swd/cpp/SpectralWaveData.cpp .
	cp ../swd/inc/SpectralWaveData.h .
	cp ../swd/inc/spectral_wave_data.h .
	cp ../swd/lib/libSpectralWaveData.a .
	ar x libSpectralWaveData.a
	$(CC) $(CCFLAGS) -shared -fPIC -o $(BUILD_DIR)lib$@ $^ *f90.o *F90.o $(LIBS) $(LDFLAGS)
	chmod 775 $(BUILD_DIR)lib$@
	ln -sf lib$@ $(BUILD_DIR)libCFDwavemaker_mpi.so

$(TARGETS_STATIC_MPI): $(OBJ)
	rm -f $(BUILD_DIR)lib$@
	ar rvs -o $(BUILD_DIR)lib$@ $^ *f90.o *F90.o
	chmod 775 $(BUILD_DIR)lib$@
	ln -sf lib$@ $(BUILD_DIR)libCFDwavemaker_mpi.a
