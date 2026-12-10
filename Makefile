#==============================================================================
# FVCOM-Lag — Offline 3-D Lagrangian Particle Tracking Model Makefile
#==============================================================================
# Usage:
#   make                   # Optimized release build (default: COMPILER=ifort)
#   make debug             # Full bounds/interface/traceback debug build
#   make test              # Build and run all unit tests
#   make COMPILER=gfortran # Build with GNU Fortran
#   make clean             # Remove build artifacts
#==============================================================================

SHELL     := /bin/bash
COMPILER  ?= ifort
BUILD_DIR := build
SRC_DIR   := src
TEST_DIR  := tests
EXEC      := fvcom_lag

# NetCDF flags: prefer nf-config, fall back to NETCDF_ROOT / NETCDF_INC / NETCDF_LIB
NC_FFLAGS := $(shell nf-config --fflags 2>/dev/null)
NC_FLIBS  := $(shell nf-config --flibs 2>/dev/null)

ifeq ($(strip $(NC_FFLAGS)),)
  ifdef NETCDF_INC
    NC_FFLAGS := -I$(NETCDF_INC)
  else ifdef NETCDF_ROOT
    NC_FFLAGS := -I$(NETCDF_ROOT)/include
  endif
endif

ifeq ($(strip $(NC_FLIBS)),)
  ifdef NETCDF_ROOT
    NC_FLIBS := -L$(NETCDF_ROOT)/lib64 -L$(NETCDF_ROOT)/lib -Wl,-rpath,$(NETCDF_ROOT)/lib64 -lnetcdff -lnetcdf
  else ifdef NETCDF_LIB
    NC_FLIBS := -L$(NETCDF_LIB) -lnetcdff -lnetcdf
  else
    NC_FLIBS := -lnetcdff -lnetcdf
  endif
endif

# Compiler-specific flags (Fortran 2003 standard)
ifeq ($(COMPILER),ifort)
  FC        := ifort
  MOD_FLAG  := -module $(BUILD_DIR)
  OPT_FLAGS := -O3 -heap-arrays
  DBG_FLAGS := -g -O0 -heap-arrays -check all,noarg_temp_created -traceback -warn all -fpe0
else ifeq ($(COMPILER),ifx)
  FC        := ifx
  MOD_FLAG  := -module $(BUILD_DIR)
  OPT_FLAGS := -O3 -heap-arrays
  DBG_FLAGS := -g -O0 -heap-arrays -check all,noarg_temp_created -traceback -warn all -fpe0
else ifeq ($(COMPILER),gfortran)
  FC        := gfortran
  MOD_FLAG  := -J$(BUILD_DIR) -I$(BUILD_DIR)
  OPT_FLAGS := -O3 -std=f2008
  DBG_FLAGS := -g -O0 -fcheck=all -Wall -Wextra -fbacktrace -ffpe-trap=invalid,zero,overflow
else
  $(error Unsupported COMPILER '$(COMPILER)'. Use ifort, ifx, or gfortran)
endif

MODE ?= release
ifeq ($(MODE),debug)
  FFLAGS := $(DBG_FLAGS) $(MOD_FLAG) $(NC_FFLAGS)
else
  FFLAGS := $(OPT_FLAGS) $(MOD_FLAG) $(NC_FFLAGS)
endif

LDFLAGS := $(NC_FLIBS)

# Core object list (dependency order)
CORE_OBJS := \
	$(BUILD_DIR)/mod_prec.o \
	$(BUILD_DIR)/mod_time.o \
	$(BUILD_DIR)/mod_config.o \
	$(BUILD_DIR)/mod_mesh.o \
	$(BUILD_DIR)/mod_forcing.o \
	$(BUILD_DIR)/mod_particles.o \
	$(BUILD_DIR)/mod_tracking.o \
	$(BUILD_DIR)/mod_output.o

MAIN_OBJ := $(BUILD_DIR)/main.o

.PHONY: all release debug clean test \
        test_time test_config test_mesh test_forcing test_particles test_tracking test_output

all: release

release:
	$(MAKE) MODE=release $(EXEC)

debug:
	$(MAKE) MODE=debug $(EXEC)

$(BUILD_DIR):
	@mkdir -p $(BUILD_DIR)

$(EXEC): $(BUILD_DIR) $(CORE_OBJS) $(MAIN_OBJ)
	$(FC) $(FFLAGS) -o $@ $(CORE_OBJS) $(MAIN_OBJ) $(LDFLAGS)

# Explicit module build rules (order-safe, zero makedepf90 dependency)
$(BUILD_DIR)/mod_prec.o: $(SRC_DIR)/mod_prec.f90 | $(BUILD_DIR)
	$(FC) $(FFLAGS) -c $< -o $@

$(BUILD_DIR)/mod_time.o: $(SRC_DIR)/mod_time.f90 $(BUILD_DIR)/mod_prec.o | $(BUILD_DIR)
	$(FC) $(FFLAGS) -c $< -o $@

$(BUILD_DIR)/mod_config.o: $(SRC_DIR)/mod_config.f90 $(BUILD_DIR)/mod_prec.o | $(BUILD_DIR)
	$(FC) $(FFLAGS) -c $< -o $@

$(BUILD_DIR)/mod_mesh.o: $(SRC_DIR)/mod_mesh.f90 $(BUILD_DIR)/mod_prec.o | $(BUILD_DIR)
	$(FC) $(FFLAGS) -c $< -o $@

$(BUILD_DIR)/mod_forcing.o: $(SRC_DIR)/mod_forcing.f90 $(BUILD_DIR)/mod_prec.o $(BUILD_DIR)/mod_time.o $(BUILD_DIR)/mod_config.o $(BUILD_DIR)/mod_mesh.o | $(BUILD_DIR)
	$(FC) $(FFLAGS) -c $< -o $@

$(BUILD_DIR)/mod_particles.o: $(SRC_DIR)/mod_particles.f90 $(BUILD_DIR)/mod_prec.o $(BUILD_DIR)/mod_config.o $(BUILD_DIR)/mod_mesh.o $(BUILD_DIR)/mod_forcing.o | $(BUILD_DIR)
	$(FC) $(FFLAGS) -c $< -o $@

$(BUILD_DIR)/mod_tracking.o: $(SRC_DIR)/mod_tracking.f90 $(BUILD_DIR)/mod_prec.o $(BUILD_DIR)/mod_config.o $(BUILD_DIR)/mod_mesh.o $(BUILD_DIR)/mod_forcing.o $(BUILD_DIR)/mod_particles.o | $(BUILD_DIR)
	$(FC) $(FFLAGS) -c $< -o $@

$(BUILD_DIR)/mod_output.o: $(SRC_DIR)/mod_output.f90 $(BUILD_DIR)/mod_prec.o $(BUILD_DIR)/mod_time.o $(BUILD_DIR)/mod_config.o $(BUILD_DIR)/mod_mesh.o $(BUILD_DIR)/mod_particles.o | $(BUILD_DIR)
	$(FC) $(FFLAGS) -c $< -o $@

$(BUILD_DIR)/main.o: $(SRC_DIR)/main.f90 $(CORE_OBJS) | $(BUILD_DIR)
	$(FC) $(FFLAGS) -c $< -o $@

# Unit test targets
$(BUILD_DIR)/test_time: $(TEST_DIR)/test_time.f90 $(BUILD_DIR)/mod_prec.o $(BUILD_DIR)/mod_time.o | $(BUILD_DIR)
	$(FC) $(FFLAGS) $< $(BUILD_DIR)/mod_prec.o $(BUILD_DIR)/mod_time.o -o $@

test_time: $(BUILD_DIR)/test_time
	./$(BUILD_DIR)/test_time

$(BUILD_DIR)/test_config: $(TEST_DIR)/test_config.f90 $(BUILD_DIR)/mod_prec.o $(BUILD_DIR)/mod_config.o | $(BUILD_DIR)
	$(FC) $(FFLAGS) $< $(BUILD_DIR)/mod_prec.o $(BUILD_DIR)/mod_config.o -o $@

test_config: $(BUILD_DIR)/test_config
	./$(BUILD_DIR)/test_config

$(BUILD_DIR)/test_mesh: $(TEST_DIR)/test_mesh.f90 $(BUILD_DIR)/mod_prec.o $(BUILD_DIR)/mod_mesh.o | $(BUILD_DIR)
	$(FC) $(FFLAGS) $< $(BUILD_DIR)/mod_prec.o $(BUILD_DIR)/mod_mesh.o -o $@ $(LDFLAGS)

test_mesh: $(BUILD_DIR)/test_mesh
	./$(BUILD_DIR)/test_mesh

$(BUILD_DIR)/test_forcing: $(TEST_DIR)/test_forcing.f90 $(BUILD_DIR)/mod_prec.o $(BUILD_DIR)/mod_time.o $(BUILD_DIR)/mod_config.o $(BUILD_DIR)/mod_mesh.o $(BUILD_DIR)/mod_forcing.o | $(BUILD_DIR)
	$(FC) $(FFLAGS) $< $(BUILD_DIR)/mod_prec.o $(BUILD_DIR)/mod_time.o $(BUILD_DIR)/mod_config.o $(BUILD_DIR)/mod_mesh.o $(BUILD_DIR)/mod_forcing.o -o $@ $(LDFLAGS)

test_forcing: $(BUILD_DIR)/test_forcing
	./$(BUILD_DIR)/test_forcing

$(BUILD_DIR)/test_particles: $(TEST_DIR)/test_particles.f90 $(BUILD_DIR)/mod_prec.o $(BUILD_DIR)/mod_time.o $(BUILD_DIR)/mod_config.o $(BUILD_DIR)/mod_mesh.o $(BUILD_DIR)/mod_forcing.o $(BUILD_DIR)/mod_particles.o | $(BUILD_DIR)
	$(FC) $(FFLAGS) $< $(BUILD_DIR)/mod_prec.o $(BUILD_DIR)/mod_time.o $(BUILD_DIR)/mod_config.o $(BUILD_DIR)/mod_mesh.o $(BUILD_DIR)/mod_forcing.o $(BUILD_DIR)/mod_particles.o -o $@ $(LDFLAGS)

test_particles: $(BUILD_DIR)/test_particles
	./$(BUILD_DIR)/test_particles

$(BUILD_DIR)/test_tracking: $(TEST_DIR)/test_tracking.f90 $(BUILD_DIR)/mod_prec.o $(BUILD_DIR)/mod_time.o $(BUILD_DIR)/mod_config.o $(BUILD_DIR)/mod_mesh.o $(BUILD_DIR)/mod_forcing.o $(BUILD_DIR)/mod_particles.o $(BUILD_DIR)/mod_tracking.o | $(BUILD_DIR)
	$(FC) $(FFLAGS) $< $(BUILD_DIR)/mod_prec.o $(BUILD_DIR)/mod_time.o $(BUILD_DIR)/mod_config.o $(BUILD_DIR)/mod_mesh.o $(BUILD_DIR)/mod_forcing.o $(BUILD_DIR)/mod_particles.o $(BUILD_DIR)/mod_tracking.o -o $@ $(LDFLAGS)

test_tracking: $(BUILD_DIR)/test_tracking
	./$(BUILD_DIR)/test_tracking

$(BUILD_DIR)/test_output: $(TEST_DIR)/test_output.f90 $(BUILD_DIR)/mod_prec.o $(BUILD_DIR)/mod_time.o $(BUILD_DIR)/mod_config.o $(BUILD_DIR)/mod_mesh.o $(BUILD_DIR)/mod_forcing.o $(BUILD_DIR)/mod_particles.o $(BUILD_DIR)/mod_output.o | $(BUILD_DIR)
	$(FC) $(FFLAGS) $< $(BUILD_DIR)/mod_prec.o $(BUILD_DIR)/mod_time.o $(BUILD_DIR)/mod_config.o $(BUILD_DIR)/mod_mesh.o $(BUILD_DIR)/mod_forcing.o $(BUILD_DIR)/mod_particles.o $(BUILD_DIR)/mod_output.o -o $@ $(LDFLAGS)

test_output: $(BUILD_DIR)/test_output
	./$(BUILD_DIR)/test_output

$(BUILD_DIR)/verify_e2e: $(TEST_DIR)/verify_e2e.f90 $(BUILD_DIR)/mod_prec.o | $(BUILD_DIR)
	$(FC) $(FFLAGS) $< $(BUILD_DIR)/mod_prec.o -o $@ $(LDFLAGS)

test: test_time test_config test_mesh test_forcing test_particles test_tracking test_output

clean:
	rm -rf $(BUILD_DIR) $(EXEC)
