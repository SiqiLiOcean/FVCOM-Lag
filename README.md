# FVCOM-Lag

**FVCOM-Lag** (executable `fvcom_lag`) is a standalone Fortran 2003 offline 3-D Lagrangian particle tracking model for unstructured-grid, terrain-following sigma-coordinate hydrodynamic outputs produced by the [Finite-Volume Community Ocean Model (FVCOM)](http://fvcom.smast.umassd.edu/).

## Key Capabilities

- **Direct FVCOM NetCDF Support** — Reads standard FVCOM NetCDF outputs directly with no preprocessing or external interpolation parameter files. Unstructured mesh neighbor topology and FVCOM `shape_coef_gcn` interpolation weights are computed directly in double precision in $O(N)$ time from the mesh geometry.
- **Cartesian & Spherical Coordinates** — Runtime switch (`coord_system = 'cartesian' | 'spherical'`) that automatically outputs matching horizontal coordinate variables (`x, y` in meters or `lon, lat` in degrees).
- **Along-Track Temperature & Salinity** — Optionally interpolates and outputs ambient water temperature (`temp`, °C) and salinity (`salinity`, PSU) along every particle trajectory (`out_temp`, `out_salinity`), alongside instantaneous velocities (`u, v, w` in m/s), free-surface elevation (`elev`), and bathymetry (`depth`).
- **Time-Driven Multi-File Forcing** — Lists one or more FVCOM NetCDF files directly inside `&lag_io` (`forcing_files`), indexing FVCOM `Itime`/`Itime2`, sorting chronologically, deduplicating overlapping timestamps, validating temporal gaps, and supporting both realistic Modified Julian Day (MJD) dates and idealized runs starting at $t = 0$.
- **Forward & Backward Tracking** — Runtime direction switch (`tracking_dir = 'forward' | 'backward'`).
- **Flexible Particle Release** — Backward-compatible 4-column (`id x y z`) and 5-column (`id x y z release_mjd`) staggered releases, plus periodic batch releases (`release_interval_hours`).
- **Open vs. Solid Boundary Distinction & Random Walk** — Optional FVCOM `*_obc.dat` separates permanent open-boundary exits (`status = 3`) from coastline holds (`status = 2`), plus optional horizontal/vertical turbulent random walk (`rw_mode = 1–3`, Visser / Ross & Sharples cubic-spline vertical diffusion) and CF-1.8 / FVCOM-compliant NetCDF output.

## Quick Start

### 1. Build

Requires a Fortran 2003 compiler (`ifort`, `ifx`, or `gfortran`) and NetCDF-Fortran (`nf-config` on `PATH` or `NETCDF_ROOT` set).

```bash
# Default optimized release build (ifort)
make

# Or build with GNU Fortran / Intel ifx
make COMPILER=gfortran
make COMPILER=ifx

# Debug build (bounds checks, FPE trapping, traceback)
make clean && make debug

# Run all 7 unit tests
make test
```

### 2. Run the Included River-Plume Example

```bash
./fvcom_lag examples/river_plume/river_plume.nml
```

To visualize the output in MATLAB:

```bash
matlab -batch "run('tests/plot_river_plume.m')"
# Saves build/river_plume_overview.png
```

![FVCOM-Lag River-Plume Benchmark](docs/river_plume_example.png)

### 3. Run End-to-End Verification Suite

```bash
make build/verify_e2e
./tests/run_e2e_verification.sh
```

## Repository Structure

```text
FVCOM-Lag/
├── Makefile                          # Release/debug build & unit test targets
├── src/                              # Core Fortran 2003 modules
│   ├── mod_prec.f90                  # Precision kinds, constants, status codes
│   ├── mod_time.f90                  # MJD <-> (Itime, Itime2) & timestamp formatting
│   ├── mod_config.f90                # Namelist parser & strict validator
│   ├── mod_mesh.f90                  # Mesh reader, O(N) topology, OBC, shape_coef_gcn
│   ├── mod_forcing.f90               # Multi-file forcing indexer, dedup & 2-frame cache
│   ├── mod_particles.f90             # Particle I/O, staggered/periodic release, host search
│   ├── mod_tracking.f90              # 4th-order RK4 advection, T/S interp, random walk
│   ├── mod_output.f90                # CF-1.8 / FVCOM NetCDF trajectory writer
│   └── main.f90                      # Event-driven main driver
├── examples/river_plume/             # Self-contained 15-day FVCOM river-plume benchmark
│   ├── river_plume.nml
│   ├── river_plume_forcing.nc        # 15-day compressed FVCOM NetCDF (~14 MB)
│   ├── river_plume_obc.dat
│   └── particles.dat                 # 20 surface particles released northward from river mouth
├── tests/                            # 7 unit tests, E2E verification suite & MATLAB plotter
└── docs/
    ├── FVCOM_Lag_User_Manual.docx    # Full User Manual & Technical Reference
    └── river_plume_example.png
```

## Documentation

See the full User Manual and Technical Reference in [`docs/FVCOM_Lag_User_Manual.docx`](docs/FVCOM_Lag_User_Manual.docx) for complete mathematical formulation (based on Chapter 13 of the FVCOM User Manual, SMAST/UMASSD-13-0701), namelist reference, input file formats, and NetCDF output specification.
