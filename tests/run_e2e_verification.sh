#!/usr/bin/env bash
set -euo pipefail

# End-to-end verification suite for FVCOM-Lag using the self-contained river_plume example
FORCING_NC="examples/river_plume/river_plume_forcing.nc"
PARTICLE_DAT="examples/river_plume/particles.dat"
OBC_DAT="examples/river_plume/river_plume_obc.dat"
NCKS="${NCKS:-$(command -v ncks || echo /usr/local/share/x86_64/nco/5.1.7/intel/2023.2.0/bin/ncks)}"

TMPDIR="build/e2e"
mkdir -p "$TMPDIR"

echo "=== [E2E 1] River-Plume 15-Day Forward Example (T/S + OBC) ==="
./fvcom_lag examples/river_plume/river_plume.nml
ncdump -h build/river_plume_lag.nc | grep -q 'time:units = "days"' && echo "  Idealized time units='days' OK"
ncdump -h build/river_plume_lag.nc | grep -q 'salinity(' && echo "  Salinity output variable OK"

echo "=== [E2E 2] Multi-File Overlap Deduplication (inline forcing_files in .nml) ==="
"$NCKS" -O -d time,0,35 "$FORCING_NC" "${TMPDIR}/chunk1.nc"
"$NCKS" -O -d time,30,60 "$FORCING_NC" "${TMPDIR}/chunk2.nc"

cat > "${TMPDIR}/overlap15d.nml" <<EOF
&lag_time
  start_mjd = 5.0d0, duration_hours = 360.0d0, tracking_dir = 'forward',
  dt_sec = 300.0d0, output_interval_hours = 6.0d0 /
&lag_io
  forcing_files =
    '${TMPDIR}/chunk1.nc',
    '${TMPDIR}/chunk2.nc',
  particle_file = '${PARTICLE_DAT}',
  output_file = '${TMPDIR}/overlap15d.nc',
  obc_file = '${OBC_DAT}' /
&lag_physics
  coord_system = 'cartesian', fixed_depth = .true., rw_mode = 0 /
&lag_output
  out_temp = .true., out_salinity = .true. /
EOF
./fvcom_lag "${TMPDIR}/overlap15d.nml"
echo "  Compare multi-file overlap run vs single-file example run (must be 0.0000 m):"
./build/verify_e2e compare build/river_plume_lag.nc "${TMPDIR}/overlap15d.nc"

echo "=== [E2E 3] 48h Forward -> 48h Backward Reversibility ==="
cat > "${TMPDIR}/fwd48.nml" <<EOF
&lag_time
  start_mjd = 5.0d0, duration_hours = 48.0d0, tracking_dir = 'forward',
  dt_sec = 60.0d0, output_interval_hours = 6.0d0 /
&lag_io
  forcing_files = '${FORCING_NC}',
  particle_file = '${PARTICLE_DAT}',
  output_file = '${TMPDIR}/fwd48.nc',
  obc_file = '${OBC_DAT}' /
&lag_physics
  coord_system = 'cartesian', fixed_depth = .true., rw_mode = 0 /
&lag_output /
EOF
./fvcom_lag "${TMPDIR}/fwd48.nml"
./build/verify_e2e extract_end "${TMPDIR}/fwd48.nc" "${TMPDIR}/end48.dat"

cat > "${TMPDIR}/bwd48.nml" <<EOF
&lag_time
  start_mjd = 7.0d0, duration_hours = 48.0d0, tracking_dir = 'backward',
  dt_sec = 60.0d0, output_interval_hours = 6.0d0 /
&lag_io
  forcing_files = '${FORCING_NC}',
  particle_file = '${TMPDIR}/end48.dat',
  output_file = '${TMPDIR}/bwd48.nc',
  obc_file = '${OBC_DAT}' /
&lag_physics
  coord_system = 'cartesian', fixed_depth = .true., rw_mode = 0 /
&lag_output /
EOF
./fvcom_lag "${TMPDIR}/bwd48.nml"
./build/verify_e2e reversibility "$PARTICLE_DAT" "${TMPDIR}/bwd48.nc"

echo "=== [E2E 4] Staggered 5-Col Release + T/S + Realistic MJD Calendar ==="
cat > "${TMPDIR}/staggered.dat" <<EOF
3
1  200000.0   10000.0  0.0  5.000000
2  200000.0   20000.0  0.0  5.125000
3  200000.0   30000.0  0.0  5.750000
EOF
cat > "${TMPDIR}/staggered.nml" <<EOF
&lag_time
  start_mjd = 5.0d0, duration_hours = 48.0d0, tracking_dir = 'forward',
  dt_sec = 60.0d0, output_interval_hours = 6.0d0 /
&lag_io
  forcing_files = '${FORCING_NC}',
  particle_file = '${TMPDIR}/staggered.dat',
  output_file = '${TMPDIR}/staggered.nc',
  obc_file = '${OBC_DAT}' /
&lag_physics
  coord_system = 'cartesian', fixed_depth = .true., rw_mode = 0 /
&lag_output
  out_temp = .true., out_salinity = .true. /
EOF
./fvcom_lag "${TMPDIR}/staggered.nml"
./build/verify_e2e check_staggered "${TMPDIR}/staggered.nc"

# Realistic MJD forcing slice (shift Itime by +57992 -> 2017-09-01 MJD 57997.0)
"$NCKS" -O -d time,0,12 "$FORCING_NC" "${TMPDIR}/mjd_forcing.nc"
./build/verify_e2e shift_itime "${TMPDIR}/mjd_forcing.nc" 57992
cat > "${TMPDIR}/mjd_p.dat" <<EOF
2
1  200000.0  10000.0  0.0  57997.0
2  200000.0  20000.0  0.0  57997.25
EOF
cat > "${TMPDIR}/mjd.nml" <<EOF
&lag_time
  start_mjd = 57997.0d0, duration_hours = 48.0d0, tracking_dir = 'forward',
  dt_sec = 300.0d0, output_interval_hours = 6.0d0 /
&lag_io
  forcing_files = '${TMPDIR}/mjd_forcing.nc',
  particle_file = '${TMPDIR}/mjd_p.dat',
  output_file = '${TMPDIR}/mjd_out.nc',
  obc_file = '${OBC_DAT}' /
&lag_physics
  coord_system = 'cartesian', fixed_depth = .true., rw_mode = 0 /
&lag_output /
EOF
./fvcom_lag "${TMPDIR}/mjd.nml"
ncdump -h "${TMPDIR}/mjd_out.nc" | grep -q 'days since 1858-11-17 00:00:00' && echo "  Realistic MJD calendar OK"

echo "=== [E2E 5] Random Walk (rw_mode = 1, 2, 3) Under Debug Bounds Checks ==="
make clean && make MODE=debug fvcom_lag build/verify_e2e
mkdir -p "$TMPDIR"
for mode in 1 2 3; do
  fdep=".false."
  if [ "$mode" -eq 1 ]; then fdep=".true."; fi
  cat > "${TMPDIR}/rw_${mode}.nml" <<EOF
&lag_time
  start_mjd = 5.0d0, duration_hours = 72.0d0, tracking_dir = 'forward',
  dt_sec = 300.0d0, output_interval_hours = 6.0d0 /
&lag_io
  forcing_files = '${FORCING_NC}',
  particle_file = '${PARTICLE_DAT}',
  output_file = '${TMPDIR}/rw_${mode}.nc',
  obc_file = '${OBC_DAT}' /
&lag_physics
  coord_system = 'cartesian', fixed_depth = ${fdep}, rw_mode = ${mode},
  dhor = 20.0d0, dtrw_sec = 30.0d0, diff_var = 'kh', rw_seed = 42 /
&lag_output /
EOF
  ./fvcom_lag "${TMPDIR}/rw_${mode}.nml"
  ./build/verify_e2e check_rw "${TMPDIR}/rw_${mode}.nc"
done

echo "=== ALL 5 E2E VERIFICATION SUITES PASSED ==="
