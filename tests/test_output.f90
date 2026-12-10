program test_output
  use mod_prec,      only: sp, dp, stat_not_released, stat_active, stat_out_of_domain
  use mod_config,    only: run_config_t
  use mod_mesh,      only: mesh_t
  use mod_particles, only: particles_t, free_particles
  use mod_output,    only: output_writer_t, open_output, write_output_step, close_output
  use netcdf
  implicit none

  type(run_config_t)    :: cfg
  type(mesh_t)          :: mesh
  type(particles_t)     :: p
  type(output_writer_t) :: writer
  integer :: ierr, ncid, st, vid
  character(len=256) :: errmsg, units_str
  real(dp) :: t_arr(3), x_arr(1, 3)
  real(sp) :: u_arr(1, 3), temp_arr(1, 3)
  integer  :: it_arr(3), it2_arr(3), st_arr(1, 3), ind_arr(1, 3)
  character(len=26) :: times_arr(3)

  ! -------------------------------------------------------------------
  ! Test 1 (Review Focus #5): Single-particle (nlag=1) output across 3 steps
  ! Step 1: NOT_RELEASED -> _FillValue
  ! Step 2: ACTIVE       -> exact physical values
  ! Step 3: OUT_OF_DOMAIN-> _FillValue
  ! -------------------------------------------------------------------
  mesh%is_spherical = .false.
  mesh%vxmin = 1000.0_dp
  mesh%vymin = 2000.0_dp

  cfg = run_config_t()
  cfg%start_mjd = 57997.0_dp
  cfg%duration_hours = 2.0_dp
  cfg%tracking_dir = 'forward'
  cfg%output_file = 'build/tmp_out_1p.nc'
  cfg%out_temp = .true.
  cfg%out_salinity = .true.
  cfg%sync_interval = 1

  p%npts = 1
  allocate(p%label(1), p%release_mjd(1), p%status(1), p%xp(1), p%yp(1), p%zp(1), p%zpt(1))
  allocate(p%hp(1), p%ep(1), p%up(1), p%vp(1), p%wp(1), p%temp(1), p%sal(1))
  p%label(1) = 7
  p%release_mjd(1) = 57997.0_dp + 1.0_dp / 24.0_dp
  p%xp = 50.0_dp; p%yp = 75.0_dp; p%zp = -0.2_dp; p%zpt = -4.0_dp
  p%hp = 20.0_dp; p%ep = 0.5_dp; p%up = 0.42_dp; p%vp = -0.15_dp; p%wp = 0.001_dp
  p%temp = 18.5_dp; p%sal = 32.1_dp

  call open_output(cfg, p, writer, ierr, errmsg)
  if (ierr /= 0) then
    print *, 'open_output err:', trim(errmsg)
    error stop 'FAIL: open_output realistic nlag=1'
  end if

  p%status(1) = stat_not_released
  call write_output_step(cfg, mesh, 57997.0_dp, p, writer, ierr, errmsg)
  if (ierr /= 0) error stop 'FAIL: write step 1'

  p%status(1) = stat_active
  call write_output_step(cfg, mesh, 57997.0_dp + 1.0_dp / 24.0_dp, p, writer, ierr, errmsg)
  if (ierr /= 0) error stop 'FAIL: write step 2'

  p%status(1) = stat_out_of_domain
  call write_output_step(cfg, mesh, 57997.0_dp + 2.0_dp / 24.0_dp, p, writer, ierr, errmsg)
  if (ierr /= 0) error stop 'FAIL: write step 3'

  call close_output(writer)

  ! Reopen and verify values, units, Times, and _FillValue masking
  st = nf90_open('build/tmp_out_1p.nc', nf90_nowrite, ncid)
  if (st /= nf90_noerr) error stop 'FAIL: reopen tmp_out_1p.nc'

  st = nf90_inq_varid(ncid, 'time', vid)
  st = nf90_get_att(ncid, vid, 'units', units_str)
  if (trim(units_str) /= 'days since 1858-11-17 00:00:00') error stop 'FAIL: realistic time units'
  st = nf90_get_var(ncid, vid, t_arr)
  if (abs(t_arr(1) - 57997.0_dp) > 1.0e-10_dp) error stop 'FAIL: time(1)'

  st = nf90_inq_varid(ncid, 'Itime', vid);  st = nf90_get_var(ncid, vid, it_arr)
  st = nf90_inq_varid(ncid, 'Itime2', vid); st = nf90_get_var(ncid, vid, it2_arr)
  st = nf90_inq_varid(ncid, 'Times', vid);  st = nf90_get_var(ncid, vid, times_arr)
  if (it_arr(2) /= 57997 .or. it2_arr(2) /= 3600000) error stop 'FAIL: Itime/Itime2 step 2'
  if (times_arr(1) /= '2017-09-01T00:00:00.000000') error stop 'FAIL: Times(1)'

  st = nf90_inq_varid(ncid, 'status', vid);   st = nf90_get_var(ncid, vid, st_arr)
  st = nf90_inq_varid(ncid, 'indomain', vid); st = nf90_get_var(ncid, vid, ind_arr)
  st = nf90_inq_varid(ncid, 'x', vid);        st = nf90_get_var(ncid, vid, x_arr)
  st = nf90_inq_varid(ncid, 'u', vid);        st = nf90_get_var(ncid, vid, u_arr)
  st = nf90_inq_varid(ncid, 'temp', vid);     st = nf90_get_var(ncid, vid, temp_arr)
  ! Cartesian output must NOT contain lon or lat
  if (nf90_inq_varid(ncid, 'lon', vid) == nf90_noerr .or. &
      nf90_inq_varid(ncid, 'lat', vid) == nf90_noerr) then
    error stop 'FAIL: cartesian output should not contain lon/lat'
  end if
  st = nf90_close(ncid)

  if (st_arr(1,1) /= 0 .or. st_arr(1,2) /= 1 .or. st_arr(1,3) /= 3) error stop 'FAIL: status values'
  if (ind_arr(1,1) /= 0 .or. ind_arr(1,2) /= 1 .or. ind_arr(1,3) /= 0) error stop 'FAIL: indomain values'
  if (abs(x_arr(1,1) - nf90_fill_double) > 1.0e20_dp) error stop 'FAIL: x(1,1) should be _FillValue'
  if (abs(x_arr(1,2) - 1050.0_dp) > 1.0e-8_dp)        error stop 'FAIL: x(1,2) unshifted value wrong'
  if (abs(x_arr(1,3) - nf90_fill_double) > 1.0e20_dp) error stop 'FAIL: x(1,3) should be _FillValue'
  if (abs(u_arr(1,2) - 0.42_sp) > 1.0e-5_sp)          error stop 'FAIL: u(1,2) value wrong'
  if (abs(temp_arr(1,2) - 18.5_sp) > 1.0e-4_sp)       error stop 'FAIL: temp(1,2) value wrong'
  if (abs(temp_arr(1,1) - nf90_fill_float) > 1.0e20_sp) error stop 'FAIL: temp(1,1) should be _FillValue'

  ! -------------------------------------------------------------------
  ! Test 2: Idealized time (start_mjd = 0.0) -> units='days', Times='DAY_00000_...'
  ! -------------------------------------------------------------------
  cfg%start_mjd = 0.0_dp
  cfg%output_file = 'build/tmp_out_ideal.nc'
  cfg%out_temp = .false.; cfg%out_salinity = .false.
  call open_output(cfg, p, writer, ierr, errmsg)
  if (ierr /= 0) error stop 'FAIL: open_output idealized'
  p%status(1) = stat_active
  call write_output_step(cfg, mesh, 0.5_dp, p, writer, ierr, errmsg)
  call close_output(writer)

  st = nf90_open('build/tmp_out_ideal.nc', nf90_nowrite, ncid)
  st = nf90_inq_varid(ncid, 'time', vid)
  st = nf90_get_att(ncid, vid, 'units', units_str)
  if (trim(units_str) /= 'days') error stop 'FAIL: idealized time units /= days'
  st = nf90_inq_varid(ncid, 'Times', vid)
  st = nf90_get_var(ncid, vid, times_arr(1:1))
  st = nf90_close(ncid)
  if (times_arr(1) /= 'DAY_00000_12:00:00.000000') error stop 'FAIL: idealized Times string'

  ! -------------------------------------------------------------------
  ! Test 3: Spherical output writes lon/lat and must NOT contain x/y
  ! -------------------------------------------------------------------
  mesh%is_spherical = .true.
  cfg%is_spherical = .true.
  cfg%coord_system = 'spherical'
  cfg%output_file = 'build/tmp_out_sph.nc'
  call open_output(cfg, p, writer, ierr, errmsg)
  if (ierr /= 0) error stop 'FAIL: open_output spherical'
  call write_output_step(cfg, mesh, 0.5_dp, p, writer, ierr, errmsg)
  call close_output(writer)

  st = nf90_open('build/tmp_out_sph.nc', nf90_nowrite, ncid)
  if (nf90_inq_varid(ncid, 'lon', vid) /= nf90_noerr .or. &
      nf90_inq_varid(ncid, 'lat', vid) /= nf90_noerr) then
    error stop 'FAIL: spherical output missing lon/lat'
  end if
  if (nf90_inq_varid(ncid, 'x', vid) == nf90_noerr .or. &
      nf90_inq_varid(ncid, 'y', vid) == nf90_noerr) then
    error stop 'FAIL: spherical output should not contain x/y'
  end if
  st = nf90_close(ncid)

  call free_particles(p)
  print *, 'PASS: test_output'
end program test_output
