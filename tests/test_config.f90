program test_config
  use mod_prec,   only: dp
  use mod_config, only: run_config_t, load_config, validate_config
  implicit none

  type(run_config_t) :: cfg
  integer :: ierr
  character(len=256) :: errmsg
  character(len=128) :: fname

  ! 1. Full valid namelist with multi-entry forcing_files and mixed-case strings
  fname = 'build/tmp_cfg_valid.nml'
  call write_lines(fname, [ &
    character(len=120) :: &
    '&lag_time', &
    '  start_mjd = 57997.0d0', &
    '  duration_hours = 48.0d0', &
    '  tracking_dir = ''BACKWARD''', &
    '  dt_sec = 120.0d0', &
    '  output_interval_hours = 2.0d0', &
    '  max_forcing_gap_hours = 6.0d0', &
    '  release_interval_hours = 6.0d0', &
    '  release_end_mjd = 57996.0d0', &
    '/', &
    '&lag_io', &
    '  forcing_files = ''f_09.nc'', ''f_10.nc'', ''f_11.nc''', &
    '  particle_file = ''particles.dat''', &
    '  output_file = ''out.nc''', &
    '  obc_file = ''mesh_obc.dat''', &
    '/', &
    '&lag_physics', &
    '  coord_system = ''Spherical''', &
    '  fixed_depth = .false.', &
    '  vertical_vel_var = ''WW''', &
    '  rw_mode = 3', &
    '  dhor = 15.0d0', &
    '  dtrw_sec = 6.0d0', &
    '  diff_var = ''KM''', &
    '  use_wet_cells = .true.', &
    '/', &
    '&lag_output', &
    '  out_temp = .true.', &
    '  out_salinity = .true.', &
    '  sync_interval = 12', &
    '/' ])

  call load_config(fname, cfg, ierr, errmsg)
  if (ierr /= 0) then
    print *, 'Unexpected error:', trim(errmsg)
    error stop 'FAIL: valid full namelist rejected'
  end if
  if (cfg%n_forcing_files /= 3) error stop 'FAIL: n_forcing_files /= 3'
  if (trim(cfg%forcing_files(2)) /= 'f_10.nc') error stop 'FAIL: forcing_files(2)'
  if (trim(cfg%tracking_dir) /= 'backward') error stop 'FAIL: tracking_dir lowercase'
  if (abs(cfg%dir_sign - (-1.0_dp)) > 1.0e-12_dp) error stop 'FAIL: dir_sign backward'
  if (.not. cfg%is_spherical) error stop 'FAIL: is_spherical true'
  if (trim(cfg%vertical_vel_var) /= 'ww') error stop 'FAIL: vertical_vel_var lowercase'
  if (trim(cfg%diff_var) /= 'km') error stop 'FAIL: diff_var lowercase'
  if (.not. cfg%out_temp .or. .not. cfg%out_salinity) error stop 'FAIL: out_temp/salinity'

  ! 2. Minimal namelist with single forcing_files entry relying on defaults
  fname = 'build/tmp_cfg_min.nml'
  call write_lines(fname, [ &
    character(len=120) :: &
    '&lag_time', &
    '  start_mjd = 0.0d0', &
    '  duration_hours = 24.0d0', &
    '/', &
    '&lag_io', &
    '  forcing_files = ''ideal.nc''', &
    '  particle_file = ''p.dat''', &
    '  output_file = ''o.nc''', &
    '/', &
    '&lag_physics', &
    '/' ])

  call load_config(fname, cfg, ierr, errmsg)
  if (ierr /= 0) then
    print *, 'Unexpected error on minimal:', trim(errmsg)
    error stop 'FAIL: minimal namelist rejected'
  end if
  if (cfg%n_forcing_files /= 1) error stop 'FAIL: single forcing_files count /= 1'
  if (abs(cfg%dir_sign - 1.0_dp) > 1.0e-12_dp) error stop 'FAIL: default dir_sign'
  if (cfg%is_spherical) error stop 'FAIL: default cartesian'
  if (cfg%max_forcing_gap_hours > 0.0_dp) error stop 'FAIL: default max_forcing_gap_hours'
  if (cfg%rw_mode /= 0) error stop 'FAIL: default rw_mode'
  if (trim(cfg%diff_var) /= 'kh') error stop 'FAIL: default diff_var'
  if (cfg%use_wet_cells) error stop 'FAIL: default use_wet_cells'
  if (cfg%out_temp) error stop 'FAIL: default out_temp'

  ! 3. Empty forcing_files -> error
  cfg%forcing_files = ''
  call validate_config(cfg, ierr, errmsg)
  if (ierr == 0) error stop 'FAIL: empty forcing_files allowed'

  ! 4. Contradictory fixed_depth = .true. with rw_mode = 2 or 3 -> error
  cfg%forcing_files(1) = 'ideal.nc'
  cfg%fixed_depth = .true.
  cfg%rw_mode = 2
  call validate_config(cfg, ierr, errmsg)
  if (ierr == 0) error stop 'FAIL: fixed_depth + rw_mode=2 allowed'

  cfg%rw_mode = 3
  call validate_config(cfg, ierr, errmsg)
  if (ierr == 0) error stop 'FAIL: fixed_depth + rw_mode=3 allowed'

  ! 5. rw_mode = 1 with dt_sec not divisible by dtrw_sec -> error
  cfg%rw_mode = 1
  cfg%dt_sec = 120.0_dp
  cfg%dtrw_sec = 7.0_dp
  call validate_config(cfg, ierr, errmsg)
  if (ierr == 0) error stop 'FAIL: non-divisible dtrw_sec allowed'

  ! 6. Invalid tracking_dir / non-positive duration -> error
  cfg%rw_mode = 0
  cfg%dtrw_sec = 6.0_dp
  cfg%tracking_dir = 'sideways'
  call validate_config(cfg, ierr, errmsg)
  if (ierr == 0) error stop 'FAIL: invalid tracking_dir allowed'

  cfg%tracking_dir = 'forward'
  cfg%duration_hours = -5.0_dp
  call validate_config(cfg, ierr, errmsg)
  if (ierr == 0) error stop 'FAIL: negative duration allowed'

  print *, 'PASS: test_config'

contains

  subroutine write_lines(path, lines)
    character(len=*), intent(in) :: path
    character(len=*), intent(in) :: lines(:)
    integer :: u, k

    open(newunit=u, file=trim(path), status='replace', action='write')
    do k = 1, size(lines)
      write(u, '(A)') trim(lines(k))
    end do
    close(u)
  end subroutine write_lines

end program test_config
