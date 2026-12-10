program test_forcing
  use mod_prec,    only: dp
  use mod_config,  only: run_config_t
  use mod_mesh,    only: mesh_t, load_mesh, free_mesh
  use mod_forcing, only: forcing_mgr_t, forcing_frame_t, init_forcing, &
                         locate_initial_bracket, read_forcing_frame, free_forcing_frame, close_forcing
  use netcdf
  implicit none

  type(run_config_t)    :: cfg
  type(mesh_t)          :: mesh
  type(forcing_mgr_t)   :: mgr
  type(forcing_frame_t) :: fa, fb
  integer :: ierr, idx_a, idx_b
  character(len=256) :: errmsg
  logical :: has_real_case

  ! Create two synthetic FVCOM forcing files with 3 overlapping hourly records:
  ! File 1: hours 0, 1, 2, 3, 4 (zeta = 1.0)
  ! File 2: hours 2, 3, 4, 5, 6 (zeta = 2.0)  -> overlap at hours 2, 3, 4 (3 overlaps)
  call write_synth_nc('build/tmp_f1.nc', [0,0,0,0,0], [0, 3600000, 7200000, 10800000, 14400000], 1.0_dp, .true., .true.)
  call write_synth_nc('build/tmp_f2.nc', [0,0,0,0,0], [7200000, 10800000, 14400000, 18000000, 21600000], 2.0_dp, .true., .true.)
  ! File 3: starts at hour 20 -> creates a 14-hour gap after File 2
  call write_synth_nc('build/tmp_f3.nc', [0,0], [72000000, 75600000], 3.0_dp, .true., .true.)
  ! File 4: missing temp and wet_cells
  call write_synth_nc('build/tmp_f4.nc', [0,0], [0, 3600000], 1.0_dp, .false., .false.)

  call load_mesh('build/tmp_f1.nc', .false., '', mesh, ierr, errmsg)
  if (ierr /= 0) error stop 'FAIL: load_mesh synthetic'

  ! -------------------------------------------------------------------
  ! Test 1 (Review Focus #2): Multi-file forcing_files with 3 overlaps
  ! -------------------------------------------------------------------
  cfg = run_config_t()
  cfg%start_mjd = 0.0_dp
  cfg%duration_hours = 6.0_dp
  cfg%tracking_dir = 'forward'
  cfg%dir_sign = 1.0_dp
  cfg%forcing_files(1) = 'build/tmp_f1.nc'
  cfg%forcing_files(2) = '  build/tmp_f2.nc  '
  cfg%particle_file = 'dummy'
  cfg%output_file = 'dummy'
  cfg%out_temp = .true.
  cfg%use_wet_cells = .true.

  call init_forcing(cfg, mesh, mgr, ierr, errmsg)
  if (ierr /= 0) then
    print *, 'init_forcing error:', trim(errmsg)
    error stop 'FAIL: Test 1 init_forcing failed'
  end if
  if (mgr%nrec /= 7) error stop 'FAIL: Test 1 expected 7 unique records'
  if (mgr%n_overlaps_skipped /= 3) error stop 'FAIL: Test 1 expected 3 overlaps skipped'

  ! Verify overlap hour 2 (timeline index 3) comes from later-listed file 2 (zeta = 2.0)
  call read_forcing_frame(mgr, mesh, 3, fa, ierr, errmsg)
  if (ierr /= 0) error stop 'FAIL: Test 1 read_forcing_frame(3)'
  if (abs(fa%zeta(1) - 2.0_dp) > 1.0e-6_dp) error stop 'FAIL: overlap should keep later-listed file'

  ! Verify hour 0 (index 1) comes from file 1 (zeta = 1.0)
  call read_forcing_frame(mgr, mesh, 1, fb, ierr, errmsg)
  if (abs(fb%zeta(1) - 1.0_dp) > 1.0e-6_dp) error stop 'FAIL: hour 0 should come from file 1'

  ! Verify backward bracket at hour 6 (0.25 days)
  call locate_initial_bracket(mgr, 0.25_dp, -1.0_dp, idx_a, idx_b)
  if (idx_a /= 7 .or. idx_b /= 6) error stop 'FAIL: backward bracket wrong'
  call close_forcing(mgr)

  ! Test unsorted file order in forcing_files (f2 listed before f1 -> sorted chronologically!)
  cfg%forcing_files = ''
  cfg%forcing_files(1) = 'build/tmp_f2.nc'
  cfg%forcing_files(2) = 'build/tmp_f1.nc'
  call init_forcing(cfg, mesh, mgr, ierr, errmsg)
  if (ierr /= 0 .or. mgr%nrec /= 7 .or. mgr%n_overlaps_skipped /= 3) then
    error stop 'FAIL: unsorted forcing_files failed'
  end if
  if (abs(mgr%timeline(1)%t_mjd - 0.0_dp) > 1.0e-9_dp) error stop 'FAIL: unsorted not sorted asc'
  call close_forcing(mgr)

  ! -------------------------------------------------------------------
  ! Test 2: Interior gap rejection (auto mode & explicit max_forcing_gap_hours)
  ! -------------------------------------------------------------------
  cfg%forcing_files = ''
  cfg%forcing_files(1) = 'build/tmp_f1.nc'
  cfg%forcing_files(2) = 'build/tmp_f2.nc'
  cfg%forcing_files(3) = 'build/tmp_f3.nc'
  cfg%duration_hours = 21.0_dp
  cfg%max_forcing_gap_hours = -1.0_dp
  call init_forcing(cfg, mesh, mgr, ierr, errmsg)
  if (ierr == 0) error stop 'FAIL: auto interior gap check did not reject 14h gap'

  cfg%max_forcing_gap_hours = 3.0_dp
  call init_forcing(cfg, mesh, mgr, ierr, errmsg)
  if (ierr == 0) error stop 'FAIL: explicit gap check did not reject 14h gap'

  ! Gap strictly OUTSIDE [0, 6h] touching t_req_max = 6h MUST be allowed!
  cfg%duration_hours = 6.0_dp
  cfg%max_forcing_gap_hours = -1.0_dp
  call init_forcing(cfg, mesh, mgr, ierr, errmsg)
  if (ierr /= 0) then
    print *, 'External gap err:', trim(errmsg)
    error stop 'FAIL: external gap touching endpoint falsely rejected'
  end if
  call close_forcing(mgr)

  ! -------------------------------------------------------------------
  ! Test 3: Coverage rejection
  ! -------------------------------------------------------------------
  cfg%forcing_files = ''
  cfg%forcing_files(1) = 'build/tmp_f1.nc'
  cfg%forcing_files(2) = 'build/tmp_f2.nc'
  cfg%duration_hours = 10.0_dp
  cfg%max_forcing_gap_hours = -1.0_dp
  call init_forcing(cfg, mesh, mgr, ierr, errmsg)
  if (ierr == 0) error stop 'FAIL: coverage check did not reject end > max forcing time'

  ! -------------------------------------------------------------------
  ! Test 4: Fail-fast missing optional variable (temp / wet_cells)
  ! -------------------------------------------------------------------
  cfg%forcing_files = ''
  cfg%forcing_files(1) = 'build/tmp_f4.nc'
  cfg%duration_hours = 1.0_dp
  cfg%out_temp = .true.
  cfg%use_wet_cells = .false.
  call init_forcing(cfg, mesh, mgr, ierr, errmsg)
  if (ierr == 0) error stop 'FAIL: missing temp was not rejected'

  cfg%out_temp = .false.
  cfg%use_wet_cells = .true.
  call init_forcing(cfg, mesh, mgr, ierr, errmsg)
  if (ierr == 0) error stop 'FAIL: missing wet_cells was not rejected'

  call free_mesh(mesh)

  ! -------------------------------------------------------------------
  ! Test 5: River-plume example forcing NetCDF
  ! -------------------------------------------------------------------
  inquire(file='examples/river_plume/river_plume_forcing.nc', exist=has_real_case)
  if (has_real_case) then
    call load_mesh('examples/river_plume/river_plume_forcing.nc', &
                   .false., 'examples/river_plume/river_plume_obc.dat', mesh, ierr, errmsg)
    if (ierr /= 0) error stop 'FAIL: load river_plume mesh'
    cfg = run_config_t()
    cfg%start_mjd = 5.0_dp
    cfg%duration_hours = 360.0_dp
    cfg%n_forcing_files = 1
    cfg%forcing_files(1) = 'examples/river_plume/river_plume_forcing.nc'
    cfg%particle_file = 'dummy'
    cfg%output_file = 'dummy'
    cfg%out_temp = .true.
    cfg%out_salinity = .true.
    cfg%rw_mode = 2
    cfg%fixed_depth = .false.

    call init_forcing(cfg, mesh, mgr, ierr, errmsg)
    if (ierr /= 0) then
      print *, 'River-plume init_forcing err:', trim(errmsg)
      error stop 'FAIL: river_plume init_forcing'
    end if
    call locate_initial_bracket(mgr, cfg%start_mjd, 1.0_dp, idx_a, idx_b)
    call read_forcing_frame(mgr, mesh, idx_a, fa, ierr, errmsg)
    if (ierr /= 0) error stop 'FAIL: river_plume read_forcing_frame a'
    call read_forcing_frame(mgr, mesh, idx_b, fb, ierr, errmsg)
    if (ierr /= 0) error stop 'FAIL: river_plume read_forcing_frame b'
    print '(A,I5,A,F10.4,A,F10.4)', '  river_plume forcing nrec=', mgr%nrec, &
      ' bracket=', fa%t_mjd, ' .. ', fb%t_mjd
    call free_forcing_frame(fa)
    call free_forcing_frame(fb)
    call close_forcing(mgr)
    call free_mesh(mesh)
  end if

  print *, 'PASS: test_forcing'

contains

  subroutine write_synth_nc(path, itimes, itimes2, zeta_val, with_temp, with_wet)
    character(len=*), intent(in) :: path
    integer,          intent(in) :: itimes(:), itimes2(:)
    real(dp),         intent(in) :: zeta_val
    logical,          intent(in) :: with_temp, with_wet

    integer :: ncid, st, nt, d_node, d_nele, d_slay, d_slev, d_three, d_time
    integer :: v_x, v_y, v_xc, v_yc, v_h, v_nv, v_slev
    integer :: v_it, v_it2, v_zeta, v_u, v_v, v_om, v_t, v_wc
    real(dp) :: vx(5), vy(5), xc(4), yc(4), h(5), slev(5,3)
    integer  :: nv(4,3), k
    real(dp), allocatable :: z_arr(:,:), u_arr(:,:,:), om_arr(:,:,:), t_arr(:,:,:)
    integer,  allocatable :: wc_arr(:,:)

    nt = size(itimes)
    vx = [0.0_dp, 100.0_dp, 100.0_dp, 0.0_dp, 50.0_dp]
    vy = [0.0_dp, 0.0_dp, 100.0_dp, 100.0_dp, 50.0_dp]
    nv(1,:) = [1, 2, 5]; nv(2,:) = [2, 3, 5]; nv(3,:) = [3, 4, 5]; nv(4,:) = [4, 1, 5]
    do k = 1, 4
      xc(k) = sum(vx(nv(k,:))) / 3.0_dp
      yc(k) = sum(vy(nv(k,:))) / 3.0_dp
    end do
    h = 20.0_dp
    slev(:,1) = 0.0_dp; slev(:,2) = -0.5_dp; slev(:,3) = -1.0_dp

    st = nf90_create(trim(path), nf90_clobber, ncid)
    st = nf90_def_dim(ncid, 'node',   5, d_node)
    st = nf90_def_dim(ncid, 'nele',   4, d_nele)
    st = nf90_def_dim(ncid, 'siglay', 2, d_slay)
    st = nf90_def_dim(ncid, 'siglev', 3, d_slev)
    st = nf90_def_dim(ncid, 'three',  3, d_three)
    st = nf90_def_dim(ncid, 'time',   nf90_unlimited, d_time)

    st = nf90_def_var(ncid, 'x',      nf90_double, [d_node], v_x)
    st = nf90_def_var(ncid, 'y',      nf90_double, [d_node], v_y)
    st = nf90_def_var(ncid, 'xc',     nf90_double, [d_nele], v_xc)
    st = nf90_def_var(ncid, 'yc',     nf90_double, [d_nele], v_yc)
    st = nf90_def_var(ncid, 'h',      nf90_double, [d_node], v_h)
    st = nf90_def_var(ncid, 'nv',     nf90_int,    [d_nele, d_three], v_nv)
    st = nf90_def_var(ncid, 'siglev', nf90_double, [d_node, d_slev],  v_slev)
    st = nf90_def_var(ncid, 'Itime',  nf90_int,    [d_time], v_it)
    st = nf90_def_var(ncid, 'Itime2', nf90_int,    [d_time], v_it2)
    st = nf90_def_var(ncid, 'zeta',   nf90_double, [d_node, d_time], v_zeta)
    st = nf90_def_var(ncid, 'u',      nf90_double, [d_nele, d_slay, d_time], v_u)
    st = nf90_def_var(ncid, 'v',      nf90_double, [d_nele, d_slay, d_time], v_v)
    st = nf90_def_var(ncid, 'omega',  nf90_double, [d_node, d_slev, d_time], v_om)
    if (with_temp) st = nf90_def_var(ncid, 'temp', nf90_double, [d_node, d_slay, d_time], v_t)
    if (with_wet)  st = nf90_def_var(ncid, 'wet_cells', nf90_int, [d_nele, d_time], v_wc)
    st = nf90_enddef(ncid)

    st = nf90_put_var(ncid, v_x, vx); st = nf90_put_var(ncid, v_y, vy)
    st = nf90_put_var(ncid, v_xc, xc); st = nf90_put_var(ncid, v_yc, yc)
    st = nf90_put_var(ncid, v_h, h); st = nf90_put_var(ncid, v_nv, nv)
    st = nf90_put_var(ncid, v_slev, slev)
    st = nf90_put_var(ncid, v_it, itimes); st = nf90_put_var(ncid, v_it2, itimes2)

    allocate(z_arr(5, nt), u_arr(4, 2, nt), om_arr(5, 3, nt))
    z_arr = zeta_val; u_arr = 0.1_dp; om_arr = 0.0_dp
    st = nf90_put_var(ncid, v_zeta, z_arr)
    st = nf90_put_var(ncid, v_u, u_arr)
    st = nf90_put_var(ncid, v_v, u_arr)
    st = nf90_put_var(ncid, v_om, om_arr)
    if (with_temp) then
      allocate(t_arr(5, 2, nt)); t_arr = 15.0_dp
      st = nf90_put_var(ncid, v_t, t_arr); deallocate(t_arr)
    end if
    if (with_wet) then
      allocate(wc_arr(4, nt)); wc_arr = 1
      st = nf90_put_var(ncid, v_wc, wc_arr); deallocate(wc_arr)
    end if
    deallocate(z_arr, u_arr, om_arr)
    st = nf90_close(ncid)
  end subroutine write_synth_nc

end program test_forcing
