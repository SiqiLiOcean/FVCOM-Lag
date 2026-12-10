program test_particles
  use mod_prec,      only: dp, stat_not_released, stat_active, stat_boundary_held, stat_out_of_domain
  use mod_config,    only: run_config_t
  use mod_mesh,      only: mesh_t, build_topology, compute_shape_coef, free_mesh
  use mod_forcing,   only: forcing_frame_t, free_forcing_frame
  use mod_particles, only: particles_t, load_particles, activate_due_particles, free_particles
  implicit none

  type(run_config_t)    :: cfg
  type(mesh_t)          :: mesh
  type(forcing_frame_t) :: fa, fb
  type(particles_t)     :: p
  integer :: ierr, u, i
  character(len=256) :: errmsg

  ! Build synthetic 4-triangle square mesh [0,100] x [0,100], h = 20 m
  mesh%m = 5; mesh%n = 4; mesh%kb = 3; mesh%kbm1 = 2; mesh%kbm2 = 1
  mesh%is_spherical = .false.; mesh%vxmin = 0.0_dp; mesh%vymin = 0.0_dp
  allocate(mesh%vx(0:5), mesh%vy(0:5), mesh%xc(0:4), mesh%yc(0:4), mesh%nv(0:4,4), mesh%h(0:5))
  mesh%vx = 0.0_dp; mesh%vy = 0.0_dp; mesh%xc = 0.0_dp; mesh%yc = 0.0_dp; mesh%nv = 0; mesh%h = 20.0_dp
  mesh%vx(1:5) = [0.0_dp, 100.0_dp, 100.0_dp, 0.0_dp, 50.0_dp]
  mesh%vy(1:5) = [0.0_dp, 0.0_dp, 100.0_dp, 100.0_dp, 50.0_dp]
  mesh%nv(1,1:3) = [1, 2, 5]; mesh%nv(2,1:3) = [2, 3, 5]
  mesh%nv(3,1:3) = [3, 4, 5]; mesh%nv(4,1:3) = [4, 1, 5]
  mesh%nv(1:4,4) = mesh%nv(1:4,1)
  do i = 1, 4
    mesh%xc(i) = sum(mesh%vx(mesh%nv(i,1:3))) / 3.0_dp
    mesh%yc(i) = sum(mesh%vy(mesh%nv(i,1:3))) / 3.0_dp
  end do
  call build_topology(mesh)
  call compute_shape_coef(mesh)

  ! Synthetic forcing frames: fa zeta = 1.0 m, fb zeta = 3.0 m (at alpha=0.5 -> ep=2.0 m)
  allocate(fa%zeta(5), fb%zeta(5), fa%wet_cells(4), fb%wet_cells(4))
  fa%zeta = 1.0_dp; fb%zeta = 3.0_dp
  fa%wet_cells = [1, 0, 1, 1]  ! element 2 dry
  fb%wet_cells = [1, 0, 1, 1]

  ! -------------------------------------------------------------------
  ! Test 1: 4-col legacy particle file -> release_mjd = start_mjd
  ! -------------------------------------------------------------------
  open(newunit=u, file='build/tmp_p4.dat', status='replace', action='write')
  write(u, '(A)') '# header comment'
  write(u, '(I4)') 3
  write(u, '(I4,3F10.2)') 10, 50.0, 10.0, 5.0    ! inside elem 1
  write(u, '(I4,3F10.2)') 20, 90.0, 50.0, 5.0    ! inside elem 2 (dry when use_wet_cells)
  write(u, '(I4,3F10.2)') 30, 150.0, 50.0, 5.0   ! outside mesh
  close(u)

  cfg = run_config_t()
  cfg%start_mjd = 57997.0_dp
  cfg%duration_hours = 24.0_dp
  cfg%dir_sign = 1.0_dp
  cfg%particle_file = 'build/tmp_p4.dat'
  cfg%input_sigma = .false.
  cfg%fixed_depth = .true.
  cfg%use_wet_cells = .true.

  call load_particles(cfg, mesh, p, ierr, errmsg)
  if (ierr /= 0) error stop 'FAIL: load 4-col particles'
  if (p%npts /= 3) error stop 'FAIL: npts /= 3'
  if (any(abs(p%release_mjd - 57997.0_dp) > 1.0e-12_dp)) error stop 'FAIL: 4-col release_mjd'
  if (any(p%status /= stat_not_released)) error stop 'FAIL: initial status not NOT_RELEASED'

  ! Activate at alpha=0 (ep=1.0, hp=20.0, z_in=5.0 -> zpt=-4.0, zp=-5/21, z_pin=5.0)
  call activate_due_particles(cfg, mesh, fa, fb, 0.0_dp, 57997.0_dp, p)
  if (p%status(1) /= stat_active)        error stop 'FAIL: p(1) should be active'
  if (p%status(2) /= stat_boundary_held) error stop 'FAIL: p(2) in dry cell should be boundary_held'
  if (p%status(3) /= stat_out_of_domain) error stop 'FAIL: p(3) outside mesh should be out_of_domain'
  if (abs(p%zpt(1) - (-4.0_dp)) > 1.0e-10_dp) error stop 'FAIL: p(1) zpt'
  if (abs(p%zp(1)  - (-5.0_dp/21.0_dp)) > 1.0e-10_dp) error stop 'FAIL: p(1) zp'
  if (abs(p%z_pin(1) - 5.0_dp) > 1.0e-10_dp) error stop 'FAIL: p(1) z_pin'
  call free_particles(p)

  ! -------------------------------------------------------------------
  ! Test 2: input_sigma=.true., fixed_depth=.true. at alpha=0.5 (ep=2.0, h=20 -> H=22)
  ! z_in = -0.5 -> zp = -0.5, zpt = -9.0, z_pin = 11.0
  ! -------------------------------------------------------------------
  open(newunit=u, file='build/tmp_p5.dat', status='replace', action='write')
  write(u, '(I4)') 2
  write(u, '(I4,4F12.4)') 1, 50.0, 10.0, -0.5, 0.0
  write(u, '(I4,4F12.4)') 2, 50.0, 10.0, -0.5, 0.25
  close(u)

  cfg%start_mjd = 0.0_dp
  cfg%duration_hours = 12.0_dp
  cfg%particle_file = 'build/tmp_p5.dat'
  cfg%input_sigma = .true.
  cfg%fixed_depth = .true.
  cfg%use_wet_cells = .false.

  call load_particles(cfg, mesh, p, ierr, errmsg)
  if (ierr /= 0) error stop 'FAIL: load 5-col idealized particles'
  if (abs(p%release_mjd(2) - 0.25_dp) > 1.0e-12_dp) error stop 'FAIL: 5-col release_mjd(2)'

  ! At t=0.0 only particle 1 activates
  call activate_due_particles(cfg, mesh, fa, fb, 0.5_dp, 0.0_dp, p)
  if (p%status(1) /= stat_active .or. p%status(2) /= stat_not_released) error stop 'FAIL: staggered activation at t=0'
  if (abs(p%zpt(1)   - (-9.0_dp)) > 1.0e-10_dp) error stop 'FAIL: input_sigma zpt'
  if (abs(p%z_pin(1) - 11.0_dp)   > 1.0e-10_dp) error stop 'FAIL: input_sigma z_pin'

  ! At t=0.25 particle 2 activates
  call activate_due_particles(cfg, mesh, fa, fb, 0.5_dp, 0.25_dp, p)
  if (p%status(2) /= stat_active) error stop 'FAIL: staggered activation at t=0.25'
  call free_particles(p)

  ! -------------------------------------------------------------------
  ! Test 3: Periodic batch release (forward & backward)
  ! -------------------------------------------------------------------
  open(newunit=u, file='build/tmp_pbatch.dat', status='replace', action='write')
  write(u, '(I4)') 2
  write(u, '(I4,3F10.2)') 1, 50.0, 10.0, 0.0
  write(u, '(I4,3F10.2)') 2, 10.0, 50.0, 0.0
  close(u)

  cfg%particle_file = 'build/tmp_pbatch.dat'
  cfg%start_mjd = 10.0_dp
  cfg%duration_hours = 12.0_dp
  cfg%release_interval_hours = 6.0_dp
  cfg%release_end_mjd = -9999.0_dp
  cfg%dir_sign = 1.0_dp
  call load_particles(cfg, mesh, p, ierr, errmsg)
  if (ierr /= 0 .or. p%npts /= 6) error stop 'FAIL: forward batch count /= 6'
  if (abs(p%release_mjd(5) - 10.5_dp) > 1.0e-12_dp) error stop 'FAIL: forward batch 3rd release time'
  call free_particles(p)

  cfg%dir_sign = -1.0_dp
  call load_particles(cfg, mesh, p, ierr, errmsg)
  if (ierr /= 0 .or. p%npts /= 6) error stop 'FAIL: backward batch count /= 6'
  if (abs(p%release_mjd(5) - 9.5_dp) > 1.0e-12_dp) error stop 'FAIL: backward batch 3rd release time'
  call free_particles(p)

  ! -------------------------------------------------------------------
  ! Test 4: Error when 0 particles fall inside run window
  ! -------------------------------------------------------------------
  cfg%release_interval_hours = 0.0_dp
  cfg%particle_file = 'build/tmp_p5.dat' ! releases at 0.0 and 0.25
  cfg%start_mjd = 100.0_dp
  cfg%duration_hours = 12.0_dp
  cfg%dir_sign = 1.0_dp
  call load_particles(cfg, mesh, p, ierr, errmsg)
  if (ierr == 0) error stop 'FAIL: should reject when 0 particles fall in run window'

  call free_forcing_frame(fa)
  call free_forcing_frame(fb)
  call free_mesh(mesh)

  print *, 'PASS: test_particles'
end program test_particles
