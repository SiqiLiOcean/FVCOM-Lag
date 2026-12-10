program test_tracking
  use mod_prec,      only: dp, zero, pi, sec_per_day, &
                           stat_not_released, stat_active, stat_boundary_held, stat_out_of_domain
  use mod_config,    only: run_config_t
  use mod_mesh,      only: mesh_t, build_topology, compute_shape_coef, free_mesh
  use mod_forcing,   only: forcing_frame_t, free_forcing_frame
  use mod_particles, only: particles_t, activate_due_particles, free_particles
  use mod_tracking,  only: init_rng, cubic_spline_natural, step_particles, evaluate_output_fields
  implicit none

  call test_uniform_and_rotation()
  call test_ww_sloping_bathymetry()
  call test_boundaries_and_wetdry()
  call test_spline_and_random_walk()
  call test_spherical_and_midstep_release()

  print *, 'PASS: test_tracking'

contains

  subroutine make_square_mesh(x0, x1, y0, y1, nx, ny, kb, is_sph, obc_right, mesh)
    real(dp),     intent(in)  :: x0, x1, y0, y1
    integer,      intent(in)  :: nx, ny, kb
    logical,      intent(in)  :: is_sph, obc_right
    type(mesh_t), intent(out) :: mesh

    integer :: ix, iy, id, ie, n1, n2, n3, n4, k, nobc
    integer, allocatable :: obc_nodes(:)
    real(dp) :: dx, dy

    mesh%m = (nx + 1) * (ny + 1)
    mesh%n = 2 * nx * ny
    mesh%kb = kb; mesh%kbm1 = kb - 1; mesh%kbm2 = max(kb - 2, 0)
    mesh%is_spherical = is_sph
    mesh%vxmin = zero; mesh%vymin = zero

    allocate(mesh%vx(0:mesh%m), mesh%vy(0:mesh%m), mesh%xc(0:mesh%n), mesh%yc(0:mesh%n))
    allocate(mesh%h(0:mesh%m), mesh%nv(0:mesh%n, 4))
    allocate(mesh%z(0:mesh%m, kb), mesh%zz(0:mesh%m, kb), mesh%dz(0:mesh%m, kb), mesh%dzz(0:mesh%m, kb))
    allocate(mesh%z1(0:mesh%n, kb), mesh%zz1(0:mesh%n, kb), mesh%dz1(0:mesh%n, kb), mesh%dzz1(0:mesh%n, kb))
    mesh%vx = zero; mesh%vy = zero; mesh%xc = zero; mesh%yc = zero; mesh%h = 20.0_dp; mesh%nv = 0
    mesh%z = zero; mesh%zz = zero; mesh%dz = zero; mesh%dzz = zero
    mesh%z1 = zero; mesh%zz1 = zero; mesh%dz1 = zero; mesh%dzz1 = zero

    dx = (x1 - x0) / real(nx, dp)
    dy = (y1 - y0) / real(ny, dp)
    do iy = 0, ny
      do ix = 0, nx
        id = iy * (nx + 1) + ix + 1
        mesh%vx(id) = x0 + real(ix, dp) * dx
        if (is_sph) mesh%vx(id) = modulo(mesh%vx(id), 360.0_dp)
        mesh%vy(id) = y0 + real(iy, dp) * dy
      end do
    end do

    ie = 0
    do iy = 0, ny - 1
      do ix = 0, nx - 1
        n1 = iy * (nx + 1) + ix + 1
        n2 = n1 + 1
        n3 = n2 + (nx + 1)
        n4 = n1 + (nx + 1)
        ie = ie + 1; mesh%nv(ie, 1:3) = [n1, n2, n3]; mesh%nv(ie, 4) = n1
        ie = ie + 1; mesh%nv(ie, 1:3) = [n1, n3, n4]; mesh%nv(ie, 4) = n1
      end do
    end do

    do ie = 1, mesh%n
      if (is_sph) then
        ! Handle centroid across 360/0 seam carefully
        mesh%xc(ie) = modulo(mesh%vx(mesh%nv(ie,1)) + &
          (modulo(mesh%vx(mesh%nv(ie,2)) - mesh%vx(mesh%nv(ie,1)) + 180.0_dp, 360.0_dp) - 180.0_dp + &
           modulo(mesh%vx(mesh%nv(ie,3)) - mesh%vx(mesh%nv(ie,1)) + 180.0_dp, 360.0_dp) - 180.0_dp) / 3.0_dp, 360.0_dp)
      else
        mesh%xc(ie) = sum(mesh%vx(mesh%nv(ie,1:3))) / 3.0_dp
      end if
      mesh%yc(ie) = sum(mesh%vy(mesh%nv(ie,1:3))) / 3.0_dp
    end do

    do k = 1, kb
      mesh%z(1:mesh%m, k) = -real(k - 1, dp) / real(kb - 1, dp)
    end do
    do k = 1, mesh%kbm1
      mesh%zz(1:mesh%m, k) = 0.5_dp * (mesh%z(1:mesh%m, k) + mesh%z(1:mesh%m, k+1))
      mesh%dz(1:mesh%m, k) = mesh%z(1:mesh%m, k) - mesh%z(1:mesh%m, k+1)
    end do
    mesh%zz(1:mesh%m, kb) = 2.0_dp*mesh%zz(1:mesh%m, mesh%kbm1) - mesh%zz(1:mesh%m, max(mesh%kbm2,1))
    do ie = 1, mesh%n
      mesh%z1(ie,:)  = (mesh%z(mesh%nv(ie,1),:)  + mesh%z(mesh%nv(ie,2),:)  + mesh%z(mesh%nv(ie,3),:)) / 3.0_dp
      mesh%zz1(ie,:) = (mesh%zz(mesh%nv(ie,1),:) + mesh%zz(mesh%nv(ie,2),:) + mesh%zz(mesh%nv(ie,3),:)) / 3.0_dp
      mesh%dz1(ie,:) = (mesh%dz(mesh%nv(ie,1),:) + mesh%dz(mesh%nv(ie,2),:) + mesh%dz(mesh%nv(ie,3),:)) / 3.0_dp
    end do

    if (obc_right) then
      nobc = ny + 1
      allocate(obc_nodes(nobc))
      do iy = 0, ny
        obc_nodes(iy + 1) = iy * (nx + 1) + nx + 1
      end do
      call build_topology(mesh, obc_nodes)
      deallocate(obc_nodes)
    else
      call build_topology(mesh)
    end if
    call compute_shape_coef(mesh)
  end subroutine make_square_mesh

  subroutine init_single_particle(p, npts, x0, y0, z0, rel_mjd)
    type(particles_t), intent(out) :: p
    integer,           intent(in)  :: npts
    real(dp),          intent(in)  :: x0, y0, z0, rel_mjd
    integer :: i

    p%npts = npts
    allocate(p%label(npts), p%release_mjd(npts), p%x_init(npts), p%y_init(npts), p%z_in(npts))
    allocate(p%status(npts), p%host(npts), p%xp(npts), p%yp(npts), p%zp(npts), p%zpt(npts), p%z_pin(npts))
    allocate(p%hp(npts), p%ep(npts), p%up(npts), p%vp(npts), p%wp(npts))
    allocate(p%temp(npts), p%sal(npts))
    do i = 1, npts
      p%label(i) = i
    end do
    p%release_mjd = rel_mjd
    p%x_init = x0; p%y_init = y0; p%z_in = z0
    p%xp = x0; p%yp = y0; p%zp = zero; p%zpt = zero; p%z_pin = zero
    p%hp = zero; p%ep = zero; p%up = zero; p%vp = zero; p%wp = zero
    p%temp = zero; p%sal = zero
    p%status = stat_not_released; p%host = 0
  end subroutine init_single_particle

  subroutine test_uniform_and_rotation()
    type(run_config_t)    :: cfg
    type(mesh_t)          :: mesh
    type(forcing_frame_t) :: fa, fb
    type(particles_t)     :: p
    integer :: k, ie
    real(dp) :: tcur, omega_rot, xstart, ystart

    call make_square_mesh(-2000.0_dp, 2000.0_dp, -2000.0_dp, 2000.0_dp, 8, 8, 5, .false., .false., mesh)
    allocate(fa%zeta(mesh%m), fb%zeta(mesh%m), fa%u(mesh%n, mesh%kbm1), fb%u(mesh%n, mesh%kbm1))
    allocate(fa%v(mesh%n, mesh%kbm1), fb%v(mesh%n, mesh%kbm1))
    allocate(fa%omega(mesh%m, mesh%kb), fb%omega(mesh%m, mesh%kb))
    fa%t_mjd = 0.0_dp; fb%t_mjd = 1.0_dp
    fa%zeta = zero; fb%zeta = zero; fa%omega = zero; fb%omega = zero
    fa%u = 0.5_dp; fb%u = 0.5_dp
    fa%v = -0.25_dp; fb%v = -0.25_dp

    cfg = run_config_t()
    cfg%start_mjd = 0.0_dp; cfg%duration_hours = 24.0_dp; cfg%dir_sign = 1.0_dp
    cfg%fixed_depth = .true.; cfg%vertical_vel_var = 'omega'

    xstart = 0.0_dp; ystart = 0.0_dp
    call init_single_particle(p, 1, xstart, ystart, 0.0_dp, 0.0_dp)
    call activate_due_particles(cfg, mesh, fa, fb, 0.0_dp, 0.0_dp, p)

    ! Uniform flow forward 10 steps of 60s -> dx = 300 m, dy = -150 m
    tcur = 0.0_dp
    do k = 1, 10
      call step_particles(cfg, mesh, fa, fb, tcur, 60.0_dp, p)
      tcur = tcur + 60.0_dp / sec_per_day
    end do
    if (abs(p%xp(1) - 300.0_dp) > 1.0e-8_dp .or. abs(p%yp(1) - (-150.0_dp)) > 1.0e-8_dp) then
      error stop 'FAIL: uniform forward displacement'
    end if

    ! Backward 10 steps of 60s -> back to (0, 0)
    cfg%dir_sign = -1.0_dp; cfg%start_mjd = tcur
    fa%t_mjd = 1.0_dp; fb%t_mjd = 0.0_dp
    do k = 1, 10
      call step_particles(cfg, mesh, fa, fb, tcur, 60.0_dp, p)
      tcur = tcur - 60.0_dp / sec_per_day
    end do
    if (abs(p%xp(1) - xstart) > 1.0e-8_dp .or. abs(p%yp(1) - ystart) > 1.0e-8_dp) then
      error stop 'FAIL: uniform backward reversibility'
    end if
    call free_particles(p)

    ! Solid-body rotation forward 12h then backward 12h
    omega_rot = pi / (12.0_dp * 3600.0_dp)
    do ie = 1, mesh%n
      fa%u(ie, :) = -omega_rot * mesh%yc(ie)
      fa%v(ie, :) =  omega_rot * mesh%xc(ie)
    end do
    fb%u = fa%u; fb%v = fa%v
    fa%t_mjd = 0.0_dp; fb%t_mjd = 1.0_dp

    cfg%dir_sign = 1.0_dp; cfg%start_mjd = 0.0_dp; cfg%duration_hours = 12.0_dp
    call init_single_particle(p, 1, 500.0_dp, 0.0_dp, 0.0_dp, 0.0_dp)
    call activate_due_particles(cfg, mesh, fa, fb, 0.0_dp, 0.0_dp, p)
    tcur = 0.0_dp
    do k = 1, 360  ! 360 * 120s = 12h
      call step_particles(cfg, mesh, fa, fb, tcur, 120.0_dp, p)
      tcur = tcur + 120.0_dp / sec_per_day
    end do
    ! After half rotation, should be near (-500, 0)
    if (hypot(p%xp(1) + 500.0_dp, p%yp(1)) > 5.0e-2_dp) error stop 'FAIL: rotation half-turn accuracy'

    cfg%dir_sign = -1.0_dp; cfg%start_mjd = tcur
    fa%t_mjd = 1.0_dp; fb%t_mjd = 0.0_dp
    do k = 1, 360
      call step_particles(cfg, mesh, fa, fb, tcur, 120.0_dp, p)
      tcur = tcur - 120.0_dp / sec_per_day
    end do
    if (hypot(p%xp(1) - 500.0_dp, p%yp(1)) > 1.0e-3_dp) error stop 'FAIL: rotation backward reversibility'

    call free_particles(p); call free_forcing_frame(fa); call free_forcing_frame(fb); call free_mesh(mesh)
  end subroutine test_uniform_and_rotation

  subroutine test_ww_sloping_bathymetry()
    type(run_config_t)    :: cfg
    type(mesh_t)          :: mesh
    type(forcing_frame_t) :: fa, fb
    type(particles_t)     :: p
    integer :: i, k
    real(dp) :: tcur, z0

    call make_square_mesh(0.0_dp, 1000.0_dp, 0.0_dp, 1000.0_dp, 6, 6, 5, .false., .false., mesh)
    ! Sloping bathymetry h(x) = 10 + 0.02 * x (10 m at x=0 to 30 m at x=1000)
    do i = 1, mesh%m
      mesh%h(i) = 10.0_dp + 0.02_dp * mesh%vx(i)
    end do

    allocate(fa%zeta(mesh%m), fb%zeta(mesh%m), fa%u(mesh%n, mesh%kbm1), fb%u(mesh%n, mesh%kbm1))
    allocate(fa%v(mesh%n, mesh%kbm1), fb%v(mesh%n, mesh%kbm1))
    allocate(fa%ww(mesh%n, mesh%kbm1), fb%ww(mesh%n, mesh%kbm1))
    fa%t_mjd = 0.0_dp; fb%t_mjd = 1.0_dp
    fa%zeta = zero; fb%zeta = zero
    fa%u = 1.0_dp; fb%u = 1.0_dp; fa%v = zero; fb%v = zero
    fa%ww = zero; fb%ww = zero

    cfg = run_config_t()
    cfg%start_mjd = 0.0_dp; cfg%duration_hours = 1.0_dp; cfg%dir_sign = 1.0_dp
    cfg%fixed_depth = .false.; cfg%input_sigma = .false.; cfg%vertical_vel_var = 'ww'

    call init_single_particle(p, 1, 100.0_dp, 500.0_dp, 5.0_dp, 0.0_dp) ! z = -5 m at h = 12 m
    call activate_due_particles(cfg, mesh, fa, fb, 0.0_dp, 0.0_dp, p)
    z0 = p%zpt(1)
    tcur = 0.0_dp
    do k = 1, 10  ! 10 * 50s -> moves 500 m to x=600 (h=22 m)
      call step_particles(cfg, mesh, fa, fb, tcur, 50.0_dp, p)
      tcur = tcur + 50.0_dp / sec_per_day
    end do
    ! With Cartesian ww = 0, zpt MUST remain -5.0 m while sigma changes from -5/12 to -5/22!
    if (abs(p%zpt(1) - z0) > 1.0e-8_dp) error stop 'FAIL: ww mode did not conserve Cartesian z over slope'
    if (abs(p%zp(1) - (-5.0_dp / 22.0_dp)) > 1.0e-6_dp) error stop 'FAIL: ww mode sigma not updated over slope'

    call free_particles(p); call free_forcing_frame(fa); call free_forcing_frame(fb); call free_mesh(mesh)
  end subroutine test_ww_sloping_bathymetry

  subroutine test_boundaries_and_wetdry()
    type(run_config_t)    :: cfg
    type(mesh_t)          :: mesh
    type(forcing_frame_t) :: fa, fb
    type(particles_t)     :: p
    real(dp) :: xp0, yp0, zp0

    ! Square [0, 100] x [0, 100] with right edge (x=100) open boundary (ISBCE=2), left edge solid (ISBCE=1)
    call make_square_mesh(0.0_dp, 100.0_dp, 0.0_dp, 100.0_dp, 4, 4, 5, .false., .true., mesh)
    allocate(fa%zeta(mesh%m), fb%zeta(mesh%m), fa%u(mesh%n, mesh%kbm1), fb%u(mesh%n, mesh%kbm1))
    allocate(fa%v(mesh%n, mesh%kbm1), fb%v(mesh%n, mesh%kbm1))
    allocate(fa%omega(mesh%m, mesh%kb), fb%omega(mesh%m, mesh%kb))
    allocate(fa%wet_cells(mesh%n), fb%wet_cells(mesh%n))
    fa%t_mjd = 0.0_dp; fb%t_mjd = 1.0_dp
    fa%zeta = zero; fb%zeta = zero; fa%v = zero; fb%v = zero
    fa%omega = -0.1_dp; fb%omega = -0.1_dp
    fa%wet_cells = 1; fb%wet_cells = 1

    cfg = run_config_t()
    cfg%start_mjd = 0.0_dp; cfg%duration_hours = 1.0_dp; cfg%dir_sign = 1.0_dp
    cfg%fixed_depth = .false.; cfg%vertical_vel_var = 'omega'; cfg%use_wet_cells = .false.

    ! 1. Push into LEFT solid boundary (u = -2 m/s, dt = 30 s from x = 5 m) -> STAT_BOUNDARY_HELD + zp rolled back!
    fa%u = -2.0_dp; fb%u = -2.0_dp
    call init_single_particle(p, 1, 5.0_dp, 50.0_dp, 5.0_dp, 0.0_dp)
    call activate_due_particles(cfg, mesh, fa, fb, 0.0_dp, 0.0_dp, p)
    xp0 = p%xp(1); yp0 = p%yp(1); zp0 = p%zp(1)
    call step_particles(cfg, mesh, fa, fb, 0.0_dp, 30.0_dp, p)
    if (p%status(1) /= stat_boundary_held) error stop 'FAIL: solid boundary should yield STAT_BOUNDARY_HELD'
    if (abs(p%xp(1) - xp0) > 1.0e-12_dp .or. abs(p%zp(1) - zp0) > 1.0e-12_dp) then
      error stop 'FAIL: solid boundary hold did not roll back zp'
    end if
    call free_particles(p)

    ! 2. Push out RIGHT open boundary (u = +2 m/s, dt = 30 s from x = 95 m) -> STAT_OUT_OF_DOMAIN
    fa%u = 2.0_dp; fb%u = 2.0_dp
    call init_single_particle(p, 1, 95.0_dp, 50.0_dp, 5.0_dp, 0.0_dp)
    call activate_due_particles(cfg, mesh, fa, fb, 0.0_dp, 0.0_dp, p)
    call step_particles(cfg, mesh, fa, fb, 0.0_dp, 30.0_dp, p)
    if (p%status(1) /= stat_out_of_domain) error stop 'FAIL: open boundary exit should yield STAT_OUT_OF_DOMAIN'
    call free_particles(p)

    ! 3. Wet/dry: host cell dries in fb -> held; re-wets -> resumes moving
    cfg%use_wet_cells = .true.
    fa%u = 0.5_dp; fb%u = 0.5_dp; fa%omega = zero; fb%omega = zero
    call init_single_particle(p, 1, 50.0_dp, 50.0_dp, 5.0_dp, 0.0_dp)
    call activate_due_particles(cfg, mesh, fa, fb, 0.0_dp, 0.0_dp, p)
    fb%wet_cells(p%host(1)) = 0
    xp0 = p%xp(1)
    call step_particles(cfg, mesh, fa, fb, 0.0_dp, 20.0_dp, p)
    if (p%status(1) /= stat_boundary_held .or. abs(p%xp(1) - xp0) > 1.0e-12_dp) then
      error stop 'FAIL: drying host cell should hold particle'
    end if
    fb%wet_cells = 1
    call step_particles(cfg, mesh, fa, fb, 20.0_dp/sec_per_day, 20.0_dp, p)
    if (p%status(1) /= stat_active .or. abs(p%xp(1) - (xp0 + 10.0_dp)) > 1.0e-8_dp) then
      error stop 'FAIL: re-wetted cell should resume advection'
    end if

    call free_particles(p); call free_forcing_frame(fa); call free_forcing_frame(fb); call free_mesh(mesh)
  end subroutine test_boundaries_and_wetdry

  subroutine test_spline_and_random_walk()
    type(run_config_t)    :: cfg
    type(mesh_t)          :: mesh
    type(forcing_frame_t) :: fa, fb
    type(particles_t)     :: p
    integer, parameter :: npts = 500
    real(dp) :: xs(6), ys(6), y2(6), var_x, mean_x, theory_var, tcur
    integer :: k

    ! 1. Cubic spline test (verifies --sig fix): natural cubic y(x) = x*(1-x) -> y'' = -2 at interior
    ! Natural cubic with y(x) = x^3 - 3x^2 + 2x has y''(0)=0? Actually y(x) = sin(pi*x): y''(0)=0, y''(1)=0!
    xs = [0.0_dp, 0.2_dp, 0.4_dp, 0.6_dp, 0.8_dp, 1.0_dp]
    ys = sin(pi * xs)
    call cubic_spline_natural(xs, ys, 6, y2)
    ! Exact y''(0.4) = -pi^2 * sin(0.4*pi) ~ -9.3865
    if (abs(y2(3) - (-pi*pi*sin(pi*0.4_dp))) > 0.35_dp) then
      print *, 'spline y2(3)=', y2(3), 'exact=', -pi*pi*sin(pi*0.4_dp)
      error stop 'FAIL: cubic_spline_natural inaccurate'
    end if

    ! 2. Horizontal RW variance check (rw_mode = 1, 500 particles, zero velocity, dhor=20 m^2/s)
    call make_square_mesh(-5000.0_dp, 5000.0_dp, -5000.0_dp, 5000.0_dp, 4, 4, 6, .false., .false., mesh)
    allocate(fa%zeta(mesh%m), fb%zeta(mesh%m), fa%u(mesh%n, mesh%kbm1), fb%u(mesh%n, mesh%kbm1))
    allocate(fa%v(mesh%n, mesh%kbm1), fb%v(mesh%n, mesh%kbm1))
    allocate(fa%omega(mesh%m, mesh%kb), fb%omega(mesh%m, mesh%kb))
    allocate(fa%kh(mesh%m, mesh%kb), fb%kh(mesh%m, mesh%kb))
    fa%t_mjd = 0.0_dp; fb%t_mjd = 1.0_dp
    fa%zeta = zero; fb%zeta = zero; fa%u = zero; fb%u = zero; fa%v = zero; fb%v = zero
    fa%omega = zero; fb%omega = zero
    fa%kh = 0.01_dp; fb%kh = 0.01_dp

    cfg = run_config_t()
    cfg%start_mjd = 0.0_dp; cfg%duration_hours = 1.0_dp; cfg%dir_sign = 1.0_dp
    cfg%fixed_depth = .true.; cfg%rw_mode = 1; cfg%dhor = 20.0_dp; cfg%dtrw_sec = 6.0_dp
    call init_rng(42)
    call init_single_particle(p, npts, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp)
    call activate_due_particles(cfg, mesh, fa, fb, 0.0_dp, 0.0_dp, p)

    tcur = 0.0_dp
    do k = 1, 10 ! 10 * 60s = 600s -> theory Var(dx) = 2 * 20 * 600 = 24000 m^2
      call step_particles(cfg, mesh, fa, fb, tcur, 60.0_dp, p)
      tcur = tcur + 60.0_dp / sec_per_day
    end do
    mean_x = sum(p%xp) / real(npts, dp)
    var_x  = sum((p%xp - mean_x)**2) / real(npts - 1, dp)
    theory_var = 2.0_dp * 20.0_dp * 600.0_dp
    if (abs(var_x - theory_var) / theory_var > 0.25_dp) then
      print *, 'Horiz RW var_x=', var_x, 'theory=', theory_var
      error stop 'FAIL: horizontal RW variance out of range'
    end if
    call free_particles(p)

    ! 3. Vertical RW (rw_mode = 2) forward AND backward under debug bounds checking
    cfg%fixed_depth = .false.; cfg%rw_mode = 2; cfg%dtrw_sec = 6.0_dp
    do k = 1, mesh%kb
      fa%kh(:, k) = 0.005_dp + 0.01_dp * sin(pi * abs(mesh%z(1, k)))
    end do
    fb%kh = fa%kh

    call init_single_particle(p, 50, 0.0_dp, 0.0_dp, 10.0_dp, 0.0_dp)
    call activate_due_particles(cfg, mesh, fa, fb, 0.0_dp, 0.0_dp, p)
    call step_particles(cfg, mesh, fa, fb, 0.0_dp, 60.0_dp, p)
    if (any(p%zp > zero .or. p%zp < -1.0_dp)) error stop 'FAIL: vertical RW sigma out of [-1,0] (forward)'
    if (maxval(abs(p%zp - (-0.5_dp))) < 1.0e-4_dp) error stop 'FAIL: vertical RW did not move particles'

    cfg%dir_sign = -1.0_dp
    fa%t_mjd = 1.0_dp; fb%t_mjd = 0.0_dp
    call step_particles(cfg, mesh, fa, fb, 0.5_dp, 60.0_dp, p)
    if (any(p%zp > zero .or. p%zp < -1.0_dp)) error stop 'FAIL: vertical RW sigma out of [-1,0] (backward)'
    call free_particles(p)

    ! 4. Vertical RW well-mixed / near-zero Kh test near surface (z = -0.5 m inside top 1 m):
    ! Must NOT teleport particles when they never crossed z = 0!
    cfg%dir_sign = 1.0_dp
    fa%t_mjd = 0.0_dp; fb%t_mjd = 1.0_dp
    fa%kh = 1.0e-8_dp; fb%kh = 1.0e-8_dp
    call init_single_particle(p, 50, 0.0_dp, 0.0_dp, 0.5_dp, 0.0_dp)
    call activate_due_particles(cfg, mesh, fa, fb, 0.0_dp, 0.0_dp, p)
    call step_particles(cfg, mesh, fa, fb, 0.0_dp, 60.0_dp, p)
    if (maxval(abs(p%zpt - (-0.5_dp))) > 0.05_dp) then
      print *, 'Spurious surface displacement max=', maxval(abs(p%zpt - (-0.5_dp)))
      error stop 'FAIL: vertical RW teleported particles inside domain with Kh=1e-8'
    end if

    call free_particles(p); call free_forcing_frame(fa); call free_forcing_frame(fb); call free_mesh(mesh)
  end subroutine test_spline_and_random_walk

  subroutine test_spherical_and_midstep_release()
    type(run_config_t)    :: cfg
    type(mesh_t)          :: mesh
    type(forcing_frame_t) :: fa, fb
    type(particles_t)     :: p
    real(dp) :: dt_step

    ! 1. Spherical advection across 359.9 -> 0.1 deg east (Review Focus #3)
    call make_square_mesh(359.0_dp, 361.0_dp, 39.0_dp, 41.0_dp, 4, 4, 4, .true., .false., mesh)
    allocate(fa%zeta(mesh%m), fb%zeta(mesh%m), fa%u(mesh%n, mesh%kbm1), fb%u(mesh%n, mesh%kbm1))
    allocate(fa%v(mesh%n, mesh%kbm1), fb%v(mesh%n, mesh%kbm1))
    allocate(fa%omega(mesh%m, mesh%kb), fb%omega(mesh%m, mesh%kb))
    fa%t_mjd = 0.0_dp; fb%t_mjd = 1.0_dp
    fa%zeta = zero; fb%zeta = zero; fa%u = 5.0_dp; fb%u = 5.0_dp; fa%v = zero; fb%v = zero
    fa%omega = zero; fb%omega = zero

    cfg = run_config_t()
    cfg%start_mjd = 0.0_dp; cfg%duration_hours = 24.0_dp; cfg%dir_sign = 1.0_dp
    cfg%is_spherical = .true.; cfg%fixed_depth = .true.; cfg%vertical_vel_var = 'omega'

    call init_single_particle(p, 1, 359.95_dp, 40.0_dp, 0.0_dp, 0.0_dp)
    call activate_due_particles(cfg, mesh, fa, fb, 0.0_dp, 0.0_dp, p)
    call step_particles(cfg, mesh, fa, fb, 0.0_dp, 3600.0_dp, p) ! 5 m/s * 3600s = 18 km ~ 0.21 deg -> ~0.16 deg
    if (p%status(1) /= stat_active) error stop 'FAIL: spherical seam particle lost'
    if (p%xp(1) > 1.0_dp .or. p%xp(1) < 0.05_dp) then
      print *, 'spherical wrapped lon =', p%xp(1)
      error stop 'FAIL: spherical seam wrap wrong'
    end if
    call free_particles(p); call free_forcing_frame(fa); call free_forcing_frame(fb); call free_mesh(mesh)

    ! 2. Mid-step release partial sub-step (Review Focus #4)
    call make_square_mesh(0.0_dp, 1000.0_dp, 0.0_dp, 1000.0_dp, 4, 4, 4, .false., .false., mesh)
    allocate(fa%zeta(mesh%m), fb%zeta(mesh%m), fa%u(mesh%n, mesh%kbm1), fb%u(mesh%n, mesh%kbm1))
    allocate(fa%v(mesh%n, mesh%kbm1), fb%v(mesh%n, mesh%kbm1))
    allocate(fa%omega(mesh%m, mesh%kb), fb%omega(mesh%m, mesh%kb))
    allocate(fa%temp(mesh%m, mesh%kbm1), fb%temp(mesh%m, mesh%kbm1))
    fa%t_mjd = 0.0_dp; fb%t_mjd = 1.0_dp
    fa%zeta = zero; fb%zeta = zero; fa%u = 1.0_dp; fb%u = 1.0_dp; fa%v = zero; fb%v = zero
    fa%omega = zero; fb%omega = zero; fa%temp = 12.5_dp; fb%temp = 14.5_dp

    cfg = run_config_t()
    cfg%start_mjd = 0.0_dp; cfg%duration_hours = 1.0_dp; cfg%dir_sign = 1.0_dp
    cfg%fixed_depth = .true.; cfg%out_temp = .true.

    dt_step = 120.0_dp
    call init_single_particle(p, 2, 100.0_dp, 500.0_dp, 0.0_dp, 0.0_dp)
    p%release_mjd(1) = 0.0_dp
    p%release_mjd(2) = 60.0_dp / sec_per_day  ! releases halfway through the 120 s step!
    call activate_due_particles(cfg, mesh, fa, fb, 0.0_dp, 0.0_dp, p)
    call step_particles(cfg, mesh, fa, fb, 0.0_dp, dt_step, p)

    ! Particle 1 moves 120 m, particle 2 moves 60 m!
    if (abs(p%xp(1) - 220.0_dp) > 1.0e-8_dp .or. abs(p%xp(2) - 160.0_dp) > 1.0e-8_dp) then
      print *, 'midstep xp =', p%xp
      error stop 'FAIL: mid-step release partial advection wrong'
    end if
    ! Evaluate output fields at alpha = 0.5 -> temp = 13.5
    call evaluate_output_fields(cfg, mesh, fa, fb, 0.5_dp, p)
    if (abs(p%temp(1) - 13.5_dp) > 1.0e-8_dp) error stop 'FAIL: scalar temp interpolation'

    call free_particles(p); call free_forcing_frame(fa); call free_forcing_frame(fb); call free_mesh(mesh)
  end subroutine test_spherical_and_midstep_release

end program test_tracking
