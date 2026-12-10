module mod_tracking
  use mod_prec,      only: dp, zero, one_third, pi2, tpi, deg2rad, sec_per_day, &
                           stat_not_released, stat_active, stat_boundary_held, stat_out_of_domain
  use mod_config,    only: run_config_t
  use mod_mesh,      only: mesh_t, find_host_quick, find_host_robust, wrap_dlon
  use mod_forcing,   only: forcing_frame_t
  use mod_particles, only: particles_t, activate_single_particle
  implicit none
  private

  public :: init_rng
  public :: cubic_spline_natural
  public :: interp_elh_point
  public :: interp_vel_point
  public :: step_particles
  public :: evaluate_output_fields

  real(dp), parameter :: eps_depth = 1.0e-5_dp
  real(dp), parameter :: rel_tol   = 1.0e-7_dp

contains

  subroutine init_rng(seed)
    integer, intent(in) :: seed
    integer :: n, i
    integer, allocatable :: s(:)

    call random_seed(size=n)
    allocate(s(n))
    do i = 1, n
      s(i) = seed + 37 * (i - 1)
    end do
    call random_seed(put=s)
    deallocate(s)
  end subroutine init_rng

  subroutine rand_normal_pair(z1, z2)
    real(dp), intent(out) :: z1, z2
    real(dp) :: u1, u2, r

    do
      call random_number(u1)
      if (u1 > 1.0e-15_dp) exit
    end do
    call random_number(u2)
    r  = sqrt(-2.0_dp * log(u1))
    z1 = r * cos(pi2 * u2)
    z2 = r * sin(pi2 * u2)
  end subroutine rand_normal_pair

  pure subroutine cubic_spline_natural(x, y, n, y2)
    ! Natural cubic spline second derivatives y2(1:n) for strictly increasing x(1:n).
    ! Fixes the legacy Numerical Recipes typo (--sig*u(i-1) -> -sig*u(i-1)).
    integer,  intent(in)  :: n
    real(dp), intent(in)  :: x(n), y(n)
    real(dp), intent(out) :: y2(n)

    real(dp) :: u(n), sig, p
    integer  :: i, k

    y2 = zero
    u  = zero
    if (n <= 2) return

    y2(1) = zero
    u(1)  = zero
    do i = 2, n - 1
      sig   = (x(i) - x(i-1)) / (x(i+1) - x(i-1))
      p     = sig * y2(i-1) + 2.0_dp
      y2(i) = (sig - 1.0_dp) / p
      u(i)  = (y(i+1) - y(i)) / (x(i+1) - x(i)) - (y(i) - y(i-1)) / (x(i) - x(i-1))
      u(i)  = (6.0_dp * u(i) / (x(i+1) - x(i-1)) - sig * u(i-1)) / p
    end do
    y2(n) = zero
    do k = n - 1, 1, -1
      y2(k) = y2(k) * y2(k+1) + u(k)
    end do
  end subroutine cubic_spline_natural

  pure subroutine local_offset(mesh, host, xp, yp, x0c, y0c)
    type(mesh_t), intent(in)  :: mesh
    integer,      intent(in)  :: host
    real(dp),     intent(in)  :: xp, yp
    real(dp),     intent(out) :: x0c, y0c

    if (mesh%is_spherical) then
      x0c = wrap_dlon(xp - mesh%xc(host)) * tpi * cos(deg2rad * 0.5_dp * (yp + mesh%yc(host)))
      y0c = (yp - mesh%yc(host)) * tpi
    else
      x0c = xp - mesh%xc(host)
      y0c = yp - mesh%yc(host)
    end if
  end subroutine local_offset

  pure subroutine interp_elh_point(mesh, fa, fb, alpha, host, xp, yp, hp, ep)
    type(mesh_t),          intent(in)  :: mesh
    type(forcing_frame_t), intent(in)  :: fa, fb
    real(dp),              intent(in)  :: alpha
    integer,               intent(in)  :: host
    real(dp),              intent(in)  :: xp, yp
    real(dp),              intent(out) :: hp, ep

    integer  :: n1, n2, n3
    real(dp) :: x0c, y0c, h0, hx, hy, e0, ex, ey, el1, el2, el3, w1, w2

    n1 = mesh%nv(host, 1); n2 = mesh%nv(host, 2); n3 = mesh%nv(host, 3)
    call local_offset(mesh, host, xp, yp, x0c, y0c)

    h0 = mesh%aw0(host,1)*mesh%h(n1) + mesh%aw0(host,2)*mesh%h(n2) + mesh%aw0(host,3)*mesh%h(n3)
    hx = mesh%awx(host,1)*mesh%h(n1) + mesh%awx(host,2)*mesh%h(n2) + mesh%awx(host,3)*mesh%h(n3)
    hy = mesh%awy(host,1)*mesh%h(n1) + mesh%awy(host,2)*mesh%h(n2) + mesh%awy(host,3)*mesh%h(n3)
    hp = h0 + hx * x0c + hy * y0c

    w1 = 1.0_dp - alpha
    w2 = alpha
    el1 = w1 * fa%zeta(n1) + w2 * fb%zeta(n1)
    el2 = w1 * fa%zeta(n2) + w2 * fb%zeta(n2)
    el3 = w1 * fa%zeta(n3) + w2 * fb%zeta(n3)

    e0 = mesh%aw0(host,1)*el1 + mesh%aw0(host,2)*el2 + mesh%aw0(host,3)*el3
    ex = mesh%awx(host,1)*el1 + mesh%awx(host,2)*el2 + mesh%awx(host,3)*el3
    ey = mesh%awy(host,1)*el1 + mesh%awy(host,2)*el2 + mesh%awy(host,3)*el3
    ep = e0 + ex * x0c + ey * y0c
  end subroutine interp_elh_point

  pure subroutine sigma_bracket(zcol, nlev, zp, k1, k2, zf1, zf2)
    ! Bracket zp in descending sigma array zcol(1:nlev) (zcol(1) near 0, zcol(nlev) near -1).
    integer,  intent(in)  :: nlev
    real(dp), intent(in)  :: zcol(nlev), zp
    integer,  intent(out) :: k1, k2
    real(dp), intent(out) :: zf1, zf2

    integer  :: k
    real(dp) :: dz

    if (zp >= zcol(1) .or. nlev == 1) then
      k1 = 1; k2 = 1; zf1 = 1.0_dp; zf2 = zero
    else if (zp <= zcol(nlev)) then
      k1 = nlev; k2 = nlev; zf1 = 1.0_dp; zf2 = zero
    else
      k1 = 1; k2 = 2
      do k = 2, nlev
        k1 = k - 1
        k2 = k
        if (zcol(k) <= zp) exit
      end do
      dz = zcol(k1) - zcol(k2)
      if (abs(dz) > 1.0e-15_dp) then
        zf1 = (zp - zcol(k2)) / dz
        zf2 = (zcol(k1) - zp) / dz
      else
        zf1 = 0.5_dp; zf2 = 0.5_dp
      end if
    end if
  end subroutine sigma_bracket

  pure real(dp) function interp_cell_layer(mesh, fa_arr, fb_arr, alpha, host, k, x0c, y0c) result(val)
    type(mesh_t), intent(in) :: mesh
    real(dp),     intent(in) :: fa_arr(:,:), fb_arr(:,:)
    real(dp),     intent(in) :: alpha, x0c, y0c
    integer,      intent(in) :: host, k

    integer  :: e1, e2, e3
    real(dp) :: w1, w2, f0, f1, f2, f3, dfdx, dfdy

    w1 = 1.0_dp - alpha
    w2 = alpha
    f0 = w1 * fa_arr(host, k) + w2 * fb_arr(host, k)

    e1 = mesh%nbe(host, 1)
    e2 = mesh%nbe(host, 2)
    e3 = mesh%nbe(host, 3)

    if (mesh%isbce(host) == 0 .and. e1 > 0 .and. e2 > 0 .and. e3 > 0) then
      f1 = w1 * fa_arr(e1, k) + w2 * fb_arr(e1, k)
      f2 = w1 * fa_arr(e2, k) + w2 * fb_arr(e2, k)
      f3 = w1 * fa_arr(e3, k) + w2 * fb_arr(e3, k)
      dfdx = mesh%a1u(host,1)*f0 + mesh%a1u(host,2)*f1 + mesh%a1u(host,3)*f2 + mesh%a1u(host,4)*f3
      dfdy = mesh%a2u(host,1)*f0 + mesh%a2u(host,2)*f1 + mesh%a2u(host,3)*f2 + mesh%a2u(host,4)*f3
      val  = f0 + dfdx * x0c + dfdy * y0c
    else
      val = f0
    end if
  end function interp_cell_layer

  pure real(dp) function interp_node_layer(mesh, fa_arr, fb_arr, alpha, host, k, x0c, y0c) result(val)
    type(mesh_t), intent(in) :: mesh
    real(dp),     intent(in) :: fa_arr(:,:), fb_arr(:,:)
    real(dp),     intent(in) :: alpha, x0c, y0c
    integer,      intent(in) :: host, k

    integer  :: n1, n2, n3
    real(dp) :: w1, w2, f1, f2, f3, c0, cx, cy

    w1 = 1.0_dp - alpha
    w2 = alpha
    n1 = mesh%nv(host, 1); n2 = mesh%nv(host, 2); n3 = mesh%nv(host, 3)
    f1 = w1 * fa_arr(n1, k) + w2 * fb_arr(n1, k)
    f2 = w1 * fa_arr(n2, k) + w2 * fb_arr(n2, k)
    f3 = w1 * fa_arr(n3, k) + w2 * fb_arr(n3, k)
    c0 = mesh%aw0(host,1)*f1 + mesh%aw0(host,2)*f2 + mesh%aw0(host,3)*f3
    cx = mesh%awx(host,1)*f1 + mesh%awx(host,2)*f2 + mesh%awx(host,3)*f3
    cy = mesh%awy(host,1)*f1 + mesh%awy(host,2)*f2 + mesh%awy(host,3)*f3
    val = c0 + cx * x0c + cy * y0c
  end function interp_node_layer

  pure subroutine interp_vel_point(cfg, mesh, fa, fb, alpha, host, xp, yp, zp, up, vp, wp)
    type(run_config_t),    intent(in)  :: cfg
    type(mesh_t),          intent(in)  :: mesh
    type(forcing_frame_t), intent(in)  :: fa, fb
    real(dp),              intent(in)  :: alpha, xp, yp, zp
    integer,               intent(in)  :: host
    real(dp),              intent(out) :: up, vp, wp

    integer  :: k1, k2, kl1, kl2
    real(dp) :: x0c, y0c, zf1, zf2, zfl1, zfl2
    real(dp) :: u1, u2, v1, v2, w1, w2

    call local_offset(mesh, host, xp, yp, x0c, y0c)

    ! Horizontal u, v on siglay (zz1, 1:kbm1)
    call sigma_bracket(mesh%zz1(host, 1:mesh%kbm1), mesh%kbm1, zp, k1, k2, zf1, zf2)
    u1 = interp_cell_layer(mesh, fa%u, fb%u, alpha, host, k1, x0c, y0c)
    v1 = interp_cell_layer(mesh, fa%v, fb%v, alpha, host, k1, x0c, y0c)
    if (k2 == k1) then
      up = u1; vp = v1
    else
      u2 = interp_cell_layer(mesh, fa%u, fb%u, alpha, host, k2, x0c, y0c)
      v2 = interp_cell_layer(mesh, fa%v, fb%v, alpha, host, k2, x0c, y0c)
      up = u1 * zf1 + u2 * zf2
      vp = v1 * zf1 + v2 * zf2
    end if

    ! Vertical velocity
    select case (trim(cfg%vertical_vel_var))
    case ('omega')
      ! Nodal omega on siglev (z1, 1:kb)
      call sigma_bracket(mesh%z1(host, 1:mesh%kb), mesh%kb, zp, kl1, kl2, zfl1, zfl2)
      w1 = interp_node_layer(mesh, fa%omega, fb%omega, alpha, host, kl1, x0c, y0c)
      if (kl2 == kl1) then
        wp = w1
      else
        w2 = interp_node_layer(mesh, fa%omega, fb%omega, alpha, host, kl2, x0c, y0c)
        wp = w1 * zfl1 + w2 * zfl2
      end if
    case ('ww')
      ! Cell-centered Cartesian ww on siglay (zz1, 1:kbm1)
      w1 = interp_cell_layer(mesh, fa%ww, fb%ww, alpha, host, k1, x0c, y0c)
      if (k2 == k1) then
        wp = w1
      else
        w2 = interp_cell_layer(mesh, fa%ww, fb%ww, alpha, host, k2, x0c, y0c)
        wp = w1 * zf1 + w2 * zf2
      end if
    case default
      wp = zero
    end select
  end subroutine interp_vel_point

  pure logical function cell_is_wet(cfg, fa, fb, elem) result(wet)
    type(run_config_t),    intent(in) :: cfg
    type(forcing_frame_t), intent(in) :: fa, fb
    integer,               intent(in) :: elem

    if (.not. cfg%use_wet_cells) then
      wet = .true.
    else if (elem < 1) then
      wet = .false.
    else
      wet = (fa%wet_cells(elem) /= 0 .and. fb%wet_cells(elem) /= 0)
    end if
  end function cell_is_wet

  pure real(dp) function compute_alpha(t_mjd, ta, tb) result(alpha)
    real(dp), intent(in) :: t_mjd, ta, tb
    real(dp) :: denom

    denom = tb - ta
    if (abs(denom) <= 1.0e-15_dp) then
      alpha = zero
    else
      alpha = (t_mjd - ta) / denom
      alpha = min(max(alpha, zero), 1.0_dp)
    end if
  end function compute_alpha

  pure subroutine advance_horiz(x0, y0, u, v, dt_signed, is_spherical, x1, y1)
    real(dp), intent(in)  :: x0, y0, u, v, dt_signed
    logical,  intent(in)  :: is_spherical
    real(dp), intent(out) :: x1, y1

    if (is_spherical) then
      y1 = y0 + dt_signed * v / tpi
      if (y1 > 90.0_dp) then
        y1 = 180.0_dp - y1
      else if (y1 < -90.0_dp) then
        y1 = -180.0_dp - y1
      end if
      x1 = x0 + dt_signed * u / (tpi * cos(deg2rad * 0.5_dp * (y0 + y1)) + 1.0e-12_dp)
      x1 = modulo(x1, 360.0_dp)
    else
      x1 = x0 + dt_signed * u
      y1 = y0 + dt_signed * v
    end if
  end subroutine advance_horiz

  subroutine step_particles(cfg, mesh, fa, fb, t_cur_mjd, dt_step_sec, p)
    type(run_config_t),    intent(in)    :: cfg
    type(mesh_t),          intent(in)    :: mesh
    type(forcing_frame_t), intent(in)    :: fa, fb
    real(dp),              intent(in)    :: t_cur_mjd, dt_step_sec
    type(particles_t),     intent(inout) :: p

    real(dp), parameter :: a_rk(4) = [0.0_dp, 0.5_dp, 0.5_dp, 1.0_dp]
    real(dp), parameter :: b_rk(4) = [1.0_dp/6.0_dp, 1.0_dp/3.0_dp, 1.0_dp/3.0_dp, 1.0_dp/6.0_dp]
    real(dp), parameter :: c_rk(4) = [0.0_dp, 0.5_dp, 0.5_dp, 1.0_dp]

    integer  :: ip, ns, host_old, host_s, host_new
    logical  :: found, in_midstep, use_cart_w
    real(dp) :: t_next_mjd, t_p_start, dt_p, dt_signed, t_stage, alpha_s, alpha_end
    real(dp) :: xp0, yp0, zp0, zpt0, xs, ys, zs_sig, zs_cart
    real(dp) :: xt, yt, zt_sig, zt_cart, hp_s, ep_s, up_s, vp_s, wp_s, tot_d
    real(dp) :: chix(0:4), chiy(0:4), chiz(0:4)

    t_next_mjd = t_cur_mjd + cfg%dir_sign * dt_step_sec / sec_per_day
    alpha_end  = compute_alpha(t_next_mjd, fa%t_mjd, fb%t_mjd)
    use_cart_w = (.not. cfg%fixed_depth) .and. (trim(cfg%vertical_vel_var) == 'ww')

    do ip = 1, p%npts
      if (p%status(ip) == stat_out_of_domain) cycle

      ! Handle not-yet-released particles (including mid-step release partial advection)
      if (p%status(ip) == stat_not_released) then
        if (cfg%dir_sign > zero) then
          in_midstep = (p%release_mjd(ip) > t_cur_mjd - rel_tol .and. &
                        p%release_mjd(ip) <= t_next_mjd + rel_tol)
        else
          in_midstep = (p%release_mjd(ip) < t_cur_mjd + rel_tol .and. &
                        p%release_mjd(ip) >= t_next_mjd - rel_tol)
        end if
        if (.not. in_midstep) cycle

        t_p_start = p%release_mjd(ip)
        alpha_s   = compute_alpha(t_p_start, fa%t_mjd, fb%t_mjd)
        call activate_single_particle(cfg, mesh, fa, fb, alpha_s, ip, p)
        if (p%status(ip) /= stat_active) cycle

        dt_p = abs(t_next_mjd - t_p_start) * sec_per_day
        if (dt_p <= 1.0e-9_dp) cycle
      else
        t_p_start = t_cur_mjd
        dt_p      = dt_step_sec
      end if

      host_old = p%host(ip)
      if (host_old < 1 .or. host_old > mesh%n) then
        p%status(ip) = stat_out_of_domain
        cycle
      end if

      ! If current host cell is dry during [t_a, t_b], hold particle until re-wetted
      if (.not. cell_is_wet(cfg, fa, fb, host_old)) then
        p%status(ip) = stat_boundary_held
        call interp_elh_point(mesh, fa, fb, alpha_end, host_old, p%xp(ip), p%yp(ip), p%hp(ip), p%ep(ip))
        cycle
      end if

      xp0  = p%xp(ip)
      yp0  = p%yp(ip)
      zp0  = p%zp(ip)
      zpt0 = p%zpt(ip)
      dt_signed = cfg%dir_sign * dt_p

      chix = zero; chiy = zero; chiz = zero

      ! 4-stage Runge-Kutta integration
      do ns = 1, 4
        call advance_horiz(xp0, yp0, chix(ns-1), chiy(ns-1), a_rk(ns) * dt_signed, mesh%is_spherical, xs, ys)

        t_stage = t_p_start + c_rk(ns) * dt_signed / sec_per_day
        alpha_s = compute_alpha(t_stage, fa%t_mjd, fb%t_mjd)

        host_s = host_old
        call find_host_quick(mesh, xs, ys, host_s, found)
        if (.not. found) call find_host_robust(mesh, xs, ys, host_s, found)

        if (.not. found .or. .not. cell_is_wet(cfg, fa, fb, host_s)) then
          chix(ns) = zero; chiy(ns) = zero; chiz(ns) = zero
          cycle
        end if

        call interp_elh_point(mesh, fa, fb, alpha_s, host_s, xs, ys, hp_s, ep_s)
        tot_d = hp_s + ep_s

        if (use_cart_w) then
          zs_cart = zpt0 + a_rk(ns) * dt_signed * chiz(ns-1)
          if (tot_d > eps_depth) then
            zs_sig = (zs_cart - ep_s) / tot_d
          else
            zs_sig = zp0
          end if
        else
          zs_sig = zp0 + a_rk(ns) * dt_signed * chiz(ns-1)
        end if
        zs_sig = max(zs_sig, -(2.0_dp + zs_sig))
        zs_sig = min(zs_sig, zero)

        call interp_vel_point(cfg, mesh, fa, fb, alpha_s, host_s, xs, ys, zs_sig, up_s, vp_s, wp_s)

        chix(ns) = up_s
        chiy(ns) = vp_s
        if (cfg%fixed_depth) then
          chiz(ns) = zero
        else if (use_cart_w) then
          chiz(ns) = wp_s
        else if (tot_d > eps_depth) then
          chiz(ns) = wp_s / tot_d
        else
          chiz(ns) = zero
        end if
      end do

      ! Combine RK4 stages
      xt = xp0; yt = yp0
      do ns = 1, 4
        call advance_horiz(xt, yt, chix(ns), chiy(ns), b_rk(ns) * dt_signed, mesh%is_spherical, xs, ys)
        xt = xs; yt = ys
      end do

      ! Validate candidate horizontal location
      host_new = host_old
      call find_host_quick(mesh, xt, yt, host_new, found)
      if (.not. found) call find_host_robust(mesh, xt, yt, host_new, found)

      if (found .and. cell_is_wet(cfg, fa, fb, host_new)) then
        p%xp(ip)   = xt
        p%yp(ip)   = yt
        p%host(ip) = host_new
        p%status(ip) = stat_active

        call interp_elh_point(mesh, fa, fb, alpha_end, host_new, xt, yt, p%hp(ip), p%ep(ip))
        tot_d = p%hp(ip) + p%ep(ip)

        if (cfg%fixed_depth) then
          if (tot_d > eps_depth) then
            p%zp(ip) = max(-p%z_pin(ip) / tot_d, -1.0_dp)
            p%zp(ip) = min(p%zp(ip), zero)
          else
            p%zp(ip) = zero
          end if
          p%zpt(ip) = p%zp(ip) * tot_d + p%ep(ip)
        else if (use_cart_w) then
          zt_cart = zpt0 + dt_signed * sum(b_rk * chiz(1:4))
          if (tot_d > eps_depth) then
            zt_sig = (zt_cart - p%ep(ip)) / tot_d
          else
            zt_sig = zp0
          end if
          zt_sig = max(zt_sig, -(2.0_dp + zt_sig))
          zt_sig = min(zt_sig, zero)
          p%zp(ip)  = zt_sig
          p%zpt(ip) = zt_sig * tot_d + p%ep(ip)
        else
          zt_sig = zp0 + dt_signed * sum(b_rk * chiz(1:4))
          zt_sig = max(zt_sig, -(2.0_dp + zt_sig))
          zt_sig = min(zt_sig, zero)
          p%zp(ip)  = zt_sig
          p%zpt(ip) = zt_sig * tot_d + p%ep(ip)
        end if

      else if (.not. found .and. mesh%isbce(host_old) == 2) then
        ! Particle exited through an open boundary
        p%status(ip) = stat_out_of_domain
        cycle
      else
        ! Hit solid boundary or dry cell: roll back (xp, yp, zp) to start-of-step valid position
        p%xp(ip)     = xp0
        p%yp(ip)     = yp0
        p%zp(ip)     = zp0
        p%host(ip)   = host_old
        p%status(ip) = stat_boundary_held
        call interp_elh_point(mesh, fa, fb, alpha_end, host_old, xp0, yp0, p%hp(ip), p%ep(ip))
        tot_d = p%hp(ip) + p%ep(ip)
        if (cfg%fixed_depth .and. tot_d > eps_depth) then
          p%zp(ip) = min(max(-p%z_pin(ip) / tot_d, -1.0_dp), zero)
        end if
        p%zpt(ip) = p%zp(ip) * tot_d + p%ep(ip)
      end if

      ! Apply random walk (if active and rw_mode > 0)
      if (cfg%rw_mode > 0 .and. p%status(ip) == stat_active) then
        call apply_random_walk_particle(cfg, mesh, fa, fb, alpha_end, dt_p, ip, p)
      end if
    end do
  end subroutine step_particles

  subroutine apply_random_walk_particle(cfg, mesh, fa, fb, alpha, dt_p, ip, p)
    type(run_config_t),    intent(in)    :: cfg
    type(mesh_t),          intent(in)    :: mesh
    type(forcing_frame_t), intent(in)    :: fa, fb
    real(dp),              intent(in)    :: alpha, dt_p
    integer,               intent(in)    :: ip
    type(particles_t),     intent(inout) :: p

    integer  :: n_rw, it, host_old, host_new
    logical  :: found
    real(dp) :: dt_rw, g1, g2, dx_m, dy_m, xt, yt, tot_d
    real(dp) :: kh_val, dkh_dz, u_rand, r_unif, wdiff, z_new

    n_rw  = max(1, nint(dt_p / cfg%dtrw_sec))
    dt_rw = dt_p / real(n_rw, dp)

    do it = 1, n_rw
      if (p%status(ip) /= stat_active) exit

      ! Horizontal random walk (rw_mode = 1 or 3)
      if (cfg%rw_mode == 1 .or. cfg%rw_mode == 3) then
        call rand_normal_pair(g1, g2)
        dx_m = g1 * sqrt(2.0_dp * cfg%dhor * dt_rw)
        dy_m = g2 * sqrt(2.0_dp * cfg%dhor * dt_rw)
        call advance_horiz(p%xp(ip), p%yp(ip), dx_m, dy_m, 1.0_dp, mesh%is_spherical, xt, yt)

        host_old = p%host(ip)
        host_new = host_old
        call find_host_quick(mesh, xt, yt, host_new, found)
        if (.not. found) call find_host_robust(mesh, xt, yt, host_new, found)

        if (found .and. cell_is_wet(cfg, fa, fb, host_new)) then
          p%xp(ip)   = xt
          p%yp(ip)   = yt
          p%host(ip) = host_new
          call interp_elh_point(mesh, fa, fb, alpha, host_new, xt, yt, p%hp(ip), p%ep(ip))
        else if (.not. found .and. mesh%isbce(host_old) == 2) then
          p%status(ip) = stat_out_of_domain
          exit
        end if
      end if

      ! Vertical random walk (rw_mode = 2 or 3, Visser 1997 + Ross & Sharples 2004)
      if (cfg%rw_mode == 2 .or. cfg%rw_mode == 3) then
        tot_d = p%hp(ip) + p%ep(ip)
        if (tot_d <= eps_depth) cycle

        call interp_kh_visser(mesh, fa, fb, alpha, p%host(ip), p%xp(ip), p%yp(ip), &
                              p%zp(ip), tot_d, dt_rw, kh_val, dkh_dz)
        if (kh_val < zero) then
          kh_val = zero
          dkh_dz = zero
        end if

        call random_number(u_rand)
        r_unif = 2.0_dp * u_rand - 1.0_dp ! Uniform [-1, 1], variance = 1/3
        wdiff  = dkh_dz * dt_rw + r_unif * sqrt((2.0_dp / one_third) * kh_val * dt_rw)
        z_new  = p%zp(ip) + wdiff / tot_d

        ! Reflective boundary conditions strictly on domain crossings (preserves well-mixed condition)
        if (z_new > zero) then
          z_new = -z_new
        else if (z_new < -1.0_dp) then
          z_new = -2.0_dp - z_new
        end if
        p%zp(ip)  = min(max(z_new, -1.0_dp), zero)
        p%zpt(ip) = p%zp(ip) * tot_d + p%ep(ip)
      end if
    end do

    ! Update zpt after horizontal-only RW
    if (cfg%rw_mode == 1 .and. p%status(ip) == stat_active) then
      tot_d = p%hp(ip) + p%ep(ip)
      if (cfg%fixed_depth .and. tot_d > eps_depth) then
        p%zp(ip) = min(max(-p%z_pin(ip) / tot_d, -1.0_dp), zero)
      end if
      p%zpt(ip) = p%zp(ip) * tot_d + p%ep(ip)
    end if
  end subroutine apply_random_walk_particle

  subroutine interp_kh_visser(mesh, fa, fb, alpha, host, xp, yp, zp, tot_d, dt_rw, kh_out, dkh_dz_out)
    ! Per-active-host-element 3-node cubic spline interpolation of Kh and dKh/dz.
    ! Avoids O(N) full-mesh spline sweep and fixes legacy node/element bounds crash.
    type(mesh_t),          intent(in)  :: mesh
    type(forcing_frame_t), intent(in)  :: fa, fb
    real(dp),              intent(in)  :: alpha, xp, yp, zp, tot_d, dt_rw
    integer,               intent(in)  :: host
    real(dp),              intent(out) :: kh_out, dkh_dz_out

    real(dp), parameter :: ac = 1.0_dp / 6.0_dp
    integer  :: kb, k, j, nid, nodes(3), klo, khi
    real(dp) :: x0c, y0c, w1, w2, z_asc(mesh%kb), kh_raw(mesh%kb), kh_sm(mesh%kb), y2_asc(mesh%kb)
    real(dp) :: kh_node(3, mesh%kb), y2_node(3, mesh%kb)
    real(dp) :: z_node_asc(3, mesh%kb), zp_half
    real(dp) :: dkh_n(3), kh_n(3), hk, ak, bk, c0, cx, cy

    kb = mesh%kb
    w1 = 1.0_dp - alpha
    w2 = alpha
    nodes = mesh%nv(host, 1:3)
    call local_offset(mesh, host, xp, yp, x0c, y0c)

    ! Build smoothed vertical profile & natural cubic spline at each of the 3 host nodes
    do j = 1, 3
      nid = nodes(j)
      do k = 1, kb
        kh_raw(k) = w1 * fa%kh(nid, k) + w2 * fb%kh(nid, k)
      end do
      ! 3-point [1/6, 2/3, 1/6] filter on interior levels (Ross & Sharples 2004)
      kh_sm(1)  = kh_raw(1)
      kh_sm(kb) = kh_raw(kb)
      do k = 2, kb - 1
        kh_sm(k) = ac * kh_raw(k-1) + (1.0_dp - 2.0_dp * ac) * kh_raw(k) + ac * kh_raw(k+1)
      end do
      ! Reverse to ascending sigma [-1 .. 0] for cubic_spline_natural
      do k = 1, kb
        z_asc(k)        = mesh%z(nid, kb - k + 1)
        kh_node(j, k)   = kh_sm(kb - k + 1)
        z_node_asc(j,k) = z_asc(k)
      end do
      call cubic_spline_natural(z_asc, kh_node(j, :), kb, y2_asc)
      y2_node(j, :) = y2_asc
    end do

    ! 1. Evaluate dKh/dsigma at zp for each node, then horizontally interpolate
    do j = 1, 3
      call bracket_asc(z_node_asc(j, :), kb, zp, klo, khi)
      hk = z_node_asc(j, khi) - z_node_asc(j, klo)
      if (hk > 1.0e-15_dp) then
        ak = (z_node_asc(j, khi) - zp) / hk
        bk = (zp - z_node_asc(j, klo)) / hk
        dkh_n(j) = (kh_node(j, khi) - kh_node(j, klo)) / hk + &
                   ((-3.0_dp*ak*ak + 1.0_dp)*y2_node(j, klo) + (3.0_dp*bk*bk - 1.0_dp)*y2_node(j, khi)) * hk / 6.0_dp
      else
        dkh_n(j) = zero
      end if
    end do
    c0 = mesh%aw0(host,1)*dkh_n(1) + mesh%aw0(host,2)*dkh_n(2) + mesh%aw0(host,3)*dkh_n(3)
    cx = mesh%awx(host,1)*dkh_n(1) + mesh%awx(host,2)*dkh_n(2) + mesh%awx(host,3)*dkh_n(3)
    cy = mesh%awy(host,1)*dkh_n(1) + mesh%awy(host,2)*dkh_n(2) + mesh%awy(host,3)*dkh_n(3)
    dkh_dz_out = (c0 + cx * x0c + cy * y0c) / tot_d

    ! 2. Evaluate Kh at Visser half-step position zp + 0.5 * dKh/dz * dt_rw / tot_d
    zp_half = min(max(zp + 0.5_dp * dkh_dz_out * dt_rw / tot_d, -1.0_dp), zero)
    do j = 1, 3
      call bracket_asc(z_node_asc(j, :), kb, zp_half, klo, khi)
      hk = z_node_asc(j, khi) - z_node_asc(j, klo)
      if (hk > 1.0e-15_dp) then
        ak = (z_node_asc(j, khi) - zp_half) / hk
        bk = (zp_half - z_node_asc(j, klo)) / hk
        kh_n(j) = ak * kh_node(j, klo) + bk * kh_node(j, khi) + &
                  ((ak**3 - ak)*y2_node(j, klo) + (bk**3 - bk)*y2_node(j, khi)) * (hk*hk) / 6.0_dp
      else
        kh_n(j) = kh_node(j, klo)
      end if
    end do
    c0 = mesh%aw0(host,1)*kh_n(1) + mesh%aw0(host,2)*kh_n(2) + mesh%aw0(host,3)*kh_n(3)
    cx = mesh%awx(host,1)*kh_n(1) + mesh%awx(host,2)*kh_n(2) + mesh%awx(host,3)*kh_n(3)
    cy = mesh%awy(host,1)*kh_n(1) + mesh%awy(host,2)*kh_n(2) + mesh%awy(host,3)*kh_n(3)
    kh_out = c0 + cx * x0c + cy * y0c
  end subroutine interp_kh_visser

  pure subroutine bracket_asc(x, n, val, klo, khi)
    integer,  intent(in)  :: n
    real(dp), intent(in)  :: x(n), val
    integer,  intent(out) :: klo, khi
    integer :: mid

    if (val <= x(1)) then
      klo = 1; khi = min(2, n); return
    else if (val >= x(n)) then
      klo = max(1, n - 1); khi = n; return
    end if
    klo = 1; khi = n
    do while (khi - klo > 1)
      mid = (klo + khi) / 2
      if (x(mid) > val) then
        khi = mid
      else
        klo = mid
      end if
    end do
  end subroutine bracket_asc

  subroutine evaluate_output_fields(cfg, mesh, fa, fb, alpha, p)
    type(run_config_t),    intent(in)    :: cfg
    type(mesh_t),          intent(in)    :: mesh
    type(forcing_frame_t), intent(in)    :: fa, fb
    real(dp),              intent(in)    :: alpha
    type(particles_t),     intent(inout) :: p

    integer  :: ip, host, k1, k2
    real(dp) :: x0c, y0c, zf1, zf2, v1, v2

    do ip = 1, p%npts
      if (p%status(ip) /= stat_active .and. p%status(ip) /= stat_boundary_held) cycle
      host = p%host(ip)
      if (host < 1 .or. host > mesh%n) cycle

      call interp_elh_point(mesh, fa, fb, alpha, host, p%xp(ip), p%yp(ip), p%hp(ip), p%ep(ip))
      call interp_vel_point(cfg, mesh, fa, fb, alpha, host, p%xp(ip), p%yp(ip), p%zp(ip), &
                            p%up(ip), p%vp(ip), p%wp(ip))

      call local_offset(mesh, host, p%xp(ip), p%yp(ip), x0c, y0c)

      if (cfg%out_temp .or. cfg%out_salinity) then
        call sigma_bracket(mesh%zz1(host, 1:mesh%kbm1), mesh%kbm1, p%zp(ip), k1, k2, zf1, zf2)
        if (cfg%out_temp) then
          v1 = interp_node_layer(mesh, fa%temp, fb%temp, alpha, host, k1, x0c, y0c)
          if (k2 == k1) then
            p%temp(ip) = v1
          else
            v2 = interp_node_layer(mesh, fa%temp, fb%temp, alpha, host, k2, x0c, y0c)
            p%temp(ip) = v1 * zf1 + v2 * zf2
          end if
        end if
        if (cfg%out_salinity) then
          v1 = interp_node_layer(mesh, fa%salinity, fb%salinity, alpha, host, k1, x0c, y0c)
          if (k2 == k1) then
            p%sal(ip) = v1
          else
            v2 = interp_node_layer(mesh, fa%salinity, fb%salinity, alpha, host, k2, x0c, y0c)
            p%sal(ip) = v1 * zf1 + v2 * zf2
          end if
        end if
      end if
    end do
  end subroutine evaluate_output_fields

end module mod_tracking
