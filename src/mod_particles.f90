module mod_particles
  use mod_prec,    only: dp, zero, tpi, deg2rad, &
                         stat_not_released, stat_active, stat_boundary_held, stat_out_of_domain
  use mod_config,  only: run_config_t
  use mod_mesh,    only: mesh_t, find_host_robust, wrap_dlon
  use mod_forcing, only: forcing_frame_t
  implicit none
  private

  public :: particles_t
  public :: load_particles
  public :: activate_due_particles
  public :: activate_single_particle
  public :: free_particles

  real(dp), parameter :: rel_tol_days = 1.0e-7_dp

  type :: particles_t
    integer :: npts = 0
    integer,  allocatable :: label(:)
    real(dp), allocatable :: release_mjd(:)
    real(dp), allocatable :: x_init(:), y_init(:), z_in(:)

    integer,  allocatable :: status(:)
    integer,  allocatable :: host(:)
    real(dp), allocatable :: xp(:), yp(:), zp(:), zpt(:), z_pin(:)
    real(dp), allocatable :: hp(:), ep(:)
    real(dp), allocatable :: up(:), vp(:), wp(:)
    real(dp), allocatable :: temp(:), sal(:)
  end type particles_t

contains

  pure integer function count_tokens(line) result(ntok)
    character(len=*), intent(in) :: line
    integer :: i, n
    logical :: in_tok
    character(len=1) :: ch

    ntok   = 0
    in_tok = .false.
    n      = len_trim(line)
    do i = 1, n
      ch = line(i:i)
      if (ch == '!' .or. ch == '#') exit
      if (ch == ' ' .or. ch == achar(9) .or. ch == ',') then
        in_tok = .false.
      else
        if (.not. in_tok) then
          ntok   = ntok + 1
          in_tok = .true.
        end if
      end if
    end do
  end function count_tokens

  subroutine read_next_data_line(u, line, ios)
    integer,          intent(in)  :: u
    character(len=*), intent(out) :: line
    integer,          intent(out) :: ios
    character(len=512) :: trimmed

    do
      read(u, '(A)', iostat=ios) line
      if (ios /= 0) return
      trimmed = adjustl(line)
      if (len_trim(trimmed) == 0) cycle
      if (trimmed(1:1) == '#' .or. trimmed(1:1) == '!') cycle
      line = trimmed
      return
    end do
  end subroutine read_next_data_line

  subroutine load_particles(cfg, mesh, p, ierr, errmsg)
    type(run_config_t), intent(in)  :: cfg
    type(mesh_t),       intent(in)  :: mesh
    type(particles_t),  intent(out) :: p
    integer,            intent(out) :: ierr
    character(len=*),   intent(out) :: errmsg

    logical :: fexist, use_batch
    integer :: u, ios, n_base, i, k, ntok, n_total, idx, n_in_win, nbatch
    integer,  allocatable :: b_label(:)
    real(dp), allocatable :: b_x(:), b_y(:), b_z(:), b_rel(:)
    real(dp) :: t_req_min, t_req_max, t_end_mjd, t_lim, dt_rel_days, t_rel
    character(len=512) :: line

    ierr   = 0
    errmsg = ''

    inquire(file=trim(cfg%particle_file), exist=fexist)
    if (.not. fexist) then
      ierr = 200; errmsg = 'Particle file does not exist: ' // trim(cfg%particle_file); return
    end if

    open(newunit=u, file=trim(cfg%particle_file), status='old', action='read', iostat=ios)
    if (ios /= 0) then
      ierr = 201; errmsg = 'Failed to open particle file: ' // trim(cfg%particle_file); return
    end if

    call read_next_data_line(u, line, ios)
    if (ios /= 0) then
      close(u); ierr = 202; errmsg = 'Particle file is empty'; return
    end if
    read(line, *, iostat=ios) n_base
    if (ios /= 0 .or. n_base < 1) then
      close(u); ierr = 203; errmsg = 'Invalid particle count on first data line'; return
    end if

    allocate(b_label(n_base), b_x(n_base), b_y(n_base), b_z(n_base), b_rel(n_base))
    do i = 1, n_base
      call read_next_data_line(u, line, ios)
      if (ios /= 0) then
        close(u); deallocate(b_label, b_x, b_y, b_z, b_rel)
        ierr = 204; errmsg = 'Unexpected EOF reading particle rows'; return
      end if
      ntok = count_tokens(line)
      if (ntok >= 5) then
        read(line, *, iostat=ios) b_label(i), b_x(i), b_y(i), b_z(i), b_rel(i)
      else if (ntok == 4) then
        read(line, *, iostat=ios) b_label(i), b_x(i), b_y(i), b_z(i)
        b_rel(i) = cfg%start_mjd
      else
        ios = 1
      end if
      if (ios /= 0) then
        close(u); deallocate(b_label, b_x, b_y, b_z, b_rel)
        ierr = 205; errmsg = 'Malformed particle row (expected 4 or 5 columns): ' // trim(line); return
      end if
    end do
    close(u)

    if (cfg%dir_sign > zero) then
      t_req_min = cfg%start_mjd
      t_req_max = cfg%start_mjd + cfg%duration_hours / 24.0_dp
      t_end_mjd = t_req_max
    else
      t_req_min = cfg%start_mjd - cfg%duration_hours / 24.0_dp
      t_req_max = cfg%start_mjd
      t_end_mjd = t_req_min
    end if

    use_batch = (cfg%release_interval_hours > zero)
    if (use_batch) then
      dt_rel_days = cfg%release_interval_hours / 24.0_dp
      if (cfg%release_end_mjd > -9000.0_dp) then
        t_lim = cfg%release_end_mjd
      else
        t_lim = t_end_mjd
      end if
      ! Count batches
      n_total = 0
      k = 0
      do
        t_rel = cfg%start_mjd + cfg%dir_sign * real(k, dp) * dt_rel_days
        if (cfg%dir_sign > zero .and. t_rel > min(t_lim, t_req_max) + rel_tol_days) exit
        if (cfg%dir_sign < zero .and. t_rel < max(t_lim, t_req_min) - rel_tol_days) exit
        n_total = n_total + n_base
        k = k + 1
      end do
      nbatch = k
    else
      n_total = n_base
      nbatch  = 1
    end if

    if (n_total < 1) then
      deallocate(b_label, b_x, b_y, b_z, b_rel)
      ierr = 206; errmsg = 'Periodic release produced zero particles within simulation window'; return
    end if

    p%npts = n_total
    allocate(p%label(n_total), p%release_mjd(n_total))
    allocate(p%x_init(n_total), p%y_init(n_total), p%z_in(n_total))
    allocate(p%status(n_total), p%host(n_total))
    allocate(p%xp(n_total), p%yp(n_total), p%zp(n_total), p%zpt(n_total), p%z_pin(n_total))
    allocate(p%hp(n_total), p%ep(n_total), p%up(n_total), p%vp(n_total), p%wp(n_total))
    allocate(p%temp(n_total), p%sal(n_total))

    p%status = stat_not_released
    p%host   = 0
    p%xp = zero; p%yp = zero; p%zp = zero; p%zpt = zero; p%z_pin = zero
    p%hp = zero; p%ep = zero; p%up = zero; p%vp = zero; p%wp = zero
    p%temp = zero; p%sal = zero

    idx = 0
    do k = 0, nbatch - 1
      do i = 1, n_base
        idx = idx + 1
        if (use_batch) then
          p%label(idx)       = idx
          p%release_mjd(idx) = b_rel(i) + cfg%dir_sign * real(k, dp) * (cfg%release_interval_hours / 24.0_dp)
        else
          p%label(idx)       = b_label(i)
          p%release_mjd(idx) = b_rel(i)
        end if
        p%x_init(idx) = b_x(i)
        p%y_init(idx) = b_y(i)
        p%z_in(idx)   = b_z(i)

        if (mesh%is_spherical) then
          p%xp(idx) = modulo(b_x(i), 360.0_dp)
          p%yp(idx) = b_y(i)
        else
          p%xp(idx) = b_x(i) - mesh%vxmin
          p%yp(idx) = b_y(i) - mesh%vymin
        end if
      end do
    end do
    deallocate(b_label, b_x, b_y, b_z, b_rel)

    ! Validate that at least one particle releases inside the simulation window
    n_in_win = 0
    do i = 1, p%npts
      if (p%release_mjd(i) >= t_req_min - rel_tol_days .and. &
          p%release_mjd(i) <= t_req_max + rel_tol_days) then
        n_in_win = n_in_win + 1
      end if
    end do
    if (n_in_win == 0) then
      call free_particles(p)
      ierr = 207
      errmsg = 'No particles have release_mjd within the simulation time window'
      return
    end if
  end subroutine load_particles

  subroutine activate_single_particle(cfg, mesh, fa, fb, alpha, idx, p)
    type(run_config_t),    intent(in)    :: cfg
    type(mesh_t),          intent(in)    :: mesh
    type(forcing_frame_t), intent(in)    :: fa, fb
    real(dp),              intent(in)    :: alpha
    integer,               intent(in)    :: idx
    type(particles_t),     intent(inout) :: p

    integer  :: host, n1, n2, n3
    logical  :: found, is_dry
    real(dp) :: x0c, y0c, h0, hx, hy, e0, ex, ey, el1, el2, el3, total_d

    host = 0
    call find_host_robust(mesh, p%xp(idx), p%yp(idx), host, found)
    if (.not. found) then
      p%host(idx)   = 0
      p%status(idx) = stat_out_of_domain
      return
    end if

    p%host(idx) = host
    n1 = mesh%nv(host, 1); n2 = mesh%nv(host, 2); n3 = mesh%nv(host, 3)

    if (mesh%is_spherical) then
      x0c = wrap_dlon(p%xp(idx) - mesh%xc(host)) * tpi * cos(deg2rad * 0.5_dp * (p%yp(idx) + mesh%yc(host)))
      y0c = (p%yp(idx) - mesh%yc(host)) * tpi
    else
      x0c = p%xp(idx) - mesh%xc(host)
      y0c = p%yp(idx) - mesh%yc(host)
    end if

    h0 = mesh%aw0(host,1)*mesh%h(n1) + mesh%aw0(host,2)*mesh%h(n2) + mesh%aw0(host,3)*mesh%h(n3)
    hx = mesh%awx(host,1)*mesh%h(n1) + mesh%awx(host,2)*mesh%h(n2) + mesh%awx(host,3)*mesh%h(n3)
    hy = mesh%awy(host,1)*mesh%h(n1) + mesh%awy(host,2)*mesh%h(n2) + mesh%awy(host,3)*mesh%h(n3)
    p%hp(idx) = h0 + hx*x0c + hy*y0c

    el1 = (1.0_dp - alpha)*fa%zeta(n1) + alpha*fb%zeta(n1)
    el2 = (1.0_dp - alpha)*fa%zeta(n2) + alpha*fb%zeta(n2)
    el3 = (1.0_dp - alpha)*fa%zeta(n3) + alpha*fb%zeta(n3)
    e0 = mesh%aw0(host,1)*el1 + mesh%aw0(host,2)*el2 + mesh%aw0(host,3)*el3
    ex = mesh%awx(host,1)*el1 + mesh%awx(host,2)*el2 + mesh%awx(host,3)*el3
    ey = mesh%awy(host,1)*el1 + mesh%awy(host,2)*el2 + mesh%awy(host,3)*el3
    p%ep(idx) = e0 + ex*x0c + ey*y0c

    total_d = max(p%hp(idx) + p%ep(idx), 1.0e-5_dp)

    if (cfg%input_sigma) then
      p%zp(idx)  = min(max(p%z_in(idx), -1.0_dp), zero)
      p%zpt(idx) = p%zp(idx) * total_d + p%ep(idx)
      if (cfg%fixed_depth) then
        p%z_pin(idx) = -p%zp(idx) * total_d
      else
        p%z_pin(idx) = zero
      end if
    else
      p%z_pin(idx) = p%z_in(idx)
      p%zpt(idx)   = p%ep(idx) - p%z_in(idx)
      p%zp(idx)    = min(max((p%zpt(idx) - p%ep(idx)) / total_d, -1.0_dp), zero)
      p%zpt(idx)   = p%zp(idx) * total_d + p%ep(idx)
    end if

    is_dry = .false.
    if (cfg%use_wet_cells) then
      if (fa%wet_cells(host) == 0 .or. fb%wet_cells(host) == 0) is_dry = .true.
    end if

    if (is_dry) then
      p%status(idx) = stat_boundary_held
    else
      p%status(idx) = stat_active
    end if
  end subroutine activate_single_particle

  subroutine activate_due_particles(cfg, mesh, fa, fb, alpha, t_now_mjd, p)
    type(run_config_t),    intent(in)    :: cfg
    type(mesh_t),          intent(in)    :: mesh
    type(forcing_frame_t), intent(in)    :: fa, fb
    real(dp),              intent(in)    :: alpha
    real(dp),              intent(in)    :: t_now_mjd
    type(particles_t),     intent(inout) :: p

    integer  :: i
    real(dp) :: t_req_min, t_req_max
    logical  :: is_due

    if (cfg%dir_sign > zero) then
      t_req_min = cfg%start_mjd
      t_req_max = cfg%start_mjd + cfg%duration_hours / 24.0_dp
    else
      t_req_min = cfg%start_mjd - cfg%duration_hours / 24.0_dp
      t_req_max = cfg%start_mjd
    end if

    do i = 1, p%npts
      if (p%status(i) /= stat_not_released) cycle
      if (p%release_mjd(i) < t_req_min - rel_tol_days .or. &
          p%release_mjd(i) > t_req_max + rel_tol_days) cycle

      if (cfg%dir_sign > zero) then
        is_due = (t_now_mjd >= p%release_mjd(i) - rel_tol_days)
      else
        is_due = (t_now_mjd <= p%release_mjd(i) + rel_tol_days)
      end if

      if (is_due) then
        call activate_single_particle(cfg, mesh, fa, fb, alpha, i, p)
      end if
    end do
  end subroutine activate_due_particles

  subroutine free_particles(p)
    type(particles_t), intent(inout) :: p

    if (allocated(p%label))       deallocate(p%label)
    if (allocated(p%release_mjd)) deallocate(p%release_mjd)
    if (allocated(p%x_init))      deallocate(p%x_init)
    if (allocated(p%y_init))      deallocate(p%y_init)
    if (allocated(p%z_in))        deallocate(p%z_in)
    if (allocated(p%status))      deallocate(p%status)
    if (allocated(p%host))        deallocate(p%host)
    if (allocated(p%xp))          deallocate(p%xp)
    if (allocated(p%yp))          deallocate(p%yp)
    if (allocated(p%zp))          deallocate(p%zp)
    if (allocated(p%zpt))         deallocate(p%zpt)
    if (allocated(p%z_pin))       deallocate(p%z_pin)
    if (allocated(p%hp))          deallocate(p%hp)
    if (allocated(p%ep))          deallocate(p%ep)
    if (allocated(p%up))          deallocate(p%up)
    if (allocated(p%vp))          deallocate(p%vp)
    if (allocated(p%wp))          deallocate(p%wp)
    if (allocated(p%temp))        deallocate(p%temp)
    if (allocated(p%sal))         deallocate(p%sal)
    p%npts = 0
  end subroutine free_particles

end module mod_particles
