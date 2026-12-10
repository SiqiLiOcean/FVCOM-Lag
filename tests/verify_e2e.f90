program verify_e2e
  use mod_prec, only: dp
  use netcdf
  implicit none

  character(len=32)  :: mode
  character(len=512) :: f1, f2, fout
  integer :: nargs

  nargs = command_argument_count()
  if (nargs < 2) error stop 'Usage: verify_e2e <compare|extract_end|reversibility|check_staggered|check_rw> ...'
  call get_command_argument(1, mode)

  select case (trim(mode))
  case ('compare')
    if (nargs < 3) error stop 'compare <nc1> <nc2>'
    call get_command_argument(2, f1)
    call get_command_argument(3, f2)
    call do_compare(trim(f1), trim(f2))
  case ('extract_end')
    if (nargs < 3) error stop 'extract_end <nc> <out_particles.dat>'
    call get_command_argument(2, f1)
    call get_command_argument(3, fout)
    call do_extract_end(trim(f1), trim(fout))
  case ('reversibility')
    if (nargs < 3) error stop 'reversibility <orig_particles.dat> <back_nc>'
    call get_command_argument(2, f1)
    call get_command_argument(3, f2)
    call do_reversibility(trim(f1), trim(f2))
  case ('check_staggered')
    call get_command_argument(2, f1)
    call do_check_staggered(trim(f1))
  case ('check_rw')
    call get_command_argument(2, f1)
    call do_check_rw(trim(f1))
  case ('shift_itime')
    if (nargs < 3) error stop 'shift_itime <nc> <delta_days>'
    call get_command_argument(2, f1)
    call get_command_argument(3, f2)
    call do_shift_itime(trim(f1), trim(f2))
  case default
    error stop 'Unknown mode'
  end select

contains

  subroutine get_xy(ncfile, nlag, nt, x, y)
    character(len=*),      intent(in)  :: ncfile
    integer,               intent(out) :: nlag, nt
    real(dp), allocatable, intent(out) :: x(:,:), y(:,:)
    integer :: ncid, st, did, vid

    st = nf90_open(ncfile, nf90_nowrite, ncid)
    if (st /= nf90_noerr) error stop 'Cannot open ' // ncfile
    st = nf90_inq_dimid(ncid, 'nlag', did); st = nf90_inquire_dimension(ncid, did, len=nlag)
    st = nf90_inq_dimid(ncid, 'time', did); st = nf90_inquire_dimension(ncid, did, len=nt)
    allocate(x(nlag, nt), y(nlag, nt))
    st = nf90_inq_varid(ncid, 'x', vid); st = nf90_get_var(ncid, vid, x)
    st = nf90_inq_varid(ncid, 'y', vid); st = nf90_get_var(ncid, vid, y)
    st = nf90_close(ncid)
  end subroutine get_xy

  subroutine do_compare(nc1, nc2)
    character(len=*), intent(in) :: nc1, nc2
    integer :: n1, t1, n2, t2
    real(dp), allocatable :: x1(:,:), y1(:,:), x2(:,:), y2(:,:), dist(:,:)

    call get_xy(nc1, n1, t1, x1, y1)
    call get_xy(nc2, n2, t2, x2, y2)
    if (n1 /= n2 .or. t1 /= t2) error stop 'FAIL: dimension mismatch in compare'
    allocate(dist(n1, t1))
    dist = hypot(x1 - x2, y1 - y2)
    print '(A,ES12.4,A,ES12.4,A,ES12.4,A)', '  Position diff (m): mean=', &
      sum(dist)/real(n1*t1, dp), ', max_all=', maxval(dist), ', max_final=', maxval(dist(:, t1)), ' m'
    deallocate(x1, y1, x2, y2, dist)
  end subroutine do_compare

  subroutine do_extract_end(ncfile, outdat)
    character(len=*), intent(in) :: ncfile, outdat
    integer :: nlag, nt, u, i
    real(dp), allocatable :: x(:,:), y(:,:)

    call get_xy(ncfile, nlag, nt, x, y)
    open(newunit=u, file=outdat, status='replace', action='write')
    write(u, '(I6)') nlag
    do i = 1, nlag
      write(u, '(I6,2F16.4,F8.2)') i, x(i, nt), y(i, nt), 0.0_dp
    end do
    close(u)
    deallocate(x, y)
  end subroutine do_extract_end

  subroutine do_reversibility(pfile, back_nc)
    character(len=*), intent(in) :: pfile, back_nc
    integer :: u, n0, nlag, nt, i, id
    real(dp), allocatable :: x0(:), y0(:), z0(:), xb(:,:), yb(:,:), err(:)

    open(newunit=u, file=pfile, status='old', action='read')
    read(u, *) n0
    allocate(x0(n0), y0(n0), z0(n0))
    do i = 1, n0
      read(u, *) id, x0(i), y0(i), z0(i)
    end do
    close(u)

    call get_xy(back_nc, nlag, nt, xb, yb)
    if (nlag /= n0) error stop 'FAIL: reversibility nlag mismatch'
    allocate(err(n0))
    err = hypot(xb(:, nt) - x0, yb(:, nt) - y0)
    print '(A,F10.3,A,F10.3,A)', '  Forward+backward return error: mean=', &
      sum(err)/real(n0, dp), ' m, max=', maxval(err), ' m'
    if (sum(err)/real(n0, dp) > 150.0_dp .or. maxval(err) > 1000.0_dp) then
      error stop 'FAIL: backward reversibility error exceeded tolerance'
    end if
    deallocate(x0, y0, z0, xb, yb, err)
  end subroutine do_reversibility

  subroutine do_check_staggered(ncfile)
    character(len=*), intent(in) :: ncfile
    integer :: ncid, st, did, vid, nlag, nt
    integer,  allocatable :: status(:,:)
    real(dp), allocatable :: x(:,:), temp(:,:), sal(:,:)

    st = nf90_open(ncfile, nf90_nowrite, ncid)
    if (st /= nf90_noerr) error stop 'FAIL: open staggered nc'
    st = nf90_inq_dimid(ncid, 'nlag', did); st = nf90_inquire_dimension(ncid, did, len=nlag)
    st = nf90_inq_dimid(ncid, 'time', did); st = nf90_inquire_dimension(ncid, did, len=nt)
    allocate(status(nlag, nt), x(nlag, nt), temp(nlag, nt), sal(nlag, nt))
    st = nf90_inq_varid(ncid, 'status', vid);   st = nf90_get_var(ncid, vid, status)
    st = nf90_inq_varid(ncid, 'x', vid);        st = nf90_get_var(ncid, vid, x)
    st = nf90_inq_varid(ncid, 'temp', vid);     st = nf90_get_var(ncid, vid, temp)
    st = nf90_inq_varid(ncid, 'salinity', vid); st = nf90_get_var(ncid, vid, sal)
    st = nf90_close(ncid)

    ! Particle 1 releases at t=0, Particle 2 at t=0.5h (mid-step!), Particle 3 at t=3h
    if (status(1, 1) /= 1) error stop 'FAIL: p1 not active at t=0'
    if (status(2, 1) /= 0 .or. status(2, 2) /= 1) error stop 'FAIL: p2 mid-step activation'
    if (status(3, 1) /= 0 .or. status(3, 3) /= 0 .or. status(3, 4) /= 1) error stop 'FAIL: p3 delayed activation'
    if (abs(x(3, 1) - nf90_fill_double) > 1.0e20_dp) error stop 'FAIL: p3 not masked before release'
    if (temp(1, nt) < -2.0_dp .or. temp(1, nt) > 35.0_dp) error stop 'FAIL: implausible temp'
    if (sal(1, nt)  < 0.0_dp  .or. sal(1, nt)  > 42.0_dp) error stop 'FAIL: implausible salinity'
    print '(A,F7.2,A,F7.2)', '  Staggered + T/S check OK: final T=', temp(1, nt), ' C, S=', sal(1, nt)
    deallocate(status, x, temp, sal)
  end subroutine do_check_staggered

  subroutine do_check_rw(ncfile)
    character(len=*), intent(in) :: ncfile
    integer :: ncid, st, did, vid, nlag, nt
    real(dp), allocatable :: z(:,:), h(:,:), el(:,:)
    real(dp) :: z_spread

    st = nf90_open(ncfile, nf90_nowrite, ncid)
    if (st /= nf90_noerr) error stop 'FAIL: open rw nc'
    st = nf90_inq_dimid(ncid, 'nlag', did); st = nf90_inquire_dimension(ncid, did, len=nlag)
    st = nf90_inq_dimid(ncid, 'time', did); st = nf90_inquire_dimension(ncid, did, len=nt)
    allocate(z(nlag, nt), h(nlag, nt), el(nlag, nt))
    st = nf90_inq_varid(ncid, 'z', vid);     st = nf90_get_var(ncid, vid, z)
    st = nf90_inq_varid(ncid, 'depth', vid); st = nf90_get_var(ncid, vid, h)
    st = nf90_inq_varid(ncid, 'elev', vid);  st = nf90_get_var(ncid, vid, el)
    st = nf90_close(ncid)

    z_spread = maxval(z(:, nt)) - minval(z(:, nt))
    print '(A,F8.3,A,F8.3,A,F8.3)', '  RW z range at end: ', minval(z(:, nt)), ' .. ', maxval(z(:, nt)), ' m (spread=', z_spread
    if (any(z(:, nt) > el(:, nt) + 0.05_dp) .or. any(z(:, nt) < -h(:, nt) - 0.05_dp)) then
      error stop 'FAIL: RW particle escaped water column [ -h, elev ]'
    end if
    deallocate(z, h, el)
  end subroutine do_check_rw

  subroutine do_shift_itime(ncfile, delta_str)
    character(len=*), intent(in) :: ncfile, delta_str
    integer :: ncid, st, did, vid, nt, delta
    integer, allocatable :: it(:)

    read(delta_str, *) delta
    st = nf90_open(ncfile, nf90_write, ncid)
    if (st /= nf90_noerr) error stop 'FAIL: open for shift_itime'
    st = nf90_inq_dimid(ncid, 'time', did)
    st = nf90_inquire_dimension(ncid, did, len=nt)
    allocate(it(nt))
    st = nf90_inq_varid(ncid, 'Itime', vid)
    st = nf90_get_var(ncid, vid, it)
    it = it + delta
    st = nf90_put_var(ncid, vid, it)
    st = nf90_close(ncid)
    deallocate(it)
  end subroutine do_shift_itime

end program verify_e2e
