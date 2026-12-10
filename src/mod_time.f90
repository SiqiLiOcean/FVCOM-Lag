module mod_time
  use mod_prec, only: dp, i8, msec_per_day
  implicit none
  private

  public :: itime_to_mjd
  public :: mjd_to_itime
  public :: is_realistic_mjd
  public :: mjd_to_times_str

  real(dp), parameter :: realistic_mjd_threshold = 10000.0_dp
  integer,  parameter :: msec_per_day_int        = 86400000

contains

  pure real(dp) function itime_to_mjd(itime, itime2) result(t_mjd)
    integer, intent(in) :: itime
    integer, intent(in) :: itime2

    t_mjd = real(itime, dp) + real(itime2, dp) / msec_per_day
  end function itime_to_mjd

  pure subroutine mjd_to_itime(t_mjd, itime, itime2)
    real(dp), intent(in)  :: t_mjd
    integer,  intent(out) :: itime
    integer,  intent(out) :: itime2

    integer(i8) :: msec8

    itime = floor(t_mjd)
    msec8 = nint((t_mjd - real(itime, dp)) * msec_per_day, kind=i8)

    if (msec8 >= int(msec_per_day_int, i8)) then
      itime = itime + int(msec8 / int(msec_per_day_int, i8))
      msec8 = mod(msec8, int(msec_per_day_int, i8))
    else if (msec8 < 0_i8) then
      itime = itime - 1
      msec8 = msec8 + int(msec_per_day_int, i8)
    end if

    itime2 = int(msec8)
  end subroutine mjd_to_itime

  pure logical function is_realistic_mjd(t_mjd) result(res)
    real(dp), intent(in) :: t_mjd

    res = (t_mjd >= realistic_mjd_threshold)
  end function is_realistic_mjd

  pure subroutine mjd_to_ymd(mjd_day, year, month, day)
    ! Fliegel-Van Flandern algorithm: MJD = JD - 2400001 (at 00:00 UTC)
    ! Note: 1858-11-17 00:00 UTC has JD = 2400000.5 -> civil JDN = 2400001.
    integer, intent(in)  :: mjd_day
    integer, intent(out) :: year, month, day

    integer :: jdn, l, n, i, j

    jdn   = mjd_day + 2400001
    l     = jdn + 68569
    n     = (4 * l) / 146097
    l     = l - (146097 * n + 3) / 4
    i     = (4000 * (l + 1)) / 1461001
    l     = l - (1461 * i) / 4 + 31
    j     = (80 * l) / 2447
    day   = l - (2447 * j) / 80
    l     = j / 11
    month = j + 2 - 12 * l
    year  = 100 * (n - 49) + i + l
  end subroutine mjd_to_ymd

  pure function mjd_to_times_str(t_mjd) result(tstr)
    real(dp), intent(in) :: t_mjd
    character(len=26)    :: tstr

    integer :: itime, itime2
    integer :: year, month, day
    integer :: total_sec, hh, mm, ss, msec, usec

    call mjd_to_itime(t_mjd, itime, itime2)

    total_sec = itime2 / 1000
    msec      = mod(itime2, 1000)
    usec      = msec * 1000
    hh        = total_sec / 3600
    mm        = mod(total_sec, 3600) / 60
    ss        = mod(total_sec, 60)

    if (is_realistic_mjd(t_mjd)) then
      call mjd_to_ymd(itime, year, month, day)
      write(tstr, '(I4.4,"-",I2.2,"-",I2.2,"T",I2.2,":",I2.2,":",I2.2,".",I6.6)') &
        year, month, day, hh, mm, ss, usec
    else
      write(tstr, '("DAY_",I5.5,"_",I2.2,":",I2.2,":",I2.2,".",I6.6)') &
        itime, hh, mm, ss, usec
    end if
  end function mjd_to_times_str

end module mod_time
