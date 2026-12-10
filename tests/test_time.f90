program test_time
  use mod_prec, only: dp
  use mod_time, only: itime_to_mjd, mjd_to_itime, is_realistic_mjd, mjd_to_times_str
  implicit none

  real(dp) :: mjd
  integer :: it, it2
  character(len=26) :: tstr

  ! 1. itime_to_mjd exact conversions
  mjd = itime_to_mjd(57997, 0)
  if (abs(mjd - 57997.0_dp) > 1.0e-12_dp) error stop 'FAIL: itime_to_mjd(57997,0)'

  mjd = itime_to_mjd(57997, 43200000)
  if (abs(mjd - 57997.5_dp) > 1.0e-12_dp) error stop 'FAIL: itime_to_mjd(57997,43200000)'

  ! 2. mjd_to_itime half-day conversion
  call mjd_to_itime(57997.5_dp, it, it2)
  if (it /= 57997 .or. it2 /= 43200000) error stop 'FAIL: mjd_to_itime(57997.5)'

  ! 3. Midnight millisecond carry rollover (Review Focus #1)
  call mjd_to_itime(57997.0_dp + 86399999.9_dp / 86400000.0_dp, it, it2)
  if (it /= 57998 .or. it2 /= 0) then
    print *, 'Got it, it2 =', it, it2
    error stop 'FAIL: midnight carry rollover'
  end if

  ! 4. Realistic MJD calendar formatting (including leap day)
  if (.not. is_realistic_mjd(57997.0_dp)) error stop 'FAIL: is_realistic_mjd(57997)'
  tstr = mjd_to_times_str(57997.0_dp)
  if (tstr /= '2017-09-01T00:00:00.000000') then
    print *, 'Got tstr =', trim(tstr)
    error stop 'FAIL: 2017-09-01'
  end if

  tstr = mjd_to_times_str(57447.0_dp)
  if (tstr /= '2016-02-29T00:00:00.000000') then
    print *, 'Got leap tstr =', trim(tstr)
    error stop 'FAIL: 2016-02-29 leap day'
  end if

  tstr = mjd_to_times_str(57997.0_dp + 45296000.0_dp / 86400000.0_dp) ! 12:34:56
  if (tstr /= '2017-09-01T12:34:56.000000') then
    print *, 'Got HMS tstr =', trim(tstr)
    error stop 'FAIL: 2017-09-01T12:34:56'
  end if

  ! 5. Idealized relative time formatting
  if (is_realistic_mjd(0.5_dp)) error stop 'FAIL: is_realistic_mjd(0.5)'
  tstr = mjd_to_times_str(0.5_dp)
  if (tstr /= 'DAY_00000_12:00:00.000000') then
    print *, 'Got idealized tstr =', trim(tstr)
    error stop 'FAIL: idealized 0.5'
  end if

  tstr = mjd_to_times_str(12.25_dp)
  if (tstr /= 'DAY_00012_06:00:00.000000') then
    print *, 'Got idealized 12.25 =', trim(tstr)
    error stop 'FAIL: idealized 12.25'
  end if

  print *, 'PASS: test_time'
end program test_time
