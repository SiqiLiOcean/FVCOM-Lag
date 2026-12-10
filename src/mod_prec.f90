module mod_prec
  implicit none
  public

  ! Floating-point and integer kind parameters
  integer, parameter :: sp = selected_real_kind(6, 30)
  integer, parameter :: dp = selected_real_kind(15, 307)
  integer, parameter :: i8 = selected_int_kind(15)

  ! Mathematical and physical constants (double precision)
  real(dp), parameter :: zero         = 0.0_dp
  real(dp), parameter :: one_third    = 1.0_dp / 3.0_dp
  real(dp), parameter :: pi           = 3.14159265358979323846_dp
  real(dp), parameter :: pi2          = 2.0_dp * pi
  real(dp), parameter :: rearth       = 6371.0e3_dp            ! Earth radius (m)
  real(dp), parameter :: deg2rad      = pi / 180.0_dp          ! Radians per degree
  real(dp), parameter :: tpi          = deg2rad * rearth       ! Meters per degree latitude
  real(dp), parameter :: sec_per_day  = 86400.0_dp
  real(dp), parameter :: msec_per_day = 86400000.0_dp

  ! Particle lifecycle status codes
  integer, parameter :: stat_not_released  = 0
  integer, parameter :: stat_active        = 1
  integer, parameter :: stat_boundary_held = 2
  integer, parameter :: stat_out_of_domain = 3

end module mod_prec
