module mod_output
  use mod_prec,      only: sp, dp, stat_active, stat_boundary_held
  use mod_time,      only: mjd_to_itime, is_realistic_mjd, mjd_to_times_str
  use mod_config,    only: run_config_t
  use mod_mesh,      only: mesh_t
  use mod_particles, only: particles_t
  use netcdf
  implicit none
  private

  public :: output_writer_t
  public :: open_output
  public :: write_output_step
  public :: close_output

  type :: output_writer_t
    integer :: ncid          = -1
    integer :: rec_count     = 0
    integer :: sync_interval = 24
    logical :: is_realistic  = .true.

    integer :: vid_time      = -1
    integer :: vid_itime     = -1
    integer :: vid_itime2    = -1
    integer :: vid_times     = -1
    integer :: vid_label     = -1
    integer :: vid_rel_time  = -1
    integer :: vid_status    = -1
    integer :: vid_indomain  = -1
    integer :: vid_inwater   = -1
    integer :: vid_x         = -1
    integer :: vid_y         = -1
    integer :: vid_z         = -1
    integer :: vid_u         = -1
    integer :: vid_v         = -1
    integer :: vid_w         = -1
    integer :: vid_elev      = -1
    integer :: vid_depth     = -1
    integer :: vid_temp      = -1
    integer :: vid_sal       = -1
  end type output_writer_t

contains

  subroutine nc_check(st, msg, ierr, errmsg)
    integer,          intent(in)  :: st
    character(len=*), intent(in)  :: msg
    integer,          intent(out) :: ierr
    character(len=*), intent(out) :: errmsg

    if (st /= nf90_noerr) then
      ierr   = 300
      errmsg = trim(msg) // ': ' // trim(nf90_strerror(st))
    end if
  end subroutine nc_check

  subroutine open_output(cfg, p, writer, ierr, errmsg)
    type(run_config_t),    intent(in)  :: cfg
    type(particles_t),     intent(in)  :: p
    type(output_writer_t), intent(out) :: writer
    integer,               intent(out) :: ierr
    character(len=*),      intent(out) :: errmsg

    integer :: st, did_nlag, did_time, did_datestr
    integer :: d1_nlag(1), d1_time(1), d2_pt(2), d2_tstr(2)
    character(len=8)  :: d_str
    character(len=10) :: t_str
    character(len=64) :: hist_str

    ierr   = 0
    errmsg = ''
    writer%rec_count     = 0
    writer%sync_interval = cfg%sync_interval
    writer%is_realistic  = is_realistic_mjd(cfg%start_mjd)

    st = nf90_create(trim(cfg%output_file), ior(nf90_clobber, nf90_64bit_offset), writer%ncid)
    call nc_check(st, 'Failed to create output NetCDF ' // trim(cfg%output_file), ierr, errmsg)
    if (ierr /= 0) return

    ! Global metadata attributes
    call date_and_time(date=d_str, time=t_str)
    hist_str = 'Created on ' // d_str(1:4) // '-' // d_str(5:6) // '-' // d_str(7:8) // &
               ' ' // t_str(1:2) // ':' // t_str(3:4) // ':' // t_str(5:6)

    st = nf90_put_att(writer%ncid, nf90_global, 'title',        'FVCOM-Lag Offline 3-D Lagrangian Particle Tracking Output')
    st = nf90_put_att(writer%ncid, nf90_global, 'institution',  'SMAST / UMass Dartmouth')
    st = nf90_put_att(writer%ncid, nf90_global, 'source',       'FVCOM-Lag')
    st = nf90_put_att(writer%ncid, nf90_global, 'Conventions',  'CF-1.8')
    st = nf90_put_att(writer%ncid, nf90_global, 'history',      trim(hist_str))
    st = nf90_put_att(writer%ncid, nf90_global, 'coord_system', trim(cfg%coord_system))
    st = nf90_put_att(writer%ncid, nf90_global, 'tracking_dir', trim(cfg%tracking_dir))
    st = nf90_put_att(writer%ncid, nf90_global, 'start_mjd',    cfg%start_mjd)
    st = nf90_put_att(writer%ncid, nf90_global, 'duration_hours', cfg%duration_hours)
    st = nf90_put_att(writer%ncid, nf90_global, 'dt_sec',       cfg%dt_sec)
    st = nf90_put_att(writer%ncid, nf90_global, 'output_interval_hours', cfg%output_interval_hours)
    st = nf90_put_att(writer%ncid, nf90_global, 'fixed_depth',  merge(1, 0, cfg%fixed_depth))
    st = nf90_put_att(writer%ncid, nf90_global, 'rw_mode',      cfg%rw_mode)
    st = nf90_put_att(writer%ncid, nf90_global, 'vertical_vel_var', trim(cfg%vertical_vel_var))

    ! Dimensions
    st = nf90_def_dim(writer%ncid, 'nlag',       p%npts,         did_nlag)
    st = nf90_def_dim(writer%ncid, 'time',       nf90_unlimited, did_time)
    st = nf90_def_dim(writer%ncid, 'DateStrLen', 26,             did_datestr)

    d1_nlag = [did_nlag]
    d1_time = [did_time]
    d2_pt   = [did_nlag, did_time]
    d2_tstr = [did_datestr, did_time]

    ! Time variables
    st = nf90_def_var(writer%ncid, 'time', nf90_double, d1_time, writer%vid_time)
    st = nf90_put_att(writer%ncid, writer%vid_time, 'long_name', 'time')
    if (writer%is_realistic) then
      st = nf90_put_att(writer%ncid, writer%vid_time, 'units',  'days since 1858-11-17 00:00:00')
      st = nf90_put_att(writer%ncid, writer%vid_time, 'format', 'modified julian day (MJD)')
      st = nf90_put_att(writer%ncid, writer%vid_time, 'time_zone', 'UTC')
    else
      st = nf90_put_att(writer%ncid, writer%vid_time, 'units',  'days')
      st = nf90_put_att(writer%ncid, writer%vid_time, 'format', 'relative days (idealized)')
    end if

    st = nf90_def_var(writer%ncid, 'Itime', nf90_int, d1_time, writer%vid_itime)
    if (writer%is_realistic) then
      st = nf90_put_att(writer%ncid, writer%vid_itime, 'units', 'days since 1858-11-17 00:00:00')
    else
      st = nf90_put_att(writer%ncid, writer%vid_itime, 'units', 'days')
    end if

    st = nf90_def_var(writer%ncid, 'Itime2', nf90_int, d1_time, writer%vid_itime2)
    st = nf90_put_att(writer%ncid, writer%vid_itime2, 'units', 'msec since 00:00:00')

    st = nf90_def_var(writer%ncid, 'Times', nf90_char, d2_tstr, writer%vid_times)
    st = nf90_put_att(writer%ncid, writer%vid_times, 'long_name', 'formatted timestamp')

    ! Static particle variables
    st = nf90_def_var(writer%ncid, 'label', nf90_int, d1_nlag, writer%vid_label)
    st = nf90_put_att(writer%ncid, writer%vid_label, 'long_name', 'particle label')

    st = nf90_def_var(writer%ncid, 'release_time', nf90_double, d1_nlag, writer%vid_rel_time)
    st = nf90_put_att(writer%ncid, writer%vid_rel_time, 'long_name', 'particle release time')
    if (writer%is_realistic) then
      st = nf90_put_att(writer%ncid, writer%vid_rel_time, 'units', 'days since 1858-11-17 00:00:00')
    else
      st = nf90_put_att(writer%ncid, writer%vid_rel_time, 'units', 'days')
    end if

    ! Particle status & flags
    st = nf90_def_var(writer%ncid, 'status', nf90_int, d2_pt, writer%vid_status)
    st = nf90_put_att(writer%ncid, writer%vid_status, 'long_name', &
                      'particle lifecycle status (0=not_released, 1=active, 2=boundary_held, 3=out_of_domain)')

    st = nf90_def_var(writer%ncid, 'indomain', nf90_int, d2_pt, writer%vid_indomain)
    st = nf90_put_att(writer%ncid, writer%vid_indomain, 'long_name', 'particle in domain (1=yes, 0=no)')

    st = nf90_def_var(writer%ncid, 'inwater', nf90_int, d2_pt, writer%vid_inwater)
    st = nf90_put_att(writer%ncid, writer%vid_inwater, 'long_name', 'particle active in water (1=yes, 0=no)')

    ! Horizontal coordinates (double precision)
    if (cfg%is_spherical) then
      st = nf90_def_var(writer%ncid, 'lon', nf90_double, d2_pt, writer%vid_x)
      st = nf90_put_att(writer%ncid, writer%vid_x, 'long_name', 'particle longitude')
      st = nf90_put_att(writer%ncid, writer%vid_x, 'units',     'degrees_east')
      st = nf90_put_att(writer%ncid, writer%vid_x, '_FillValue', nf90_fill_double)

      st = nf90_def_var(writer%ncid, 'lat', nf90_double, d2_pt, writer%vid_y)
      st = nf90_put_att(writer%ncid, writer%vid_y, 'long_name', 'particle latitude')
      st = nf90_put_att(writer%ncid, writer%vid_y, 'units',     'degrees_north')
      st = nf90_put_att(writer%ncid, writer%vid_y, '_FillValue', nf90_fill_double)
    else
      st = nf90_def_var(writer%ncid, 'x', nf90_double, d2_pt, writer%vid_x)
      st = nf90_put_att(writer%ncid, writer%vid_x, 'long_name', 'particle x position')
      st = nf90_put_att(writer%ncid, writer%vid_x, 'units',     'm')
      st = nf90_put_att(writer%ncid, writer%vid_x, '_FillValue', nf90_fill_double)

      st = nf90_def_var(writer%ncid, 'y', nf90_double, d2_pt, writer%vid_y)
      st = nf90_put_att(writer%ncid, writer%vid_y, 'long_name', 'particle y position')
      st = nf90_put_att(writer%ncid, writer%vid_y, 'units',     'm')
      st = nf90_put_att(writer%ncid, writer%vid_y, '_FillValue', nf90_fill_double)
    end if

    ! Vertical coordinate, instantaneous SI velocities, elev, depth
    st = nf90_def_var(writer%ncid, 'z', nf90_float, d2_pt, writer%vid_z)
    if (cfg%output_sigma) then
      st = nf90_put_att(writer%ncid, writer%vid_z, 'long_name', 'particle sigma coordinate')
      st = nf90_put_att(writer%ncid, writer%vid_z, 'units',     '1')
    else
      st = nf90_put_att(writer%ncid, writer%vid_z, 'long_name', 'particle vertical position')
      st = nf90_put_att(writer%ncid, writer%vid_z, 'units',     'm')
    end if
    st = nf90_put_att(writer%ncid, writer%vid_z, '_FillValue', nf90_fill_float)

    st = nf90_def_var(writer%ncid, 'u', nf90_float, d2_pt, writer%vid_u)
    st = nf90_put_att(writer%ncid, writer%vid_u, 'long_name', 'instantaneous eastward/x velocity at particle')
    st = nf90_put_att(writer%ncid, writer%vid_u, 'units',     'm s-1')
    st = nf90_put_att(writer%ncid, writer%vid_u, '_FillValue', nf90_fill_float)

    st = nf90_def_var(writer%ncid, 'v', nf90_float, d2_pt, writer%vid_v)
    st = nf90_put_att(writer%ncid, writer%vid_v, 'long_name', 'instantaneous northward/y velocity at particle')
    st = nf90_put_att(writer%ncid, writer%vid_v, 'units',     'm s-1')
    st = nf90_put_att(writer%ncid, writer%vid_v, '_FillValue', nf90_fill_float)

    st = nf90_def_var(writer%ncid, 'w', nf90_float, d2_pt, writer%vid_w)
    st = nf90_put_att(writer%ncid, writer%vid_w, 'long_name', 'instantaneous vertical velocity at particle')
    st = nf90_put_att(writer%ncid, writer%vid_w, 'units',     'm s-1')
    st = nf90_put_att(writer%ncid, writer%vid_w, '_FillValue', nf90_fill_float)

    st = nf90_def_var(writer%ncid, 'elev', nf90_float, d2_pt, writer%vid_elev)
    st = nf90_put_att(writer%ncid, writer%vid_elev, 'long_name', 'free surface elevation above particle')
    st = nf90_put_att(writer%ncid, writer%vid_elev, 'units',     'm')
    st = nf90_put_att(writer%ncid, writer%vid_elev, '_FillValue', nf90_fill_float)

    st = nf90_def_var(writer%ncid, 'depth', nf90_float, d2_pt, writer%vid_depth)
    st = nf90_put_att(writer%ncid, writer%vid_depth, 'long_name', 'static bottom bathymetry depth at particle (positive down)')
    st = nf90_put_att(writer%ncid, writer%vid_depth, 'units',     'm')
    st = nf90_put_att(writer%ncid, writer%vid_depth, '_FillValue', nf90_fill_float)

    ! Optional scalar and lon/lat variables
    if (cfg%out_temp) then
      st = nf90_def_var(writer%ncid, 'temp', nf90_float, d2_pt, writer%vid_temp)
      st = nf90_put_att(writer%ncid, writer%vid_temp, 'long_name', 'water temperature at particle')
      st = nf90_put_att(writer%ncid, writer%vid_temp, 'units',     'degrees_C')
      st = nf90_put_att(writer%ncid, writer%vid_temp, '_FillValue', nf90_fill_float)
    end if

    if (cfg%out_salinity) then
      st = nf90_def_var(writer%ncid, 'salinity', nf90_float, d2_pt, writer%vid_sal)
      st = nf90_put_att(writer%ncid, writer%vid_sal, 'long_name', 'water salinity at particle')
      st = nf90_put_att(writer%ncid, writer%vid_sal, 'units',     'PSU')
      st = nf90_put_att(writer%ncid, writer%vid_sal, '_FillValue', nf90_fill_float)
    end if

    st = nf90_enddef(writer%ncid)
    call nc_check(st, 'nf90_enddef failed', ierr, errmsg)
    if (ierr /= 0) return

    ! Write static particle arrays
    st = nf90_put_var(writer%ncid, writer%vid_label,    p%label,       start=[1], count=[p%npts])
    call nc_check(st, 'Failed writing label', ierr, errmsg); if (ierr /= 0) return

    st = nf90_put_var(writer%ncid, writer%vid_rel_time, p%release_mjd, start=[1], count=[p%npts])
    call nc_check(st, 'Failed writing release_time', ierr, errmsg)
  end subroutine open_output

  subroutine write_output_step(cfg, mesh, t_mjd, p, writer, ierr, errmsg)
    type(run_config_t),    intent(in)    :: cfg
    type(mesh_t),          intent(in)    :: mesh
    real(dp),              intent(in)    :: t_mjd
    type(particles_t),     intent(in)    :: p
    type(output_writer_t), intent(inout) :: writer
    integer,               intent(out)   :: ierr
    character(len=*),      intent(out)   :: errmsg

    integer :: nt, st, it, it2, ip, npts
    character(len=26) :: tstr
    integer,  allocatable :: ind_arr(:), inw_arr(:)
    real(dp), allocatable :: x_out(:), y_out(:)
    real(sp), allocatable :: z_out(:), u_out(:), v_out(:), w_out(:), e_out(:), h_out(:)
    real(sp), allocatable :: t_out(:), s_out(:)
    logical :: valid

    ierr   = 0
    errmsg = ''
    npts   = p%npts
    writer%rec_count = writer%rec_count + 1
    nt = writer%rec_count

    call mjd_to_itime(t_mjd, it, it2)
    tstr = mjd_to_times_str(t_mjd)

    st = nf90_put_var(writer%ncid, writer%vid_time,   [t_mjd], start=[nt], count=[1])
    call nc_check(st, 'Error writing time', ierr, errmsg); if (ierr /= 0) return
    st = nf90_put_var(writer%ncid, writer%vid_itime,  [it],    start=[nt], count=[1])
    st = nf90_put_var(writer%ncid, writer%vid_itime2, [it2],   start=[nt], count=[1])
    st = nf90_put_var(writer%ncid, writer%vid_times,  tstr,    start=[1, nt], count=[26, 1])

    allocate(ind_arr(npts), inw_arr(npts))
    allocate(x_out(npts), y_out(npts))
    allocate(z_out(npts), u_out(npts), v_out(npts), w_out(npts), e_out(npts), h_out(npts))
    if (cfg%out_temp)     allocate(t_out(npts))
    if (cfg%out_salinity) allocate(s_out(npts))

    do ip = 1, npts
      valid = (p%status(ip) == stat_active .or. p%status(ip) == stat_boundary_held)
      ind_arr(ip) = merge(1, 0, valid)
      inw_arr(ip) = merge(1, 0, p%status(ip) == stat_active)

      if (valid) then
        if (mesh%is_spherical) then
          x_out(ip) = p%xp(ip)
          y_out(ip) = p%yp(ip)
        else
          x_out(ip) = p%xp(ip) + mesh%vxmin
          y_out(ip) = p%yp(ip) + mesh%vymin
        end if
        if (cfg%output_sigma) then
          z_out(ip) = real(p%zp(ip), sp)
        else
          z_out(ip) = real(p%zpt(ip), sp)
        end if
        u_out(ip) = real(p%up(ip), sp)
        v_out(ip) = real(p%vp(ip), sp)
        w_out(ip) = real(p%wp(ip), sp)
        e_out(ip) = real(p%ep(ip), sp)
        h_out(ip) = real(p%hp(ip), sp)
        if (cfg%out_temp)        t_out(ip)   = real(p%temp(ip), sp)
        if (cfg%out_salinity)    s_out(ip)   = real(p%sal(ip),  sp)
      else
        x_out(ip) = nf90_fill_double
        y_out(ip) = nf90_fill_double
        z_out(ip) = nf90_fill_float
        u_out(ip) = nf90_fill_float
        v_out(ip) = nf90_fill_float
        w_out(ip) = nf90_fill_float
        e_out(ip) = nf90_fill_float
        h_out(ip) = nf90_fill_float
        if (cfg%out_temp)        t_out(ip)   = nf90_fill_float
        if (cfg%out_salinity)    s_out(ip)   = nf90_fill_float
      end if
    end do

    ! Explicit start=[1, nt], count=[npts, 1] guarantees nlag=1 works cleanly
    st = nf90_put_var(writer%ncid, writer%vid_status,   p%status, start=[1, nt], count=[npts, 1])
    st = nf90_put_var(writer%ncid, writer%vid_indomain, ind_arr,  start=[1, nt], count=[npts, 1])
    st = nf90_put_var(writer%ncid, writer%vid_inwater,  inw_arr,  start=[1, nt], count=[npts, 1])
    st = nf90_put_var(writer%ncid, writer%vid_x,        x_out,    start=[1, nt], count=[npts, 1])
    st = nf90_put_var(writer%ncid, writer%vid_y,        y_out,    start=[1, nt], count=[npts, 1])
    st = nf90_put_var(writer%ncid, writer%vid_z,        z_out,    start=[1, nt], count=[npts, 1])
    st = nf90_put_var(writer%ncid, writer%vid_u,        u_out,    start=[1, nt], count=[npts, 1])
    st = nf90_put_var(writer%ncid, writer%vid_v,        v_out,    start=[1, nt], count=[npts, 1])
    st = nf90_put_var(writer%ncid, writer%vid_w,        w_out,    start=[1, nt], count=[npts, 1])
    st = nf90_put_var(writer%ncid, writer%vid_elev,     e_out,    start=[1, nt], count=[npts, 1])
    st = nf90_put_var(writer%ncid, writer%vid_depth,    h_out,    start=[1, nt], count=[npts, 1])
    call nc_check(st, 'Error writing particle fields', ierr, errmsg)

    if (ierr == 0 .and. cfg%out_temp) then
      st = nf90_put_var(writer%ncid, writer%vid_temp, t_out, start=[1, nt], count=[npts, 1])
      call nc_check(st, 'Error writing temp', ierr, errmsg)
    end if
    if (ierr == 0 .and. cfg%out_salinity) then
      st = nf90_put_var(writer%ncid, writer%vid_sal, s_out, start=[1, nt], count=[npts, 1])
      call nc_check(st, 'Error writing salinity', ierr, errmsg)
    end if

    if (ierr == 0 .and. writer%sync_interval > 0) then
      if (mod(nt, writer%sync_interval) == 0) st = nf90_sync(writer%ncid)
    end if

    deallocate(ind_arr, inw_arr, x_out, y_out, z_out, u_out, v_out, w_out, e_out, h_out)
    if (allocated(t_out))   deallocate(t_out)
    if (allocated(s_out))   deallocate(s_out)
  end subroutine write_output_step

  subroutine close_output(writer)
    type(output_writer_t), intent(inout) :: writer
    integer :: st

    if (writer%ncid >= 0) then
      st = nf90_close(writer%ncid)
      writer%ncid = -1
    end if
  end subroutine close_output

end module mod_output
