module mod_config
  use mod_prec, only: dp
  implicit none
  private

  public :: run_config_t
  public :: load_config
  public :: validate_config
  public :: print_config
  public :: to_lower

  integer, parameter, public :: path_len          = 512
  integer, parameter, public :: max_forcing_files = 2000

  type :: run_config_t
    ! &lag_time
    real(dp)          :: start_mjd              = 0.0_dp
    real(dp)          :: duration_hours         = 24.0_dp
    character(len=32) :: tracking_dir           = 'forward'
    real(dp)          :: dir_sign               = 1.0_dp
    real(dp)          :: dt_sec                 = 120.0_dp
    real(dp)          :: output_interval_hours  = 1.0_dp
    real(dp)          :: max_forcing_gap_hours  = -1.0_dp
    real(dp)          :: release_interval_hours = 0.0_dp
    real(dp)          :: release_end_mjd        = -9999.0_dp

    ! &lag_io
    integer                 :: n_forcing_files = 0
    character(len=path_len) :: forcing_files(max_forcing_files) = ''
    character(len=path_len) :: particle_file = ''
    character(len=path_len) :: output_file   = ''
    character(len=path_len) :: obc_file      = ''
    character(len=path_len) :: diag_file     = ''

    ! &lag_physics
    character(len=32) :: coord_system     = 'cartesian'
    logical           :: is_spherical     = .false.
    logical           :: fixed_depth      = .true.
    logical           :: input_sigma      = .false.
    logical           :: output_sigma     = .false.
    character(len=32) :: vertical_vel_var = 'omega'
    integer           :: rw_mode          = 0
    real(dp)          :: dhor             = 20.0_dp
    real(dp)          :: dtrw_sec         = 6.0_dp
    character(len=32) :: diff_var         = 'kh'
    integer           :: rw_seed          = 12345
    logical           :: use_wet_cells    = .false.

    ! &lag_output
    logical :: out_temp      = .false.
    logical :: out_salinity  = .false.
    integer :: sync_interval = 24
  end type run_config_t

contains

  pure function to_lower(str) result(out)
    character(len=*), intent(in) :: str
    character(len=len(str))      :: out
    integer :: i, ic

    out = str
    do i = 1, len(str)
      ic = iachar(str(i:i))
      if (ic >= iachar('A') .and. ic <= iachar('Z')) then
        out(i:i) = achar(ic + 32)
      end if
    end do
  end function to_lower

  subroutine load_config(nml_file, cfg, ierr, errmsg)
    character(len=*),   intent(in)  :: nml_file
    type(run_config_t), intent(out) :: cfg
    integer,            intent(out) :: ierr
    character(len=*),   intent(out) :: errmsg

    ! Local namelist variables (initialized from run_config_t defaults)
    real(dp)                :: start_mjd, duration_hours, dt_sec
    real(dp)                :: output_interval_hours, max_forcing_gap_hours
    real(dp)                :: release_interval_hours, release_end_mjd
    character(len=32)       :: tracking_dir
    character(len=path_len) :: forcing_files(max_forcing_files)
    character(len=path_len) :: particle_file, output_file, obc_file, diag_file
    character(len=32)       :: coord_system, vertical_vel_var, diff_var
    logical                 :: fixed_depth, input_sigma, output_sigma, use_wet_cells
    integer                 :: rw_mode, rw_seed
    real(dp)                :: dhor, dtrw_sec
    logical                 :: out_temp, out_salinity
    integer                 :: sync_interval

    logical :: fexist
    integer :: u, ios
    character(len=256) :: iomsg

    namelist /lag_time/ &
      start_mjd, duration_hours, tracking_dir, dt_sec, &
      output_interval_hours, max_forcing_gap_hours, &
      release_interval_hours, release_end_mjd

    namelist /lag_io/ &
      forcing_files, particle_file, output_file, obc_file, diag_file

    namelist /lag_physics/ &
      coord_system, fixed_depth, input_sigma, output_sigma, &
      vertical_vel_var, rw_mode, dhor, dtrw_sec, diff_var, &
      rw_seed, use_wet_cells

    namelist /lag_output/ &
      out_temp, out_salinity, sync_interval

    ierr   = 0
    errmsg = ''

    ! Copy defaults from type definition
    start_mjd              = cfg%start_mjd
    duration_hours         = cfg%duration_hours
    tracking_dir           = cfg%tracking_dir
    dt_sec                 = cfg%dt_sec
    output_interval_hours  = cfg%output_interval_hours
    max_forcing_gap_hours  = cfg%max_forcing_gap_hours
    release_interval_hours = cfg%release_interval_hours
    release_end_mjd        = cfg%release_end_mjd

    forcing_files          = ''
    particle_file          = cfg%particle_file
    output_file            = cfg%output_file
    obc_file               = cfg%obc_file
    diag_file              = cfg%diag_file

    coord_system           = cfg%coord_system
    fixed_depth            = cfg%fixed_depth
    input_sigma            = cfg%input_sigma
    output_sigma           = cfg%output_sigma
    vertical_vel_var       = cfg%vertical_vel_var
    rw_mode                = cfg%rw_mode
    dhor                   = cfg%dhor
    dtrw_sec               = cfg%dtrw_sec
    diff_var               = cfg%diff_var
    rw_seed                = cfg%rw_seed
    use_wet_cells          = cfg%use_wet_cells

    out_temp               = cfg%out_temp
    out_salinity           = cfg%out_salinity
    sync_interval          = cfg%sync_interval

    inquire(file=trim(nml_file), exist=fexist)
    if (.not. fexist) then
      ierr   = 1
      errmsg = 'Namelist file does not exist: ' // trim(nml_file)
      return
    end if

    open(newunit=u, file=trim(nml_file), status='old', action='read', iostat=ios, iomsg=iomsg)
    if (ios /= 0) then
      ierr   = 2
      errmsg = 'Failed to open namelist file: ' // trim(iomsg)
      return
    end if

    ! Required groups: &lag_time, &lag_io
    rewind(u)
    read(u, nml=lag_time, iostat=ios, iomsg=iomsg)
    if (ios /= 0) then
      close(u)
      ierr   = 3
      errmsg = 'Error reading &lag_time: ' // trim(iomsg)
      return
    end if

    rewind(u)
    read(u, nml=lag_io, iostat=ios, iomsg=iomsg)
    if (ios /= 0) then
      close(u)
      ierr   = 4
      errmsg = 'Error reading &lag_io: ' // trim(iomsg)
      return
    end if

    ! Optional groups: &lag_physics, &lag_output
    rewind(u)
    read(u, nml=lag_physics, iostat=ios, iomsg=iomsg)
    if (ios > 0) then
      close(u)
      ierr   = 5
      errmsg = 'Error reading &lag_physics: ' // trim(iomsg)
      return
    end if

    rewind(u)
    read(u, nml=lag_output, iostat=ios, iomsg=iomsg)
    if (ios > 0) then
      close(u)
      ierr   = 6
      errmsg = 'Error reading &lag_output: ' // trim(iomsg)
      return
    end if

    close(u)

    ! Store into config struct
    cfg%start_mjd              = start_mjd
    cfg%duration_hours         = duration_hours
    cfg%tracking_dir           = adjustl(to_lower(tracking_dir))
    cfg%dt_sec                 = dt_sec
    cfg%output_interval_hours  = output_interval_hours
    cfg%max_forcing_gap_hours  = max_forcing_gap_hours
    cfg%release_interval_hours = release_interval_hours
    cfg%release_end_mjd        = release_end_mjd

    cfg%forcing_files          = forcing_files
    cfg%particle_file          = adjustl(particle_file)
    cfg%output_file            = adjustl(output_file)
    cfg%obc_file               = adjustl(obc_file)
    cfg%diag_file              = adjustl(diag_file)

    cfg%coord_system           = adjustl(to_lower(coord_system))
    cfg%fixed_depth            = fixed_depth
    cfg%input_sigma            = input_sigma
    cfg%output_sigma           = output_sigma
    cfg%vertical_vel_var       = adjustl(to_lower(vertical_vel_var))
    cfg%rw_mode                = rw_mode
    cfg%dhor                   = dhor
    cfg%dtrw_sec               = dtrw_sec
    cfg%diff_var               = adjustl(to_lower(diff_var))
    cfg%rw_seed                = rw_seed
    cfg%use_wet_cells          = use_wet_cells

    cfg%out_temp               = out_temp
    cfg%out_salinity           = out_salinity
    cfg%sync_interval          = sync_interval

    call validate_config(cfg, ierr, errmsg)
  end subroutine load_config

  subroutine validate_config(cfg, ierr, errmsg)
    type(run_config_t), intent(inout) :: cfg
    integer,            intent(out)   :: ierr
    character(len=*),   intent(out)   :: errmsg

    integer                 :: i, ncnt
    real(dp)                :: ratio
    character(len=path_len) :: trimmed

    ierr   = 0
    errmsg = ''

    cfg%tracking_dir     = adjustl(to_lower(cfg%tracking_dir))
    cfg%coord_system     = adjustl(to_lower(cfg%coord_system))
    cfg%vertical_vel_var = adjustl(to_lower(cfg%vertical_vel_var))
    cfg%diff_var         = adjustl(to_lower(cfg%diff_var))

    ! Compact non-empty forcing_files entries
    ncnt = 0
    do i = 1, max_forcing_files
      trimmed = adjustl(cfg%forcing_files(i))
      if (len_trim(trimmed) > 0) then
        ncnt = ncnt + 1
        cfg%forcing_files(ncnt) = trim(trimmed)
      end if
    end do
    do i = ncnt + 1, max_forcing_files
      cfg%forcing_files(i) = ''
    end do
    cfg%n_forcing_files = ncnt

    ! Time checks
    if (cfg%duration_hours <= 0.0_dp) then
      ierr = 10; errmsg = 'duration_hours must be > 0'; return
    end if
    if (cfg%dt_sec <= 0.0_dp) then
      ierr = 11; errmsg = 'dt_sec must be > 0'; return
    end if
    if (cfg%output_interval_hours <= 0.0_dp) then
      ierr = 12; errmsg = 'output_interval_hours must be > 0'; return
    end if
    if (cfg%release_interval_hours < 0.0_dp) then
      ierr = 13; errmsg = 'release_interval_hours must be >= 0'; return
    end if

    select case (trim(cfg%tracking_dir))
    case ('forward')
      cfg%dir_sign = 1.0_dp
    case ('backward')
      cfg%dir_sign = -1.0_dp
    case default
      ierr = 14
      errmsg = 'tracking_dir must be ''forward'' or ''backward'', got: ' // trim(cfg%tracking_dir)
      return
    end select

    ! I/O checks
    if (cfg%n_forcing_files < 1) then
      ierr = 20
      errmsg = 'forcing_files must specify at least one forcing NetCDF file'
      return
    end if
    if (len_trim(cfg%particle_file) == 0) then
      ierr = 21; errmsg = 'particle_file must be specified'; return
    end if
    if (len_trim(cfg%output_file) == 0) then
      ierr = 22; errmsg = 'output_file must be specified'; return
    end if

    ! Physics checks
    select case (trim(cfg%coord_system))
    case ('cartesian')
      cfg%is_spherical = .false.
    case ('spherical')
      cfg%is_spherical = .true.
    case default
      ierr = 30
      errmsg = 'coord_system must be ''cartesian'' or ''spherical'', got: ' // trim(cfg%coord_system)
      return
    end select

    select case (trim(cfg%vertical_vel_var))
    case ('omega', 'ww', 'none')
      ! valid
    case default
      ierr = 31
      errmsg = 'vertical_vel_var must be ''omega'', ''ww'', or ''none'''
      return
    end select

    if (cfg%rw_mode < 0 .or. cfg%rw_mode > 3) then
      ierr = 32; errmsg = 'rw_mode must be 0, 1, 2, or 3'; return
    end if

    if (cfg%fixed_depth .and. (cfg%rw_mode == 2 .or. cfg%rw_mode == 3)) then
      ierr = 33
      errmsg = 'fixed_depth=.true. is incompatible with vertical random walk (rw_mode=2 or 3)'
      return
    end if

    if (cfg%rw_mode > 0) then
      if (cfg%dtrw_sec <= 0.0_dp) then
        ierr = 34; errmsg = 'dtrw_sec must be > 0 when rw_mode > 0'; return
      end if
      ratio = cfg%dt_sec / cfg%dtrw_sec
      if (abs(ratio - real(nint(ratio), dp)) > 1.0e-6_dp .or. nint(ratio) < 1) then
        ierr = 35
        errmsg = 'dt_sec must be a positive integer multiple of dtrw_sec when rw_mode > 0'
        return
      end if
      if ((cfg%rw_mode == 1 .or. cfg%rw_mode == 3) .and. cfg%dhor < 0.0_dp) then
        ierr = 36; errmsg = 'dhor must be >= 0'; return
      end if
    end if

    select case (trim(cfg%diff_var))
    case ('kh', 'km')
      ! valid
    case default
      ierr = 37; errmsg = 'diff_var must be ''kh'' or ''km'''; return
    end select

    if (cfg%sync_interval < 0) then
      ierr = 40; errmsg = 'sync_interval must be >= 0'; return
    end if
  end subroutine validate_config

  subroutine print_config(cfg, unit_out)
    type(run_config_t), intent(in) :: cfg
    integer,            intent(in) :: unit_out
    integer :: i

    write(unit_out, '(A)') '============================================================'
    write(unit_out, '(A)') ' FVCOM-Lag — Run Configuration'
    write(unit_out, '(A)') '============================================================'
    write(unit_out, '(A,F14.6)') '  start_mjd              : ', cfg%start_mjd
    write(unit_out, '(A,F10.3)') '  duration_hours         : ', cfg%duration_hours
    write(unit_out, '(A,A)')     '  tracking_dir           : ', trim(cfg%tracking_dir)
    write(unit_out, '(A,F10.3)') '  dt_sec                 : ', cfg%dt_sec
    write(unit_out, '(A,F10.3)') '  output_interval_hours  : ', cfg%output_interval_hours
    write(unit_out, '(A,F10.3)') '  max_forcing_gap_hours  : ', cfg%max_forcing_gap_hours
    write(unit_out, '(A,F10.3)') '  release_interval_hours : ', cfg%release_interval_hours
    write(unit_out, '(A,A)')     '  coord_system           : ', trim(cfg%coord_system)
    write(unit_out, '(A,L1)')    '  fixed_depth            : ', cfg%fixed_depth
    write(unit_out, '(A,L1)')    '  input_sigma            : ', cfg%input_sigma
    write(unit_out, '(A,L1)')    '  output_sigma           : ', cfg%output_sigma
    write(unit_out, '(A,A)')     '  vertical_vel_var       : ', trim(cfg%vertical_vel_var)
    write(unit_out, '(A,I2)')    '  rw_mode                : ', cfg%rw_mode
    write(unit_out, '(A,L1)')    '  use_wet_cells          : ', cfg%use_wet_cells
    write(unit_out, '(A,L1,A,L1)') '  outputs (T/S)          : ', cfg%out_temp, ' / ', cfg%out_salinity
    write(unit_out, '(A,I4)')    '  forcing_files count    : ', cfg%n_forcing_files
    do i = 1, min(cfg%n_forcing_files, 5)
      write(unit_out, '(A,I4,A,A)') '    [', i, '] ', trim(cfg%forcing_files(i))
    end do
    if (cfg%n_forcing_files > 5) then
      write(unit_out, '(A,I4,A)') '    ... (', cfg%n_forcing_files - 5, ' more)'
    end if
    write(unit_out, '(A,A)')     '  particle_file          : ', trim(cfg%particle_file)
    write(unit_out, '(A,A)')     '  output_file            : ', trim(cfg%output_file)
    if (len_trim(cfg%obc_file) > 0) then
      write(unit_out, '(A,A)')   '  obc_file               : ', trim(cfg%obc_file)
    end if
    write(unit_out, '(A)') '============================================================'
  end subroutine print_config

end module mod_config
