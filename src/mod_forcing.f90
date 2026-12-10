module mod_forcing
  use mod_prec,   only: dp, zero
  use mod_time,   only: itime_to_mjd
  use mod_config, only: run_config_t, path_len, max_forcing_files
  use mod_mesh,   only: mesh_t
  use netcdf
  implicit none
  private

  public :: timeline_entry_t
  public :: forcing_frame_t
  public :: forcing_mgr_t
  public :: get_first_forcing_file
  public :: init_forcing
  public :: locate_initial_bracket
  public :: read_forcing_frame
  public :: free_forcing_frame
  public :: close_forcing

  real(dp), parameter :: time_tol_days = 1.0e-7_dp  ! ~8.6 ms

  type :: timeline_entry_t
    integer  :: file_idx = 0
    integer  :: rec_idx  = 0
    real(dp) :: t_mjd    = zero
  end type timeline_entry_t

  type :: forcing_frame_t
    real(dp) :: t_mjd        = zero
    integer  :: timeline_idx = 0

    real(dp), allocatable :: zeta(:)        ! (m)
    real(dp), allocatable :: u(:,:)         ! (n, kbm1)
    real(dp), allocatable :: v(:,:)         ! (n, kbm1)
    real(dp), allocatable :: omega(:,:)     ! (m, kb)   if vertical_vel_var == 'omega'
    real(dp), allocatable :: ww(:,:)        ! (n, kbm1) if vertical_vel_var == 'ww'
    real(dp), allocatable :: kh(:,:)        ! (m, kb)   if rw_mode >= 2
    real(dp), allocatable :: temp(:,:)      ! (m, kbm1) if out_temp
    real(dp), allocatable :: salinity(:,:)  ! (m, kbm1) if out_salinity
    integer,  allocatable :: wet_cells(:)   ! (n)       if use_wet_cells
  end type forcing_frame_t

  type :: forcing_mgr_t
    integer :: nfiles = 0
    character(len=path_len), allocatable :: files(:)
    integer :: nrec = 0
    type(timeline_entry_t), allocatable :: timeline(:)
    integer :: n_overlaps_skipped = 0

    ! 2-slot persistent open NetCDF file cache
    integer :: cache_file_idx(2) = [0, 0]
    integer :: cache_ncid(2)     = [-1, -1]
    integer :: cache_next        = 1

    ! Variable selection flags
    character(len=32) :: vertical_vel_var = 'omega'
    character(len=32) :: diff_var         = 'kh'
    logical :: need_kh   = .false.
    logical :: need_temp = .false.
    logical :: need_sal  = .false.
    logical :: need_wet  = .false.
  end type forcing_mgr_t

contains

  subroutine parse_file_list(cfg, files, ierr, errmsg)
    type(run_config_t),                   intent(in)  :: cfg
    character(len=path_len), allocatable, intent(out) :: files(:)
    integer,                              intent(out) :: ierr
    character(len=*),                     intent(out) :: errmsg

    integer :: i, ncount, k
    character(len=path_len) :: trimmed

    ierr   = 0
    errmsg = ''

    ncount = 0
    do i = 1, max_forcing_files
      trimmed = adjustl(cfg%forcing_files(i))
      if (len_trim(trimmed) > 0) ncount = ncount + 1
    end do

    if (ncount == 0) then
      ierr = 102
      errmsg = 'forcing_files contains no file paths'
      return
    end if

    allocate(files(ncount))
    k = 0
    do i = 1, max_forcing_files
      trimmed = adjustl(cfg%forcing_files(i))
      if (len_trim(trimmed) > 0) then
        k = k + 1
        files(k) = trim(trimmed)
      end if
    end do
  end subroutine parse_file_list

  subroutine get_first_forcing_file(cfg, first_file, ierr, errmsg)
    type(run_config_t), intent(in)  :: cfg
    character(len=*),   intent(out) :: first_file
    integer,            intent(out) :: ierr
    character(len=*),   intent(out) :: errmsg
    character(len=path_len), allocatable :: files(:)

    first_file = ''
    call parse_file_list(cfg, files, ierr, errmsg)
    if (ierr /= 0) return
    first_file = trim(files(1))
    deallocate(files)
  end subroutine get_first_forcing_file

  subroutine check_var_exists(ncid, vname, fname, ierr, errmsg)
    integer,          intent(in)  :: ncid
    character(len=*), intent(in)  :: vname, fname
    integer,          intent(out) :: ierr
    character(len=*), intent(out) :: errmsg
    integer :: vid, st

    st = nf90_inq_varid(ncid, trim(vname), vid)
    if (st /= nf90_noerr) then
      ierr   = 110
      errmsg = 'Required variable "' // trim(vname) // '" missing in forcing file: ' // trim(fname)
    end if
  end subroutine check_var_exists

  subroutine init_forcing(cfg, mesh, mgr, ierr, errmsg)
    type(run_config_t),  intent(in)  :: cfg
    type(mesh_t),        intent(in)  :: mesh
    type(forcing_mgr_t), intent(out) :: mgr
    integer,             intent(out) :: ierr
    character(len=*),    intent(out) :: errmsg

    integer :: f, k, st, ncid, dimid, nt, dm, dn, dslay, dslev
    integer :: vid_it, vid_it2, vid_t, total_raw, n_unique, n_active_dt
    integer,  allocatable :: itime(:), itime2(:), file_nt(:)
    real(dp), allocatable :: t_tmp(:), dt_active(:)
    type(timeline_entry_t), allocatable :: raw(:)
    type(timeline_entry_t) :: key
    real(dp) :: t_req_min, t_req_max, dt_hr, dt_med, max_allowed_gap
    logical :: has_itime

    ierr   = 0
    errmsg = ''
    mgr%cache_file_idx = [0, 0]
    mgr%cache_ncid     = [-1, -1]
    mgr%cache_next     = 1

    mgr%vertical_vel_var = trim(cfg%vertical_vel_var)
    mgr%diff_var         = trim(cfg%diff_var)
    mgr%need_kh          = (cfg%rw_mode >= 2)
    mgr%need_temp        = cfg%out_temp
    mgr%need_sal         = cfg%out_salinity
    mgr%need_wet         = cfg%use_wet_cells

    call parse_file_list(cfg, mgr%files, ierr, errmsg)
    if (ierr /= 0) return
    mgr%nfiles = size(mgr%files)

    allocate(file_nt(mgr%nfiles))
    total_raw = 0

    ! Pass 1: validate every file (dims + required variables) and count time records
    do f = 1, mgr%nfiles
      st = nf90_open(trim(mgr%files(f)), nf90_nowrite, ncid)
      if (st /= nf90_noerr) then
        ierr = 105
        errmsg = 'Failed to open forcing file ' // trim(mgr%files(f)) // ': ' // trim(nf90_strerror(st))
        deallocate(file_nt)
        return
      end if

      ! Verify mesh dims match
      st = nf90_inq_dimid(ncid, 'node', dimid);   if (st == nf90_noerr) st = nf90_inquire_dimension(ncid, dimid, len=dm)
      if (st /= nf90_noerr .or. dm /= mesh%m) then
        ierr = 106; errmsg = 'Dimension node mismatch in forcing file: ' // trim(mgr%files(f))
        st = nf90_close(ncid); deallocate(file_nt); return
      end if
      st = nf90_inq_dimid(ncid, 'nele', dimid);   if (st == nf90_noerr) st = nf90_inquire_dimension(ncid, dimid, len=dn)
      if (st /= nf90_noerr .or. dn /= mesh%n) then
        ierr = 106; errmsg = 'Dimension nele mismatch in forcing file: ' // trim(mgr%files(f))
        st = nf90_close(ncid); deallocate(file_nt); return
      end if
      st = nf90_inq_dimid(ncid, 'siglay', dimid); if (st == nf90_noerr) st = nf90_inquire_dimension(ncid, dimid, len=dslay)
      if (st /= nf90_noerr .or. dslay /= mesh%kbm1) then
        ierr = 106; errmsg = 'Dimension siglay mismatch in forcing file: ' // trim(mgr%files(f))
        st = nf90_close(ncid); deallocate(file_nt); return
      end if
      st = nf90_inq_dimid(ncid, 'siglev', dimid); if (st == nf90_noerr) st = nf90_inquire_dimension(ncid, dimid, len=dslev)
      if (st /= nf90_noerr .or. dslev /= mesh%kb) then
        ierr = 106; errmsg = 'Dimension siglev mismatch in forcing file: ' // trim(mgr%files(f))
        st = nf90_close(ncid); deallocate(file_nt); return
      end if

      st = nf90_inq_dimid(ncid, 'time', dimid);   if (st == nf90_noerr) st = nf90_inquire_dimension(ncid, dimid, len=nt)
      if (st /= nf90_noerr .or. nt < 1) then
        ierr = 107; errmsg = 'Missing or empty time dimension in forcing file: ' // trim(mgr%files(f))
        st = nf90_close(ncid); deallocate(file_nt); return
      end if
      file_nt(f) = nt
      total_raw  = total_raw + nt

      ! Verify required variables exist in every forcing file
      call check_var_exists(ncid, 'zeta', mgr%files(f), ierr, errmsg)
      if (ierr == 0) call check_var_exists(ncid, 'u', mgr%files(f), ierr, errmsg)
      if (ierr == 0) call check_var_exists(ncid, 'v', mgr%files(f), ierr, errmsg)
      if (ierr == 0 .and. trim(mgr%vertical_vel_var) /= 'none') then
        call check_var_exists(ncid, trim(mgr%vertical_vel_var), mgr%files(f), ierr, errmsg)
      end if
      if (ierr == 0 .and. mgr%need_kh)   call check_var_exists(ncid, trim(mgr%diff_var), mgr%files(f), ierr, errmsg)
      if (ierr == 0 .and. mgr%need_temp) call check_var_exists(ncid, 'temp', mgr%files(f), ierr, errmsg)
      if (ierr == 0 .and. mgr%need_sal)  call check_var_exists(ncid, 'salinity', mgr%files(f), ierr, errmsg)
      if (ierr == 0 .and. mgr%need_wet)  call check_var_exists(ncid, 'wet_cells', mgr%files(f), ierr, errmsg)

      st = nf90_close(ncid)
      if (ierr /= 0) then
        deallocate(file_nt)
        return
      end if
    end do

    ! Pass 2: read timestamps (Itime + Itime2, or fallback to time) from each file
    allocate(raw(total_raw))
    k = 0
    do f = 1, mgr%nfiles
      nt = file_nt(f)
      st = nf90_open(trim(mgr%files(f)), nf90_nowrite, ncid)
      if (st /= nf90_noerr) then
        ierr = 108; errmsg = 'Failed to reopen forcing file: ' // trim(mgr%files(f))
        deallocate(file_nt, raw); return
      end if

      has_itime = (nf90_inq_varid(ncid, 'Itime', vid_it) == nf90_noerr) .and. &
                  (nf90_inq_varid(ncid, 'Itime2', vid_it2) == nf90_noerr)

      allocate(t_tmp(nt))
      if (has_itime) then
        allocate(itime(nt), itime2(nt))
        st = nf90_get_var(ncid, vid_it,  itime)
        if (st == nf90_noerr) st = nf90_get_var(ncid, vid_it2, itime2)
        if (st /= nf90_noerr) then
          ierr = 109; errmsg = 'Error reading Itime/Itime2 in ' // trim(mgr%files(f))
          deallocate(itime, itime2, t_tmp, file_nt, raw); st = nf90_close(ncid); return
        end if
        do dm = 1, nt
          t_tmp(dm) = itime_to_mjd(itime(dm), itime2(dm))
        end do
        deallocate(itime, itime2)
      else
        st = nf90_inq_varid(ncid, 'time', vid_t)
        if (st /= nf90_noerr) then
          ierr = 109; errmsg = 'Neither Itime/Itime2 nor time variable found in ' // trim(mgr%files(f))
          deallocate(t_tmp, file_nt, raw); st = nf90_close(ncid); return
        end if
        st = nf90_get_var(ncid, vid_t, t_tmp)
        if (st /= nf90_noerr) then
          ierr = 109; errmsg = 'Error reading time in ' // trim(mgr%files(f))
          deallocate(t_tmp, file_nt, raw); st = nf90_close(ncid); return
        end if
      end if
      st = nf90_close(ncid)

      ! Verify strictly increasing timestamps within each file
      do dm = 2, nt
        if (t_tmp(dm) <= t_tmp(dm-1) + time_tol_days) then
          ierr = 111
          errmsg = 'Non-increasing timestamps detected inside forcing file: ' // trim(mgr%files(f))
          deallocate(t_tmp, file_nt, raw); return
        end if
      end do

      do dm = 1, nt
        k = k + 1
        raw(k)%file_idx = f
        raw(k)%rec_idx  = dm
        raw(k)%t_mjd    = t_tmp(dm)
      end do
      deallocate(t_tmp)
    end do
    deallocate(file_nt)

    ! Sort chronologically ascending; tie-break overlaps by file_idx ascending so later-listed file comes last
    do k = 2, total_raw
      key = raw(k)
      dm  = k - 1
      do while (dm >= 1)
        if (raw(dm)%t_mjd < key%t_mjd - time_tol_days) exit
        if (abs(raw(dm)%t_mjd - key%t_mjd) <= time_tol_days .and. raw(dm)%file_idx <= key%file_idx) exit
        raw(dm + 1) = raw(dm)
        dm = dm - 1
      end do
      raw(dm + 1) = key
    end do

    ! Deduplicate overlapping timestamps (keep the later-listed file's record)
    mgr%n_overlaps_skipped = 0
    n_unique = 1
    do k = 2, total_raw
      if (abs(raw(k)%t_mjd - raw(n_unique)%t_mjd) <= time_tol_days) then
        raw(n_unique) = raw(k)  ! overwrite with later-listed file
        mgr%n_overlaps_skipped = mgr%n_overlaps_skipped + 1
      else
        n_unique = n_unique + 1
        raw(n_unique) = raw(k)
      end if
    end do

    mgr%nrec = n_unique
    allocate(mgr%timeline(n_unique))
    mgr%timeline(1:n_unique) = raw(1:n_unique)
    deallocate(raw)

    if (mgr%nrec < 2) then
      ierr = 112; errmsg = 'Forcing timeline must contain at least 2 distinct timestamps'; return
    end if

    ! Coverage check against requested tracking window
    if (cfg%dir_sign > zero) then
      t_req_min = cfg%start_mjd
      t_req_max = cfg%start_mjd + cfg%duration_hours / 24.0_dp
    else
      t_req_min = cfg%start_mjd - cfg%duration_hours / 24.0_dp
      t_req_max = cfg%start_mjd
    end if

    if (mgr%timeline(1)%t_mjd > t_req_min + time_tol_days .or. &
        mgr%timeline(mgr%nrec)%t_mjd < t_req_max - time_tol_days) then
      ierr = 113
      write(errmsg, '(A,F12.4,A,F12.4,A,F12.4,A,F12.4,A)') &
        'Forcing timeline [', mgr%timeline(1)%t_mjd, ', ', mgr%timeline(mgr%nrec)%t_mjd, &
        '] does not cover requested window [', t_req_min, ', ', t_req_max, ']'
      return
    end if

    ! Interior gap check across intervals strictly intersecting (t_req_min, t_req_max)
    n_active_dt = 0
    do k = 1, mgr%nrec - 1
      if (mgr%timeline(k+1)%t_mjd > t_req_min + time_tol_days .and. &
          mgr%timeline(k)%t_mjd   < t_req_max - time_tol_days) then
        n_active_dt = n_active_dt + 1
      end if
    end do

    if (n_active_dt >= 1) then
      allocate(dt_active(n_active_dt))
      dm = 0
      do k = 1, mgr%nrec - 1
        if (mgr%timeline(k+1)%t_mjd > t_req_min + time_tol_days .and. &
            mgr%timeline(k)%t_mjd   < t_req_max - time_tol_days) then
          dm = dm + 1
          dt_active(dm) = (mgr%timeline(k+1)%t_mjd - mgr%timeline(k)%t_mjd) * 24.0_dp
        end if
      end do

      if (cfg%max_forcing_gap_hours > zero) then
        max_allowed_gap = cfg%max_forcing_gap_hours + 1.0e-6_dp
      else
        ! Auto mode: compute median interval and reject > 2 * median
        call sort_real_asc(dt_active)
        dt_med = dt_active((n_active_dt + 1) / 2)
        max_allowed_gap = 2.0_dp * dt_med + 1.0e-6_dp
      end if

      do k = 1, n_active_dt
        dt_hr = dt_active(k)
        if (dt_hr > max_allowed_gap) then
          ierr = 114
          write(errmsg, '(A,F10.4,A,F10.4,A)') &
            'Interior forcing time gap detected (', dt_hr, ' h > max allowed ', max_allowed_gap, ' h)'
          deallocate(dt_active)
          return
        end if
      end do
      deallocate(dt_active)
    end if
  end subroutine init_forcing

  subroutine sort_real_asc(a)
    real(dp), intent(inout) :: a(:)
    integer  :: i, j
    real(dp) :: key

    do i = 2, size(a)
      key = a(i)
      j = i - 1
      do while (j >= 1)
        if (a(j) <= key) exit
        a(j+1) = a(j)
        j = j - 1
      end do
      a(j+1) = key
    end do
  end subroutine sort_real_asc

  subroutine locate_initial_bracket(mgr, t_start_mjd, dir_sign, idx_a, idx_b)
    type(forcing_mgr_t), intent(in)  :: mgr
    real(dp),            intent(in)  :: t_start_mjd
    real(dp),            intent(in)  :: dir_sign
    integer,             intent(out) :: idx_a, idx_b

    integer :: lo, hi, mid

    ! Binary search for largest index k with timeline(k)%t_mjd <= t_start_mjd + tol
    lo = 1
    hi = mgr%nrec
    do while (hi - lo > 1)
      mid = (lo + hi) / 2
      if (mgr%timeline(mid)%t_mjd <= t_start_mjd + time_tol_days) then
        lo = mid
      else
        hi = mid
      end if
    end do

    if (dir_sign > zero) then
      ! Forward: frame_a <= t_start < frame_b
      if (lo == mgr%nrec) lo = mgr%nrec - 1
      if (abs(mgr%timeline(hi)%t_mjd - t_start_mjd) <= time_tol_days .and. hi < mgr%nrec) then
        idx_a = hi
        idx_b = hi + 1
      else
        idx_a = lo
        idx_b = lo + 1
      end if
    else
      ! Backward: frame_a >= t_start > frame_b
      if (abs(mgr%timeline(lo)%t_mjd - t_start_mjd) <= time_tol_days) then
        if (lo > 1) then
          idx_a = lo
          idx_b = lo - 1
        else
          idx_a = 2
          idx_b = 1
        end if
      else
        idx_a = hi
        idx_b = hi - 1
      end if
    end if
  end subroutine locate_initial_bracket

  subroutine get_cached_ncid(mgr, file_idx, ncid, ierr, errmsg)
    type(forcing_mgr_t), intent(inout) :: mgr
    integer,             intent(in)    :: file_idx
    integer,             intent(out)   :: ncid
    integer,             intent(out)   :: ierr
    character(len=*),    intent(out)   :: errmsg

    integer :: slot, st

    ierr = 0; errmsg = ''; ncid = -1

    do slot = 1, 2
      if (mgr%cache_file_idx(slot) == file_idx .and. mgr%cache_ncid(slot) >= 0) then
        ncid = mgr%cache_ncid(slot)
        return
      end if
    end do

    slot = mgr%cache_next
    mgr%cache_next = 3 - slot

    if (mgr%cache_ncid(slot) >= 0) then
      st = nf90_close(mgr%cache_ncid(slot))
      mgr%cache_ncid(slot)     = -1
      mgr%cache_file_idx(slot) = 0
    end if

    st = nf90_open(trim(mgr%files(file_idx)), nf90_nowrite, ncid)
    if (st /= nf90_noerr) then
      ierr = 120
      errmsg = 'Failed to open forcing file ' // trim(mgr%files(file_idx)) // ': ' // trim(nf90_strerror(st))
      return
    end if
    mgr%cache_file_idx(slot) = file_idx
    mgr%cache_ncid(slot)     = ncid
  end subroutine get_cached_ncid

  subroutine alloc_forcing_frame(mgr, mesh, frame)
    type(forcing_mgr_t),   intent(in)    :: mgr
    type(mesh_t),          intent(in)    :: mesh
    type(forcing_frame_t), intent(inout) :: frame

    logical :: shape_ok

    shape_ok = allocated(frame%zeta)
    if (shape_ok) shape_ok = (size(frame%zeta) == mesh%m)
    if (shape_ok .and. allocated(frame%u)) then
      shape_ok = (size(frame%u, 1) == mesh%n .and. size(frame%u, 2) == mesh%kbm1)
    else
      shape_ok = .false.
    end if
    if (.not. shape_ok) call free_forcing_frame(frame)

    if (.not. allocated(frame%zeta)) then
      allocate(frame%zeta(mesh%m)); frame%zeta = zero
    end if
    if (.not. allocated(frame%u)) then
      allocate(frame%u(mesh%n, mesh%kbm1)); frame%u = zero
    end if
    if (.not. allocated(frame%v)) then
      allocate(frame%v(mesh%n, mesh%kbm1)); frame%v = zero
    end if
    if (trim(mgr%vertical_vel_var) == 'omega' .and. .not. allocated(frame%omega)) then
      allocate(frame%omega(mesh%m, mesh%kb)); frame%omega = zero
    end if
    if (trim(mgr%vertical_vel_var) == 'ww' .and. .not. allocated(frame%ww)) then
      allocate(frame%ww(mesh%n, mesh%kbm1)); frame%ww = zero
    end if
    if (mgr%need_kh .and. .not. allocated(frame%kh)) then
      allocate(frame%kh(mesh%m, mesh%kb)); frame%kh = zero
    end if
    if (mgr%need_temp .and. .not. allocated(frame%temp)) then
      allocate(frame%temp(mesh%m, mesh%kbm1)); frame%temp = zero
    end if
    if (mgr%need_sal .and. .not. allocated(frame%salinity)) then
      allocate(frame%salinity(mesh%m, mesh%kbm1)); frame%salinity = zero
    end if
    if (mgr%need_wet .and. .not. allocated(frame%wet_cells)) then
      allocate(frame%wet_cells(mesh%n)); frame%wet_cells = 1
    end if
  end subroutine alloc_forcing_frame

  subroutine read_forcing_frame(mgr, mesh, timeline_idx, frame, ierr, errmsg)
    type(forcing_mgr_t),   intent(inout) :: mgr
    type(mesh_t),          intent(in)    :: mesh
    integer,               intent(in)    :: timeline_idx
    type(forcing_frame_t), intent(inout) :: frame
    integer,               intent(out)   :: ierr
    character(len=*),      intent(out)   :: errmsg

    integer :: fidx, ridx, ncid, vid, st

    ierr   = 0
    errmsg = ''
    if (timeline_idx < 1 .or. timeline_idx > mgr%nrec) then
      ierr = 121; errmsg = 'timeline_idx out of bounds'; return
    end if

    call alloc_forcing_frame(mgr, mesh, frame)

    fidx = mgr%timeline(timeline_idx)%file_idx
    ridx = mgr%timeline(timeline_idx)%rec_idx
    frame%t_mjd        = mgr%timeline(timeline_idx)%t_mjd
    frame%timeline_idx = timeline_idx

    call get_cached_ncid(mgr, fidx, ncid, ierr, errmsg)
    if (ierr /= 0) return

    ! zeta(node, time)
    st = nf90_inq_varid(ncid, 'zeta', vid)
    if (st == nf90_noerr) st = nf90_get_var(ncid, vid, frame%zeta, start=[1, ridx], count=[mesh%m, 1])
    if (st /= nf90_noerr) then
      ierr = 122; errmsg = 'Error reading zeta: ' // trim(nf90_strerror(st)); return
    end if

    ! u(nele, siglay, time), v(nele, siglay, time)
    st = nf90_inq_varid(ncid, 'u', vid)
    if (st == nf90_noerr) st = nf90_get_var(ncid, vid, frame%u, &
                                            start=[1, 1, ridx], count=[mesh%n, mesh%kbm1, 1])
    if (st /= nf90_noerr) then
      ierr = 123; errmsg = 'Error reading u: ' // trim(nf90_strerror(st)); return
    end if

    st = nf90_inq_varid(ncid, 'v', vid)
    if (st == nf90_noerr) st = nf90_get_var(ncid, vid, frame%v, &
                                            start=[1, 1, ridx], count=[mesh%n, mesh%kbm1, 1])
    if (st /= nf90_noerr) then
      ierr = 124; errmsg = 'Error reading v: ' // trim(nf90_strerror(st)); return
    end if

    ! Vertical velocity: omega(node, siglev, time) or ww(nele, siglay, time)
    if (trim(mgr%vertical_vel_var) == 'omega') then
      st = nf90_inq_varid(ncid, 'omega', vid)
      if (st == nf90_noerr) st = nf90_get_var(ncid, vid, frame%omega, &
                                              start=[1, 1, ridx], count=[mesh%m, mesh%kb, 1])
      if (st /= nf90_noerr) then
        ierr = 125; errmsg = 'Error reading omega: ' // trim(nf90_strerror(st)); return
      end if
    else if (trim(mgr%vertical_vel_var) == 'ww') then
      st = nf90_inq_varid(ncid, 'ww', vid)
      if (st == nf90_noerr) st = nf90_get_var(ncid, vid, frame%ww, &
                                              start=[1, 1, ridx], count=[mesh%n, mesh%kbm1, 1])
      if (st /= nf90_noerr) then
        ierr = 126; errmsg = 'Error reading ww: ' // trim(nf90_strerror(st)); return
      end if
    end if

    ! Optional kh/km(node, siglev, time)
    if (mgr%need_kh) then
      st = nf90_inq_varid(ncid, trim(mgr%diff_var), vid)
      if (st == nf90_noerr) st = nf90_get_var(ncid, vid, frame%kh, &
                                              start=[1, 1, ridx], count=[mesh%m, mesh%kb, 1])
      if (st /= nf90_noerr) then
        ierr = 127; errmsg = 'Error reading ' // trim(mgr%diff_var) // ': ' // trim(nf90_strerror(st)); return
      end if
    end if

    ! Optional temp(node, siglay, time)
    if (mgr%need_temp) then
      st = nf90_inq_varid(ncid, 'temp', vid)
      if (st == nf90_noerr) st = nf90_get_var(ncid, vid, frame%temp, &
                                              start=[1, 1, ridx], count=[mesh%m, mesh%kbm1, 1])
      if (st /= nf90_noerr) then
        ierr = 128; errmsg = 'Error reading temp: ' // trim(nf90_strerror(st)); return
      end if
    end if

    ! Optional salinity(node, siglay, time)
    if (mgr%need_sal) then
      st = nf90_inq_varid(ncid, 'salinity', vid)
      if (st == nf90_noerr) st = nf90_get_var(ncid, vid, frame%salinity, &
                                              start=[1, 1, ridx], count=[mesh%m, mesh%kbm1, 1])
      if (st /= nf90_noerr) then
        ierr = 129; errmsg = 'Error reading salinity: ' // trim(nf90_strerror(st)); return
      end if
    end if

    ! Optional wet_cells(nele, time)
    if (mgr%need_wet) then
      st = nf90_inq_varid(ncid, 'wet_cells', vid)
      if (st == nf90_noerr) st = nf90_get_var(ncid, vid, frame%wet_cells, &
                                              start=[1, ridx], count=[mesh%n, 1])
      if (st /= nf90_noerr) then
        ierr = 130; errmsg = 'Error reading wet_cells: ' // trim(nf90_strerror(st)); return
      end if
    end if
  end subroutine read_forcing_frame

  subroutine free_forcing_frame(frame)
    type(forcing_frame_t), intent(inout) :: frame

    if (allocated(frame%zeta))      deallocate(frame%zeta)
    if (allocated(frame%u))         deallocate(frame%u)
    if (allocated(frame%v))         deallocate(frame%v)
    if (allocated(frame%omega))     deallocate(frame%omega)
    if (allocated(frame%ww))        deallocate(frame%ww)
    if (allocated(frame%kh))        deallocate(frame%kh)
    if (allocated(frame%temp))      deallocate(frame%temp)
    if (allocated(frame%salinity))  deallocate(frame%salinity)
    if (allocated(frame%wet_cells)) deallocate(frame%wet_cells)
  end subroutine free_forcing_frame

  subroutine close_forcing(mgr)
    type(forcing_mgr_t), intent(inout) :: mgr
    integer :: slot, st

    do slot = 1, 2
      if (mgr%cache_ncid(slot) >= 0) then
        st = nf90_close(mgr%cache_ncid(slot))
        mgr%cache_ncid(slot)     = -1
        mgr%cache_file_idx(slot) = 0
      end if
    end do
    if (allocated(mgr%files))    deallocate(mgr%files)
    if (allocated(mgr%timeline)) deallocate(mgr%timeline)
    mgr%nfiles = 0
    mgr%nrec   = 0
  end subroutine close_forcing

end module mod_forcing
