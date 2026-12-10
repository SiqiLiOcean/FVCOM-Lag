module mod_mesh
  use mod_prec, only: dp, zero, one_third, tpi, deg2rad
  use netcdf
  implicit none
  private

  public :: mesh_t
  public :: load_mesh
  public :: build_topology
  public :: read_obc_file
  public :: compute_shape_coef
  public :: is_in_triangle
  public :: find_host_quick
  public :: find_host_robust
  public :: free_mesh
  public :: wrap_dlon

  type :: mesh_t
    integer :: m = 0             ! Number of nodes
    integer :: n = 0             ! Number of elements
    integer :: kb = 0            ! Number of sigma levels (siglev)
    integer :: kbm1 = 0          ! Number of sigma layers (siglay)
    integer :: kbm2 = 0          ! kb - 2
    integer :: mx_nbr_elem = 0   ! Max elements surrounding any node
    logical :: is_spherical = .false.

    real(dp) :: vxmin = zero
    real(dp) :: vymin = zero

    real(dp), allocatable :: vx(:), vy(:)       ! (0:m) shifted model coords
    real(dp), allocatable :: xc(:), yc(:)       ! (0:n) shifted element centers
    real(dp), allocatable :: h(:)               ! (0:m) bathymetry (m, positive down)

    real(dp), allocatable :: z(:,:), zz(:,:), dz(:,:), dzz(:,:)       ! (0:m, kb)
    real(dp), allocatable :: z1(:,:), zz1(:,:), dz1(:,:), dzz1(:,:)   ! (0:n, kb)

    integer,  allocatable :: nv(:,:)            ! (0:n, 4)
    integer,  allocatable :: nbe(:,:)           ! (0:n, 3)
    integer,  allocatable :: ntve(:)            ! (0:m)
    integer,  allocatable :: nbve(:,:)          ! (m, mx_nbr_elem)
    integer,  allocatable :: nbvt(:,:)          ! (m, mx_nbr_elem)
    integer,  allocatable :: isonb(:)           ! (0:m) 0=interior, 1=solid, 2=open
    integer,  allocatable :: isbce(:)           ! (0:n) 0=interior, 1=solid, 2=open

    real(dp), allocatable :: a1u(:,:), a2u(:,:) ! (0:n, 4)
    real(dp), allocatable :: aw0(:,:), awx(:,:), awy(:,:) ! (0:n, 3)
  end type mesh_t

contains

  pure real(dp) function wrap_dlon(dlon) result(d)
    real(dp), intent(in) :: dlon
    d = dlon
    if (d > 180.0_dp) then
      d = d - 360.0_dp
    else if (d < -180.0_dp) then
      d = d + 360.0_dp
    end if
  end function wrap_dlon

  subroutine load_mesh(ncfile, is_spherical, obc_file, mesh, ierr, errmsg)
    character(len=*), intent(in)  :: ncfile
    logical,          intent(in)  :: is_spherical
    character(len=*), intent(in)  :: obc_file
    type(mesh_t),     intent(out) :: mesh
    integer,          intent(out) :: ierr
    character(len=*), intent(out) :: errmsg

    integer :: ncid, status, dimid, varid, i, k
    integer :: vid_a1u, vid_a2u, vid_aw0, vid_awx, vid_awy
    integer, allocatable :: obc_nodes(:)
    integer, allocatable :: nv_raw(:,:)
    logical :: has_nc_shape

    ierr   = 0
    errmsg = ''
    mesh%is_spherical = is_spherical

    status = nf90_open(trim(ncfile), nf90_nowrite, ncid)
    if (status /= nf90_noerr) then
      ierr = 1
      errmsg = 'Failed to open mesh NetCDF ' // trim(ncfile) // ': ' // trim(nf90_strerror(status))
      return
    end if

    call get_dim_len(ncid, 'node',   mesh%m,    ierr, errmsg); if (ierr /= 0) goto 900
    call get_dim_len(ncid, 'nele',   mesh%n,    ierr, errmsg); if (ierr /= 0) goto 900
    call get_dim_len(ncid, 'siglay', mesh%kbm1, ierr, errmsg); if (ierr /= 0) goto 900
    call get_dim_len(ncid, 'siglev', mesh%kb,   ierr, errmsg); if (ierr /= 0) goto 900
    mesh%kbm2 = max(mesh%kb - 2, 0)

    if (mesh%kb /= mesh%kbm1 + 1) then
      ierr = 2
      errmsg = 'Invalid sigma dimensions: expected siglev == siglay + 1'
      goto 900
    end if

    allocate(mesh%vx(0:mesh%m), mesh%vy(0:mesh%m))
    allocate(mesh%xc(0:mesh%n), mesh%yc(0:mesh%n))
    allocate(mesh%h(0:mesh%m))
    allocate(mesh%nv(0:mesh%n, 4))
    allocate(mesh%z(0:mesh%m, mesh%kb),    mesh%zz(0:mesh%m, mesh%kb))
    allocate(mesh%dz(0:mesh%m, mesh%kb),   mesh%dzz(0:mesh%m, mesh%kb))
    allocate(mesh%z1(0:mesh%n, mesh%kb),   mesh%zz1(0:mesh%n, mesh%kb))
    allocate(mesh%dz1(0:mesh%n, mesh%kb),  mesh%dzz1(0:mesh%n, mesh%kb))
    mesh%vx = zero; mesh%vy = zero; mesh%xc = zero; mesh%yc = zero; mesh%h = zero
    mesh%nv = 0
    mesh%z = zero; mesh%zz = zero; mesh%dz = zero; mesh%dzz = zero
    mesh%z1 = zero; mesh%zz1 = zero; mesh%dz1 = zero; mesh%dzz1 = zero

    if (is_spherical) then
      call read_1d_dp(ncid, 'lon',  mesh%vx(1:mesh%m), ierr, errmsg); if (ierr /= 0) goto 900
      call read_1d_dp(ncid, 'lat',  mesh%vy(1:mesh%m), ierr, errmsg); if (ierr /= 0) goto 900
      call read_1d_dp(ncid, 'lonc', mesh%xc(1:mesh%n), ierr, errmsg); if (ierr /= 0) goto 900
      call read_1d_dp(ncid, 'latc', mesh%yc(1:mesh%n), ierr, errmsg); if (ierr /= 0) goto 900
      where (mesh%vx(1:mesh%m) < zero) mesh%vx(1:mesh%m) = mesh%vx(1:mesh%m) + 360.0_dp
      where (mesh%xc(1:mesh%n) < zero) mesh%xc(1:mesh%n) = mesh%xc(1:mesh%n) + 360.0_dp
      mesh%vxmin = zero
      mesh%vymin = zero
    else
      call read_1d_dp(ncid, 'x',  mesh%vx(1:mesh%m), ierr, errmsg); if (ierr /= 0) goto 900
      call read_1d_dp(ncid, 'y',  mesh%vy(1:mesh%m), ierr, errmsg); if (ierr /= 0) goto 900
      call read_1d_dp(ncid, 'xc', mesh%xc(1:mesh%n), ierr, errmsg); if (ierr /= 0) goto 900
      call read_1d_dp(ncid, 'yc', mesh%yc(1:mesh%n), ierr, errmsg); if (ierr /= 0) goto 900
      mesh%vxmin = minval(mesh%vx(1:mesh%m))
      mesh%vymin = minval(mesh%vy(1:mesh%m))
      mesh%vx(1:mesh%m) = mesh%vx(1:mesh%m) - mesh%vxmin
      mesh%vy(1:mesh%m) = mesh%vy(1:mesh%m) - mesh%vymin
      mesh%xc(1:mesh%n) = mesh%xc(1:mesh%n) - mesh%vxmin
      mesh%yc(1:mesh%n) = mesh%yc(1:mesh%n) - mesh%vymin
    end if

    ! Read nv(nele, 3) in Fortran order (NetCDF C dims: (three, nele))
    status = nf90_inq_varid(ncid, 'nv', varid)
    if (status /= nf90_noerr) then
      ierr = 3; errmsg = 'Missing variable nv in ' // trim(ncfile); goto 900
    end if
    allocate(nv_raw(mesh%n, 3))
    status = nf90_get_var(ncid, varid, nv_raw)
    if (status /= nf90_noerr) then
      deallocate(nv_raw)
      ierr = 4; errmsg = 'Error reading nv: ' // trim(nf90_strerror(status)); goto 900
    end if
    mesh%nv(1:mesh%n, 1:3) = nv_raw(1:mesh%n, 1:3)
    mesh%nv(1:mesh%n, 4)   = nv_raw(1:mesh%n, 1)
    deallocate(nv_raw)

    ! Read bathymetry h(node)
    call read_1d_dp(ncid, 'h', mesh%h(1:mesh%m), ierr, errmsg); if (ierr /= 0) goto 900

    ! Read siglev(node, siglev) in Fortran order (NetCDF C dims: (siglev, node))
    status = nf90_inq_varid(ncid, 'siglev', varid)
    if (status /= nf90_noerr) then
      ierr = 5; errmsg = 'Missing variable siglev in ' // trim(ncfile); goto 900
    end if
    status = nf90_get_var(ncid, varid, mesh%z(1:mesh%m, 1:mesh%kb))
    if (status /= nf90_noerr) then
      ierr = 6; errmsg = 'Error reading siglev: ' // trim(nf90_strerror(status)); goto 900
    end if

    ! Compute vertical layer metrics
    do k = 1, mesh%kbm1
      mesh%zz(1:mesh%m, k) = 0.5_dp * (mesh%z(1:mesh%m, k) + mesh%z(1:mesh%m, k+1))
      mesh%dz(1:mesh%m, k) = mesh%z(1:mesh%m, k) - mesh%z(1:mesh%m, k+1)
    end do
    if (mesh%kbm2 >= 1) then
      mesh%zz(1:mesh%m, mesh%kb) = 2.0_dp * mesh%zz(1:mesh%m, mesh%kbm1) - mesh%zz(1:mesh%m, mesh%kbm2)
      do k = 1, mesh%kbm2
        mesh%dzz(1:mesh%m, k) = mesh%zz(1:mesh%m, k) - mesh%zz(1:mesh%m, k+1)
      end do
    else
      mesh%zz(1:mesh%m, mesh%kb) = mesh%z(1:mesh%m, mesh%kb)
    end if
    mesh%dzz(1:mesh%m, mesh%kbm1) = zero
    mesh%dz(1:mesh%m,  mesh%kb)   = zero

    do i = 1, mesh%n
      mesh%z1(i, :)   = one_third * (mesh%z(mesh%nv(i,1), :)   + mesh%z(mesh%nv(i,2), :)   + mesh%z(mesh%nv(i,3), :))
      mesh%zz1(i, :)  = one_third * (mesh%zz(mesh%nv(i,1), :)  + mesh%zz(mesh%nv(i,2), :)  + mesh%zz(mesh%nv(i,3), :))
      mesh%dz1(i, :)  = one_third * (mesh%dz(mesh%nv(i,1), :)  + mesh%dz(mesh%nv(i,2), :)  + mesh%dz(mesh%nv(i,3), :))
      mesh%dzz1(i, :) = one_third * (mesh%dzz(mesh%nv(i,1), :) + mesh%dzz(mesh%nv(i,2), :) + mesh%dzz(mesh%nv(i,3), :))
    end do

    ! Read optional OBC file
    if (len_trim(obc_file) > 0) then
      call read_obc_file(obc_file, mesh%m, obc_nodes, ierr, errmsg)
      if (ierr /= 0) goto 900
    else
      allocate(obc_nodes(0))
    end if

    ! Build O(N) topology and classify boundaries
    call build_topology(mesh, obc_nodes)
    deallocate(obc_nodes)

    ! Shape coefficients: NetCDF variables if present, otherwise auto-compute via shape_coef_gcn
    has_nc_shape = (nf90_inq_varid(ncid, 'a1u', vid_a1u) == nf90_noerr) .and. &
                   (nf90_inq_varid(ncid, 'a2u', vid_a2u) == nf90_noerr) .and. &
                   (nf90_inq_varid(ncid, 'aw0', vid_aw0) == nf90_noerr) .and. &
                   (nf90_inq_varid(ncid, 'awx', vid_awx) == nf90_noerr) .and. &
                   (nf90_inq_varid(ncid, 'awy', vid_awy) == nf90_noerr)
    if (has_nc_shape) then
      allocate(mesh%a1u(0:mesh%n, 4), mesh%a2u(0:mesh%n, 4))
      allocate(mesh%aw0(0:mesh%n, 3), mesh%awx(0:mesh%n, 3), mesh%awy(0:mesh%n, 3))
      mesh%a1u = zero; mesh%a2u = zero; mesh%aw0 = zero; mesh%awx = zero; mesh%awy = zero
      status = nf90_get_var(ncid, vid_a1u, mesh%a1u(1:mesh%n, 1:4))
      status = nf90_get_var(ncid, vid_a2u, mesh%a2u(1:mesh%n, 1:4))
      status = nf90_get_var(ncid, vid_aw0, mesh%aw0(1:mesh%n, 1:3))
      status = nf90_get_var(ncid, vid_awx, mesh%awx(1:mesh%n, 1:3))
      status = nf90_get_var(ncid, vid_awy, mesh%awy(1:mesh%n, 1:3))
    else
      call compute_shape_coef(mesh)
    end if

900 continue
    dimid = nf90_close(ncid)
  end subroutine load_mesh

  subroutine get_dim_len(ncid, dname, dlen, ierr, errmsg)
    integer,          intent(in)  :: ncid
    character(len=*), intent(in)  :: dname
    integer,          intent(out) :: dlen, ierr
    character(len=*), intent(out) :: errmsg
    integer :: status, dimid

    dlen = 0
    status = nf90_inq_dimid(ncid, trim(dname), dimid)
    if (status /= nf90_noerr) then
      ierr = 10; errmsg = 'Missing dimension ' // trim(dname); return
    end if
    status = nf90_inquire_dimension(ncid, dimid, len=dlen)
    if (status /= nf90_noerr) then
      ierr = 11; errmsg = 'Error inquiring dimension ' // trim(dname); return
    end if
  end subroutine get_dim_len

  subroutine read_1d_dp(ncid, vname, arr, ierr, errmsg)
    integer,          intent(in)  :: ncid
    character(len=*), intent(in)  :: vname
    real(dp),         intent(out) :: arr(:)
    integer,          intent(out) :: ierr
    character(len=*), intent(out) :: errmsg
    integer :: status, varid

    status = nf90_inq_varid(ncid, trim(vname), varid)
    if (status /= nf90_noerr) then
      ierr = 12; errmsg = 'Missing variable ' // trim(vname); return
    end if
    status = nf90_get_var(ncid, varid, arr)
    if (status /= nf90_noerr) then
      ierr = 13; errmsg = 'Error reading variable ' // trim(vname) // ': ' // trim(nf90_strerror(status)); return
    end if
  end subroutine read_1d_dp

  subroutine read_obc_file(obc_file, max_node, obc_nodes, ierr, errmsg)
    character(len=*),     intent(in)  :: obc_file
    integer,              intent(in)  :: max_node
    integer, allocatable, intent(out) :: obc_nodes(:)
    integer,              intent(out) :: ierr
    character(len=*),     intent(out) :: errmsg

    logical :: fexist
    integer :: u, ios, eq_pos, nobc, k, idx_col, nid_col, type_col
    character(len=256) :: line, rhs

    ierr   = 0
    errmsg = ''

    inquire(file=trim(obc_file), exist=fexist)
    if (.not. fexist) then
      ierr = 20; errmsg = 'OBC file does not exist: ' // trim(obc_file); return
    end if

    open(newunit=u, file=trim(obc_file), status='old', action='read', iostat=ios)
    if (ios /= 0) then
      ierr = 21; errmsg = 'Failed to open OBC file: ' // trim(obc_file); return
    end if

    read(u, '(A)', iostat=ios) line
    if (ios /= 0) then
      close(u); ierr = 22; errmsg = 'Empty OBC file: ' // trim(obc_file); return
    end if

    eq_pos = index(line, '=')
    if (eq_pos > 0) then
      rhs = adjustl(line(eq_pos+1:))
    else
      ! Fallback: take last token on line 1
      rhs = trim(line)
      k = len_trim(rhs)
      do while (k > 0)
        if (rhs(k:k) == ' ' .or. rhs(k:k) == achar(9)) exit
        k = k - 1
      end do
      rhs = adjustl(rhs(k+1:))
    end if

    read(rhs, *, iostat=ios) nobc
    if (ios /= 0 .or. nobc < 0) then
      close(u); ierr = 23; errmsg = 'Cannot parse OBC node count from header: ' // trim(line); return
    end if

    allocate(obc_nodes(nobc))
    do k = 1, nobc
      read(u, *, iostat=ios) idx_col, nid_col, type_col
      if (ios /= 0) then
        close(u); deallocate(obc_nodes)
        ierr = 24; errmsg = 'Unexpected EOF or format error in OBC file'; return
      end if
      if (nid_col < 1 .or. nid_col > max_node) then
        close(u); deallocate(obc_nodes)
        ierr = 25; errmsg = 'OBC node ID out of mesh range [1, M]'; return
      end if
      obc_nodes(k) = nid_col
    end do

    close(u)
  end subroutine read_obc_file

  subroutine build_topology(mesh, obc_nodes)
    type(mesh_t),      intent(inout) :: mesh
    integer, optional, intent(in)    :: obc_nodes(:)

    integer :: i, k, n1, n2, n3, j1, j2, j3, e1, e2, e3
    integer, allocatable :: cnt(:)

    if (allocated(mesh%nbe))   deallocate(mesh%nbe)
    if (allocated(mesh%ntve))  deallocate(mesh%ntve)
    if (allocated(mesh%nbve))  deallocate(mesh%nbve)
    if (allocated(mesh%nbvt))  deallocate(mesh%nbvt)
    if (allocated(mesh%isonb)) deallocate(mesh%isonb)
    if (allocated(mesh%isbce)) deallocate(mesh%isbce)

    allocate(mesh%nbe(0:mesh%n, 3))
    allocate(mesh%ntve(0:mesh%m))
    allocate(mesh%isonb(0:mesh%m))
    allocate(mesh%isbce(0:mesh%n))
    mesh%nbe   = 0
    mesh%ntve  = 0
    mesh%isonb = 0
    mesh%isbce = 0

    ! Pass 1: O(N) count elements surrounding each node
    do i = 1, mesh%n
      n1 = mesh%nv(i, 1); n2 = mesh%nv(i, 2); n3 = mesh%nv(i, 3)
      mesh%ntve(n1) = mesh%ntve(n1) + 1
      mesh%ntve(n2) = mesh%ntve(n2) + 1
      mesh%ntve(n3) = mesh%ntve(n3) + 1
    end do
    mesh%mx_nbr_elem = maxval(mesh%ntve(1:mesh%m))

    allocate(mesh%nbve(mesh%m, mesh%mx_nbr_elem))
    allocate(mesh%nbvt(mesh%m, mesh%mx_nbr_elem))
    mesh%nbve = 0
    mesh%nbvt = 0

    ! Pass 2: O(N) populate node-to-element adjacency
    allocate(cnt(mesh%m))
    cnt = 0
    do i = 1, mesh%n
      n1 = mesh%nv(i, 1); cnt(n1) = cnt(n1) + 1; mesh%nbve(n1, cnt(n1)) = i; mesh%nbvt(n1, cnt(n1)) = 1
      n2 = mesh%nv(i, 2); cnt(n2) = cnt(n2) + 1; mesh%nbve(n2, cnt(n2)) = i; mesh%nbvt(n2, cnt(n2)) = 2
      n3 = mesh%nv(i, 3); cnt(n3) = cnt(n3) + 1; mesh%nbve(n3, cnt(n3)) = i; mesh%nbvt(n3, cnt(n3)) = 3
    end do
    deallocate(cnt)

    ! Pass 3: O(N) element neighbor table NBE(i, 1:3)
    ! Edge opposite vertex 1 is (n2, n3) -> nbe(i, 1)
    ! Edge opposite vertex 2 is (n3, n1) -> nbe(i, 2)
    ! Edge opposite vertex 3 is (n1, n2) -> nbe(i, 3)
    do i = 1, mesh%n
      n1 = mesh%nv(i, 1); n2 = mesh%nv(i, 2); n3 = mesh%nv(i, 3)

      outer12: do j1 = 1, mesh%ntve(n1)
        e1 = mesh%nbve(n1, j1)
        if (e1 == i) cycle
        do j2 = 1, mesh%ntve(n2)
          if (mesh%nbve(n2, j2) == e1) then
            mesh%nbe(i, 3) = e1
            exit outer12
          end if
        end do
      end do outer12

      outer23: do j2 = 1, mesh%ntve(n2)
        e2 = mesh%nbve(n2, j2)
        if (e2 == i) cycle
        do j3 = 1, mesh%ntve(n3)
          if (mesh%nbve(n3, j3) == e2) then
            mesh%nbe(i, 1) = e2
            exit outer23
          end if
        end do
      end do outer23

      outer31: do j1 = 1, mesh%ntve(n1)
        e3 = mesh%nbve(n1, j1)
        if (e3 == i) cycle
        do j3 = 1, mesh%ntve(n3)
          if (mesh%nbve(n3, j3) == e3) then
            mesh%nbe(i, 2) = e3
            exit outer31
          end if
        end do
      end do outer31
    end do

    ! Mark all boundary edges/nodes as solid (1) initially
    do i = 1, mesh%n
      if (min(mesh%nbe(i,1), mesh%nbe(i,2), mesh%nbe(i,3)) == 0) then
        mesh%isbce(i) = 1
        if (mesh%nbe(i, 1) == 0) then
          mesh%isonb(mesh%nv(i, 2)) = 1
          mesh%isonb(mesh%nv(i, 3)) = 1
        end if
        if (mesh%nbe(i, 2) == 0) then
          mesh%isonb(mesh%nv(i, 1)) = 1
          mesh%isonb(mesh%nv(i, 3)) = 1
        end if
        if (mesh%nbe(i, 3) == 0) then
          mesh%isonb(mesh%nv(i, 1)) = 1
          mesh%isonb(mesh%nv(i, 2)) = 1
        end if
      end if
    end do

    ! Apply open-boundary node classification (ISONB = 2) if provided
    if (present(obc_nodes)) then
      do k = 1, size(obc_nodes)
        if (obc_nodes(k) >= 1 .and. obc_nodes(k) <= mesh%m) then
          mesh%isonb(obc_nodes(k)) = 2
        end if
      end do

      ! Classify boundary elements with an open-boundary edge as ISBCE = 2
      do i = 1, mesh%n
        if (mesh%isbce(i) == 0) cycle
        if (mesh%nbe(i, 1) == 0 .and. &
            mesh%isonb(mesh%nv(i, 2)) == 2 .and. mesh%isonb(mesh%nv(i, 3)) == 2) then
          mesh%isbce(i) = 2
        else if (mesh%nbe(i, 2) == 0 .and. &
            mesh%isonb(mesh%nv(i, 1)) == 2 .and. mesh%isonb(mesh%nv(i, 3)) == 2) then
          mesh%isbce(i) = 2
        else if (mesh%nbe(i, 3) == 0 .and. &
            mesh%isonb(mesh%nv(i, 1)) == 2 .and. mesh%isonb(mesh%nv(i, 2)) == 2) then
          mesh%isbce(i) = 2
        end if
      end do
    end if
  end subroutine build_topology

  subroutine compute_shape_coef(mesh)
    ! Exact FVCOM shape_coef_gcn linear least-squares coefficients:
    !   A1U(i, 1:4), A2U(i, 1:4) for element-centered gradients (interior elements)
    !   AW0(i, 1:3), AWX(i, 1:3), AWY(i, 1:3) for nodal-to-element interpolation
    type(mesh_t), intent(inout) :: mesh

    integer  :: i, e1, e2, e3, n1, n2, n3
    real(dp) :: x1, y1, x2, y2, x3, y3, dx1, dy1, dx2, dy2, dx3, dy3
    real(dp) :: a, b, c, det, denom, coslat

    if (allocated(mesh%a1u)) deallocate(mesh%a1u)
    if (allocated(mesh%a2u)) deallocate(mesh%a2u)
    if (allocated(mesh%aw0)) deallocate(mesh%aw0)
    if (allocated(mesh%awx)) deallocate(mesh%awx)
    if (allocated(mesh%awy)) deallocate(mesh%awy)

    allocate(mesh%a1u(0:mesh%n, 4), mesh%a2u(0:mesh%n, 4))
    allocate(mesh%aw0(0:mesh%n, 3), mesh%awx(0:mesh%n, 3), mesh%awy(0:mesh%n, 3))
    mesh%a1u = zero; mesh%a2u = zero
    mesh%aw0 = zero; mesh%awx = zero; mesh%awy = zero

    do i = 1, mesh%n
      ! 1. Nodal-to-element weights AW0, AWX, AWY (all elements)
      n1 = mesh%nv(i, 1); n2 = mesh%nv(i, 2); n3 = mesh%nv(i, 3)
      if (mesh%is_spherical) then
        coslat = cos(deg2rad * mesh%yc(i))
        x1 = wrap_dlon(mesh%vx(n1) - mesh%xc(i)) * tpi * coslat
        y1 = (mesh%vy(n1) - mesh%yc(i)) * tpi
        x2 = wrap_dlon(mesh%vx(n2) - mesh%xc(i)) * tpi * coslat
        y2 = (mesh%vy(n2) - mesh%yc(i)) * tpi
        x3 = wrap_dlon(mesh%vx(n3) - mesh%xc(i)) * tpi * coslat
        y3 = (mesh%vy(n3) - mesh%yc(i)) * tpi
      else
        x1 = mesh%vx(n1) - mesh%xc(i); y1 = mesh%vy(n1) - mesh%yc(i)
        x2 = mesh%vx(n2) - mesh%xc(i); y2 = mesh%vy(n2) - mesh%yc(i)
        x3 = mesh%vx(n3) - mesh%xc(i); y3 = mesh%vy(n3) - mesh%yc(i)
      end if

      denom = (x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1)
      if (abs(denom) > 1.0e-30_dp) then
        mesh%aw0(i, 1) = (x2 * y3 - x3 * y2) / denom
        mesh%aw0(i, 2) = (x3 * y1 - x1 * y3) / denom
        mesh%aw0(i, 3) = (x1 * y2 - x2 * y1) / denom

        mesh%awx(i, 1) = (y2 - y3) / denom
        mesh%awx(i, 2) = (y3 - y1) / denom
        mesh%awx(i, 3) = (y1 - y2) / denom

        mesh%awy(i, 1) = (x3 - x2) / denom
        mesh%awy(i, 2) = (x1 - x3) / denom
        mesh%awy(i, 3) = (x2 - x1) / denom
      else
        mesh%aw0(i, 1:3) = one_third
      end if

      ! 2. Element-centered gradient weights A1U, A2U (interior elements only, matching FVCOM)
      if (mesh%isbce(i) /= 0) cycle
      e1 = mesh%nbe(i, 1); e2 = mesh%nbe(i, 2); e3 = mesh%nbe(i, 3)
      if (e1 == 0 .or. e2 == 0 .or. e3 == 0) cycle

      if (mesh%is_spherical) then
        dx1 = wrap_dlon(mesh%xc(e1) - mesh%xc(i)) * tpi * cos(deg2rad * 0.5_dp * (mesh%yc(e1) + mesh%yc(i)))
        dy1 = (mesh%yc(e1) - mesh%yc(i)) * tpi
        dx2 = wrap_dlon(mesh%xc(e2) - mesh%xc(i)) * tpi * cos(deg2rad * 0.5_dp * (mesh%yc(e2) + mesh%yc(i)))
        dy2 = (mesh%yc(e2) - mesh%yc(i)) * tpi
        dx3 = wrap_dlon(mesh%xc(e3) - mesh%xc(i)) * tpi * cos(deg2rad * 0.5_dp * (mesh%yc(e3) + mesh%yc(i)))
        dy3 = (mesh%yc(e3) - mesh%yc(i)) * tpi
      else
        dx1 = mesh%xc(e1) - mesh%xc(i); dy1 = mesh%yc(e1) - mesh%yc(i)
        dx2 = mesh%xc(e2) - mesh%xc(i); dy2 = mesh%yc(e2) - mesh%yc(i)
        dx3 = mesh%xc(e3) - mesh%xc(i); dy3 = mesh%yc(e3) - mesh%yc(i)
      end if

      a   = dx1*dx1 + dx2*dx2 + dx3*dx3
      b   = dx1*dy1 + dx2*dy2 + dx3*dy3
      c   = dy1*dy1 + dy2*dy2 + dy3*dy3
      det = a * c - b * b

      if (abs(det) > 1.0e-30_dp) then
        mesh%a1u(i, 2) = (c * dx1 - b * dy1) / det
        mesh%a1u(i, 3) = (c * dx2 - b * dy2) / det
        mesh%a1u(i, 4) = (c * dx3 - b * dy3) / det
        mesh%a1u(i, 1) = -(mesh%a1u(i, 2) + mesh%a1u(i, 3) + mesh%a1u(i, 4))

        mesh%a2u(i, 2) = (a * dy1 - b * dx1) / det
        mesh%a2u(i, 3) = (a * dy2 - b * dx2) / det
        mesh%a2u(i, 4) = (a * dy3 - b * dx3) / det
        mesh%a2u(i, 1) = -(mesh%a2u(i, 2) + mesh%a2u(i, 3) + mesh%a2u(i, 4))
      end if
    end do
  end subroutine compute_shape_coef

  pure logical function is_in_triangle(xt, yt, x0, y0, is_spherical) result(inside)
    real(dp), intent(in) :: xt(3), yt(3)
    real(dp), intent(in) :: x0, y0
    logical,  intent(in) :: is_spherical

    real(dp) :: dx21, dy21, dx01, dy01
    real(dp) :: dx13, dy13, dx03, dy03
    real(dp) :: dx32, dy32, dx02, dy02
    real(dp) :: f1, f2, f3, twice_area, eps

    if (is_spherical) then
      dx21 = wrap_dlon(xt(2) - xt(1)); dy21 = yt(2) - yt(1)
      dx01 = wrap_dlon(x0    - xt(1)); dy01 = y0    - yt(1)

      dx13 = wrap_dlon(xt(1) - xt(3)); dy13 = yt(1) - yt(3)
      dx03 = wrap_dlon(x0    - xt(3)); dy03 = y0    - yt(3)

      dx32 = wrap_dlon(xt(3) - xt(2)); dy32 = yt(3) - yt(2)
      dx02 = wrap_dlon(x0    - xt(2)); dy02 = y0    - yt(2)
    else
      dx21 = xt(2) - xt(1); dy21 = yt(2) - yt(1)
      dx01 = x0    - xt(1); dy01 = y0    - yt(1)

      dx13 = xt(1) - xt(3); dy13 = yt(1) - yt(3)
      dx03 = x0    - xt(3); dy03 = y0    - yt(3)

      dx32 = xt(3) - xt(2); dy32 = yt(3) - yt(2)
      dx02 = x0    - xt(2); dy02 = y0    - yt(2)
    end if

    f1 = dy01 * dx21 - dx01 * dy21
    f2 = dy03 * dx13 - dx03 * dy13
    f3 = dy02 * dx32 - dx02 * dy32

    twice_area = abs(dx21 * (-dy13) - (-dx13) * dy21)
    if (twice_area <= 1.0e-30_dp) then
      inside = .false.
      return
    end if
    eps = 1.0e-12_dp * twice_area

    inside = (f1 >= -eps .and. f2 >= -eps .and. f3 >= -eps) .or. &
             (f1 <=  eps .and. f2 <=  eps .and. f3 <=  eps)
  end function is_in_triangle

  subroutine find_host_quick(mesh, x, y, host, found)
    type(mesh_t), intent(in)    :: mesh
    real(dp),     intent(in)    :: x, y
    integer,      intent(inout) :: host
    logical,      intent(out)   :: found

    integer  :: ilast, j, k, ncheck, iney
    real(dp) :: xt(3), yt(3)

    found = .false.
    ilast = host
    if (ilast < 1 .or. ilast > mesh%n) return

    xt = mesh%vx(mesh%nv(ilast, 1:3))
    yt = mesh%vy(mesh%nv(ilast, 1:3))
    if (is_in_triangle(xt, yt, x, y, mesh%is_spherical)) then
      found = .true.
      return
    end if

    do j = 1, 3
      ncheck = mesh%nv(ilast, j)
      do k = 1, mesh%ntve(ncheck)
        iney = mesh%nbve(ncheck, k)
        if (iney == ilast .or. iney < 1) cycle
        xt = mesh%vx(mesh%nv(iney, 1:3))
        yt = mesh%vy(mesh%nv(iney, 1:3))
        if (is_in_triangle(xt, yt, x, y, mesh%is_spherical)) then
          host  = iney
          found = .true.
          return
        end if
      end do
    end do
  end subroutine find_host_quick

  subroutine find_host_robust(mesh, x, y, host, found)
    type(mesh_t), intent(in)    :: mesh
    real(dp),     intent(in)    :: x, y
    integer,      intent(inout) :: host
    logical,      intent(out)   :: found

    integer, parameter :: ncand = 16
    integer  :: i, k, pos, idx
    integer  :: best_id(ncand)
    real(dp) :: best_r2(ncand)
    real(dp) :: dx, dy, r2, xt(3), yt(3), coslat

    found   = .false.
    best_id = 0
    best_r2 = huge(1.0_dp)

    ! Single O(N) pass maintaining the ncand closest element centers
    if (mesh%is_spherical) then
      do i = 1, mesh%n
        coslat = cos(deg2rad * 0.5_dp * (mesh%yc(i) + y))
        dx = wrap_dlon(mesh%xc(i) - x) * tpi * coslat
        dy = (mesh%yc(i) - y) * tpi
        r2 = dx*dx + dy*dy
        if (r2 < best_r2(ncand)) then
          pos = ncand
          do while (pos > 1)
            if (r2 >= best_r2(pos-1)) exit
            best_r2(pos) = best_r2(pos-1)
            best_id(pos) = best_id(pos-1)
            pos = pos - 1
          end do
          best_r2(pos) = r2
          best_id(pos) = i
        end if
      end do
    else
      do i = 1, mesh%n
        dx = mesh%xc(i) - x
        dy = mesh%yc(i) - y
        r2 = dx*dx + dy*dy
        if (r2 < best_r2(ncand)) then
          pos = ncand
          do while (pos > 1)
            if (r2 >= best_r2(pos-1)) exit
            best_r2(pos) = best_r2(pos-1)
            best_id(pos) = best_id(pos-1)
            pos = pos - 1
          end do
          best_r2(pos) = r2
          best_id(pos) = i
        end if
      end do
    end if

    do k = 1, ncand
      idx = best_id(k)
      if (idx == 0) exit
      xt = mesh%vx(mesh%nv(idx, 1:3))
      yt = mesh%vy(mesh%nv(idx, 1:3))
      if (is_in_triangle(xt, yt, x, y, mesh%is_spherical)) then
        host  = idx
        found = .true.
        return
      end if
    end do
  end subroutine find_host_robust

  subroutine free_mesh(mesh)
    type(mesh_t), intent(inout) :: mesh

    if (allocated(mesh%vx))    deallocate(mesh%vx)
    if (allocated(mesh%vy))    deallocate(mesh%vy)
    if (allocated(mesh%xc))    deallocate(mesh%xc)
    if (allocated(mesh%yc))    deallocate(mesh%yc)
    if (allocated(mesh%h))     deallocate(mesh%h)
    if (allocated(mesh%z))     deallocate(mesh%z)
    if (allocated(mesh%zz))    deallocate(mesh%zz)
    if (allocated(mesh%dz))    deallocate(mesh%dz)
    if (allocated(mesh%dzz))   deallocate(mesh%dzz)
    if (allocated(mesh%z1))    deallocate(mesh%z1)
    if (allocated(mesh%zz1))   deallocate(mesh%zz1)
    if (allocated(mesh%dz1))   deallocate(mesh%dz1)
    if (allocated(mesh%dzz1))  deallocate(mesh%dzz1)
    if (allocated(mesh%nv))    deallocate(mesh%nv)
    if (allocated(mesh%nbe))   deallocate(mesh%nbe)
    if (allocated(mesh%ntve))  deallocate(mesh%ntve)
    if (allocated(mesh%nbve))  deallocate(mesh%nbve)
    if (allocated(mesh%nbvt))  deallocate(mesh%nbvt)
    if (allocated(mesh%isonb)) deallocate(mesh%isonb)
    if (allocated(mesh%isbce)) deallocate(mesh%isbce)
    if (allocated(mesh%a1u))   deallocate(mesh%a1u)
    if (allocated(mesh%a2u))   deallocate(mesh%a2u)
    if (allocated(mesh%aw0))   deallocate(mesh%aw0)
    if (allocated(mesh%awx))   deallocate(mesh%awx)
    if (allocated(mesh%awy))   deallocate(mesh%awy)
    mesh%m = 0; mesh%n = 0; mesh%kb = 0; mesh%kbm1 = 0
  end subroutine free_mesh

end module mod_mesh
