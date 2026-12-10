program test_mesh
  use mod_prec, only: dp
  use mod_mesh, only: mesh_t, load_mesh, build_topology, read_obc_file, &
                      compute_shape_coef, is_in_triangle, &
                      find_host_quick, find_host_robust, free_mesh
  implicit none

  type(mesh_t) :: mesh
  integer, allocatable :: obc_nodes(:)
  integer :: ierr, u, host, i
  logical :: found
  character(len=256) :: errmsg
  real(dp) :: xt(3), yt(3)
  real(dp) :: fnode(5), fcell(4), fval, dfdx, dfdy
  real(dp) :: t0
  integer(8) :: c0, c1, crate
  logical :: has_real_case

  ! -------------------------------------------------------------------
  ! Test 1: Synthetic 4-triangle square mesh + OBC file parsing
  ! Nodes:
  !   1:(0,0), 2:(1,0), 3:(1,1), 4:(0,1), 5:(0.5,0.5)
  ! Elements (CCW):
  !   1:(1,2,5) bottom, 2:(2,3,5) right, 3:(3,4,5) top, 4:(4,1,5) left
  ! -------------------------------------------------------------------
  mesh%m = 5
  mesh%n = 4
  mesh%kb = 3
  mesh%kbm1 = 2
  mesh%kbm2 = 1
  mesh%is_spherical = .false.
  mesh%vxmin = 0.0_dp
  mesh%vymin = 0.0_dp

  allocate(mesh%vx(0:5), mesh%vy(0:5), mesh%xc(0:4), mesh%yc(0:4))
  allocate(mesh%nv(0:4, 4), mesh%h(0:5))
  mesh%vx = 0.0_dp; mesh%vy = 0.0_dp; mesh%xc = 0.0_dp; mesh%yc = 0.0_dp
  mesh%nv = 0; mesh%h = 10.0_dp

  mesh%vx(1:5) = [0.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 0.5_dp]
  mesh%vy(1:5) = [0.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 0.5_dp]
  mesh%nv(1, 1:3) = [1, 2, 5]
  mesh%nv(2, 1:3) = [2, 3, 5]
  mesh%nv(3, 1:3) = [3, 4, 5]
  mesh%nv(4, 1:3) = [4, 1, 5]
  mesh%nv(1:4, 4) = mesh%nv(1:4, 1)
  do i = 1, 4
    mesh%xc(i) = sum(mesh%vx(mesh%nv(i, 1:3))) / 3.0_dp
    mesh%yc(i) = sum(mesh%vy(mesh%nv(i, 1:3))) / 3.0_dp
  end do

  ! Write synthetic FVCOM OBC file marking right-edge nodes 2 and 3 as open boundary
  open(newunit=u, file='build/tmp_test_obc.dat', status='replace', action='write')
  write(u, '(A)') 'OBC Node Number = 2'
  write(u, '(3I6)') 1, 2, 1
  write(u, '(3I6)') 2, 3, 1
  close(u)

  call read_obc_file('build/tmp_test_obc.dat', mesh%m, obc_nodes, ierr, errmsg)
  if (ierr /= 0) error stop 'FAIL: read_obc_file failed'
  if (size(obc_nodes) /= 2 .or. obc_nodes(1) /= 2 .or. obc_nodes(2) /= 3) then
    error stop 'FAIL: read_obc_file parsed wrong node IDs'
  end if

  call build_topology(mesh, obc_nodes)

  ! Node 5 is interior -> ntve=4, isonb=0
  if (mesh%ntve(5) /= 4) error stop 'FAIL: ntve(5) /= 4'
  if (mesh%isonb(5) /= 0) error stop 'FAIL: isonb(5) /= 0'
  ! Nodes 1,4 solid boundary (=1), nodes 2,3 open boundary (=2)
  if (mesh%isonb(1) /= 1 .or. mesh%isonb(4) /= 1) error stop 'FAIL: solid isonb'
  if (mesh%isonb(2) /= 2 .or. mesh%isonb(3) /= 2) error stop 'FAIL: open isonb'
  ! Element 2 has boundary edge (2,3) -> open boundary (isbce=2); others solid (isbce=1)
  if (mesh%isbce(2) /= 2) error stop 'FAIL: element 2 should have isbce=2'
  if (mesh%isbce(1) /= 1 .or. mesh%isbce(3) /= 1 .or. mesh%isbce(4) /= 1) then
    error stop 'FAIL: elements 1,3,4 should have isbce=1'
  end if
  ! Element 1 neighbors: edge(2,5)->elem 2, edge(5,1)->elem 4, edge(1,2)->0
  if (mesh%nbe(1,1) /= 2 .or. mesh%nbe(1,2) /= 4 .or. mesh%nbe(1,3) /= 0) then
    error stop 'FAIL: element 1 NBE wrong'
  end if

  ! -------------------------------------------------------------------
  ! Test 2: is_in_triangle — collinear exterior regression (Review Focus #3)
  ! -------------------------------------------------------------------
  xt = [0.0_dp, 1.0_dp, 0.0_dp]
  yt = [0.0_dp, 0.0_dp, 1.0_dp]
  if (.not. is_in_triangle(xt, yt, 0.25_dp, 0.25_dp, .false.)) error stop 'FAIL: interior point'
  if (.not. is_in_triangle(xt, yt, 0.50_dp, 0.00_dp, .false.)) error stop 'FAIL: edge midpoint'
  if (is_in_triangle(xt, yt,  2.0_dp,  0.0_dp, .false.)) error stop 'FAIL: collinear exterior (2,0)'
  if (is_in_triangle(xt, yt, -1.0_dp,  0.0_dp, .false.)) error stop 'FAIL: collinear exterior (-1,0)'
  if (is_in_triangle(xt, yt,  0.0_dp,  2.0_dp, .false.)) error stop 'FAIL: collinear exterior (0,2)'
  if (is_in_triangle(xt, yt,  2.0_dp, -1.0_dp, .false.)) error stop 'FAIL: collinear hypotenuse ext'

  ! Spherical triangle crossing 360/0 seam
  xt = [359.5_dp, 0.5_dp, 0.0_dp]
  yt = [40.0_dp, 40.0_dp, 41.0_dp]
  if (.not. is_in_triangle(xt, yt, 0.0_dp, 40.2_dp, .true.)) error stop 'FAIL: spherical seam interior'
  if (is_in_triangle(xt, yt, 2.0_dp, 40.0_dp, .true.)) error stop 'FAIL: spherical seam collinear ext'

  ! Scale-invariant tolerance on fine ~10m coastal spherical triangle (twice_area = 1e-8 deg^2)
  xt = [0.0_dp, 1.0e-4_dp, 0.0_dp]
  yt = [40.0_dp, 40.0_dp, 40.0_dp + 1.0e-4_dp]
  if (is_in_triangle(xt, yt, 0.5e-4_dp, 40.0_dp - 1.0e-9_dp, .true.)) then
    error stop 'FAIL: fine spherical triangle swallowed exterior point'
  end if

  ! -------------------------------------------------------------------
  ! Test 3: compute_shape_coef exact linear field recovery
  ! -------------------------------------------------------------------
  call compute_shape_coef(mesh)
  do i = 1, 5
    fnode(i) = 3.0_dp + 2.5_dp * mesh%vx(i) - 1.2_dp * mesh%vy(i)
  end do
  do i = 1, 4
    fcell(i) = 3.0_dp + 2.5_dp * mesh%xc(i) - 1.2_dp * mesh%yc(i)
    fval = sum(mesh%aw0(i, 1:3) * fnode(mesh%nv(i, 1:3)))
    dfdx = sum(mesh%awx(i, 1:3) * fnode(mesh%nv(i, 1:3)))
    dfdy = sum(mesh%awy(i, 1:3) * fnode(mesh%nv(i, 1:3)))
    if (abs(fval - fcell(i)) > 1.0e-12_dp) error stop 'FAIL: aw0 recovery'
    if (abs(dfdx - 2.5_dp)   > 1.0e-12_dp) error stop 'FAIL: awx recovery'
    if (abs(dfdy + 1.2_dp)   > 1.0e-12_dp) error stop 'FAIL: awy recovery'
  end do

  ! Test host search (quick + robust)
  host = 0
  call find_host_robust(mesh, 0.5_dp, 0.1_dp, host, found)
  if (.not. found .or. host /= 1) error stop 'FAIL: find_host_robust elem 1'
  call find_host_quick(mesh, 0.9_dp, 0.5_dp, host, found)
  if (.not. found .or. host /= 2) error stop 'FAIL: find_host_quick neighbor elem 2'
  call find_host_robust(mesh, 1.5_dp, 0.5_dp, host, found)
  if (found) error stop 'FAIL: find_host_robust should reject exterior point'

  call free_mesh(mesh)

  ! -------------------------------------------------------------------
  ! Test 4: River-plume example mesh load, OBC tagging & shape_coef_gcn
  ! -------------------------------------------------------------------
  inquire(file='examples/river_plume/river_plume_forcing.nc', exist=has_real_case)
  if (has_real_case) then
    call system_clock(c0, crate)
    call load_mesh('examples/river_plume/river_plume_forcing.nc', &
                   .false., 'examples/river_plume/river_plume_obc.dat', mesh, ierr, errmsg)
    call system_clock(c1)
    if (ierr /= 0) then
      print *, 'load_mesh error:', trim(errmsg)
      error stop 'FAIL: load_mesh river_plume'
    end if
    t0 = real(c1 - c0, dp) / real(crate, dp)
    print '(A,F8.3,A)', '  river_plume load_mesh + O(N) topology + shape_coef time: ', t0, ' s'
    if (mesh%m /= 871 .or. mesh%n /= 1620) error stop 'FAIL: river_plume mesh dimensions mismatch'
    if (count(mesh%isonb(1:mesh%m) == 2) /= 21 .or. count(mesh%isbce(1:mesh%n) == 2) == 0) then
      error stop 'FAIL: river_plume OBC nodes/elements not detected'
    end if

    ! Sanity check: aw0 weights sum to 1.0 on every element; a1u/a2u sum to 0.0 on all elements
    if (maxval(abs(sum(mesh%aw0(1:mesh%n, 1:3), dim=2) - 1.0_dp)) > 1.0e-10_dp) then
      error stop 'FAIL: aw0 partition-of-unity violated on river_plume'
    end if
    if (maxval(abs(sum(mesh%a1u(1:mesh%n, 1:4), dim=2))) > 1.0e-10_dp .or. &
        maxval(abs(sum(mesh%a2u(1:mesh%n, 1:4), dim=2))) > 1.0e-10_dp) then
      error stop 'FAIL: a1u/a2u zero-sum gradient property violated on river_plume'
    end if

    call free_mesh(mesh)
  end if

  print *, 'PASS: test_mesh'
end program test_mesh
