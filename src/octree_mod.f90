module octree_mod
!---------------------------------------------------------------------------
! AMR octree for MoCafe (dust-only), ported from LaRT_v2.00/octree_mod.f90;
! the ray walk and the numbering of the leaves follow MoCHII_v1.20
! (octree_mod.f90, 2026-12-30).
!
! Tree storage is a flat array of cells (internal + leaf), 1-indexed.
! Root = cell 1.  Octant ordering: child index = 1 + ix + 2*iy + 4*iz with
! ix=1 if x >= cell_center_x else 0 (similarly iy, iz).  Tree-structure and
! the dust opacity of each leaf are MPI-3 shared memory (one copy per node).
!
! Each leaf carries a single grey dust opacity rhokap(il) (extinction per
! unit code length).  The cells are numbered depth first, so the leaves are
! in Morton order whatever the order of the leaf file.  A part of the box
! without leaves of the file (a hole) is filled with leaves of an empty medium
! (zero opacity), so the tree has no holes.  A ray goes from leaf to leaf with
! ray_walk_start, ray_walk_segment and ray_walk_cross.  See docs/MoCafe_amr.tex.
!---------------------------------------------------------------------------
  use define
  use memory_mod
  implicit none
  public

  type amr_grid_type
    ! ------ domain geometry ------
    real(wp) :: xmin = 0.0_wp, xmax = 1.0_wp, xrange = 1.0_wp
    real(wp) :: ymin = 0.0_wp, ymax = 1.0_wp, yrange = 1.0_wp
    real(wp) :: zmin = 0.0_wp, zmax = 1.0_wp, zrange = 1.0_wp
    real(wp) :: L_box = 1.0_wp

    ! ------ octree structure ------
    integer  :: ncells   = 0
    integer  :: nleaf    = 0      ! leaves of the tree: those of the leaf file and those that fill holes
    integer  :: nrow     = 0      ! leaves of the leaf file (its rows)
    integer  :: levelmax = 0

    ! Arrays of size ncells (tree topology) -- shared memory
    integer,  pointer :: children(:,:) => null()  ! (8, ncells); 0 = no child
    real(wp), pointer :: cx(:)         => null()  ! cell center x
    real(wp), pointer :: cy(:)         => null()  ! cell center y
    real(wp), pointer :: cz(:)         => null()  ! cell center z
    real(wp), pointer :: ch(:)         => null()  ! cell half-width

    ! Leaf-index mapping -- shared memory
    integer,  pointer :: ileaf(:)         => null()  ! ncells: >0 leaf index; 0 internal
    integer,  pointer :: icell_of_leaf(:) => null()  ! nleaf -> cell index

    ! ------ table of the leaves (8 x nleaf) -- shared memory ------
    !   rows 1-6: what lies behind the face +x, -x, +y, -y, +z, -z:
    !      > 0  the leaf there, as large as this leaf or larger;
    !      < 0  minus the tree cell of the size of this leaf there, which is
    !           divided further;
    !        0  the outside of the box;
    !   ROW_LEVEL: level of the leaf (0 = root);
    !   ROW_CUBE: exponent m of the largest cell of the tree that holds this
    !      leaf and consists of 8**m leaves of its size (0: the leaf alone).
    integer, pointer :: leaf_table(:,:) => null()

    ! ------ the leaf in each row of the leaf file, for the output (rank 0 only);
    !        not allocated if the file is in Morton order, the order of the leaves
    !        here
    integer, allocatable :: leaf_of_file_row(:)

    ! ------ dust opacity of each leaf (size nleaf) -- shared memory ------
    real(wp), pointer :: rhokap(:) => null()  ! grey dust opacity per code length
  end type amr_grid_type

  ! Global AMR grid instance.
  type(amr_grid_type) :: amr_grid

  integer, parameter :: ROW_LEVEL = 7, ROW_CUBE = 8    ! rows of leaf_table
  integer, parameter :: MORTON_LEVELS = 21             ! deepest level of a 64-bit Morton number

  !--- the bits of a Morton number that belong to x, y and z, and the lowest of them
  integer(int64), parameter :: AXIS_BITS(3) = [int(z'1249249249249249', int64), &
                                               int(z'2492492492492492', int64), &
                                               int(z'4924924924924924', int64)]
  integer(int64), parameter :: AXIS_UNIT(3) = [1_int64, 2_int64, 4_int64]

  !--- State of the walk of a straight ray (ray_walk_start).
  type ray_walk_type
    integer        :: il             ! leaf the ray is in; 0 after it left the grid
    integer        :: axis           ! axis normal to the face crossed next (1-3)
    integer        :: face(3)        ! face of a cell met on each axis (row of leaf_table)
    integer        :: near_octant    ! child of a cell (0-7) at the corner the ray comes from
    integer(int64) :: morton         ! Morton number of the leaf among the cells of its level
    integer(int64) :: cube_leaves    ! leaves in the cube around it (8**ROW_CUBE)
    integer(int64) :: bit_step(3)    ! +/- the lowest bit of an axis: one cell further
    integer(int64) :: bit_carry(3)   ! bits set so that a carry passes the other axes
    real(wp)       :: t              ! path length from x0 to the present point
    real(wp)       :: t_face(3)      ! path length from x0 to the next face on each axis
    real(wp)       :: dt_cell(3)     ! path length across a cell on each axis
    real(wp)       :: x0(3), k(3)    ! origin and direction cosines
  end type ray_walk_type

contains

  !=========================================================================
  ! Leaf that holds the point (x,y,z); 0 outside the box.
  !=========================================================================
  integer function amr_find_leaf(x, y, z) result(ileaf)
    real(wp), intent(in) :: x, y, z
    integer :: icell, ioct

    ileaf = 0
    if (x < amr_grid%xmin .or. x > amr_grid%xmax .or. &
        y < amr_grid%ymin .or. y > amr_grid%ymax .or. &
        z < amr_grid%zmin .or. z > amr_grid%zmax) return
    icell = 1
    do
       if (amr_grid%ileaf(icell) > 0) then
          ileaf = amr_grid%ileaf(icell)
          return
       end if
       ioct = 1
       if (x >= amr_grid%cx(icell)) ioct = ioct + 1
       if (y >= amr_grid%cy(icell)) ioct = ioct + 2
       if (z >= amr_grid%cz(icell)) ioct = ioct + 4
       icell = amr_grid%children(ioct, icell)
    end do
  end function amr_find_leaf

  !=========================================================================
  ! Leaf written in a row of an output file.  The files hold the leaves of the
  ! leaf file in its order; the leaves that fill holes are not written.  On
  ! rank 0 only.
  !=========================================================================
  pure integer function leaf_of_row(row) result(il)
    integer, intent(in) :: row

    if (allocated(amr_grid%leaf_of_file_row)) then
       il = amr_grid%leaf_of_file_row(row)
    else
       il = row
    end if
  end function leaf_of_row

  !=========================================================================
  ! Walk of a straight ray through the leaves.
  !
  !   call ray_walk_start(ray, il, x, y, z, kx, ky, kz)   ! ray in leaf il
  !   do
  !      call ray_walk_segment(ray, seg)      ! path length in leaf ray%il
  !      ...
  !      call ray_walk_cross(ray)             ! to the next leaf
  !      if (ray%il <= 0) exit                ! the ray left the grid
  !   end do
  !
  ! The path lengths t_face, at which the ray meets the next cell face normal
  ! to x, y and z, advance by dt_cell, the path length across a cell on that
  ! axis, at a crossing (Amanatides & Woo 1987).
  !
  ! The next leaf follows from the Morton number of the cell, whose bits are
  ! those of the three cell coordinates in turn (x lowest).  A step along one
  ! axis adds 1 to every third bit.  The leaves are numbered in Morton order:
  ! inside a cube of leaves of one size (ROW_CUBE of leaf_table) the leaf
  ! number changes by the same amount as the Morton number, and no table is
  ! read.  Elsewhere the next leaf is read from leaf_table; where the cell size
  ! changes, t_face, dt_cell and the Morton number go to the parent cell or to
  ! a child cell, level by level.
  !=========================================================================
  subroutine ray_walk_start(ray, il, x, y, z, kx, ky, kz)
    type(ray_walk_type), intent(out) :: ray
    integer,             intent(in)  :: il
    real(wp),            intent(in)  :: x, y, z       ! a point of leaf il
    real(wp),            intent(in)  :: kx, ky, kz    ! direction cosines

    !--- a direction cosine below K_MIN counts as 0.  Along such an axis the ray
    !--- does not move and meets no face (t_face = T_NEVER, dt_cell = 0).
    real(wp), parameter :: K_MIN = 1.0e-200_wp, T_NEVER = 1.0e300_wp
    real(wp) :: box_center(3), box_cells(3)         ! center of the box; its width in cells
    real(wp) :: width, face
    integer  :: axis, ic, ixyz(3), nface

    ray%il = il
    ray%t  = 0.0_wp
    ray%x0 = [x, y, z]
    ray%k  = [kx, ky, kz]
    where (abs(ray%k) < K_MIN) ray%k = 0.0_wp

    !--- the cell of the leaf: its width and its coordinates, counted from 0
    ic         = amr_grid%icell_of_leaf(il)
    box_center = [amr_grid%cx(1), amr_grid%cy(1), amr_grid%cz(1)]
    box_cells  = amr_grid%ch(1)/amr_grid%ch(ic)
    width      = 2.0_wp*amr_grid%ch(ic)
    ixyz       = int(([amr_grid%cx(ic), amr_grid%cy(ic), amr_grid%cz(ic)] - box_center)/width &
                     + 0.5_wp*box_cells)
    ray%morton      = morton_number(ixyz)
    ray%cube_leaves = shiftl(1_int64, 3*amr_grid%leaf_table(ROW_CUBE,il))

    ray%near_octant = 0
    do axis = 1, 3
       if (ray%k(axis) >= 0.0_wp) then
          ray%face(axis)      = 2*axis - 1
          ray%bit_step(axis)  = AXIS_UNIT(axis)
          ray%bit_carry(axis) = not(AXIS_BITS(axis))
       else
          ray%face(axis)      = 2*axis
          ray%bit_step(axis)  = -AXIS_UNIT(axis)
          ray%bit_carry(axis) = 0_int64
          ray%near_octant     = ray%near_octant + int(AXIS_UNIT(axis))
       end if

       !--- a face is the same number for the cells on both sides of it, and the
       !--- face through the center of the box is exact.  A path length below 0 is
       !--- a rounding error, for a point on the face itself.
       if (ray%k(axis) == 0.0_wp) then
          ray%dt_cell(axis) = 0.0_wp
          ray%t_face(axis)  = T_NEVER
       else
          nface = ixyz(axis)
          if (ray%k(axis) > 0.0_wp) nface = nface + 1
          ray%dt_cell(axis) = width/abs(ray%k(axis))
          face              = box_center(axis) + (nface - 0.5_wp*box_cells(axis))*width
          ray%t_face(axis)  = max((face - ray%x0(axis))/ray%k(axis), 0.0_wp)
       end if
    end do
  end subroutine ray_walk_start

  !-------------------------------------------------------------------------
  ! Path length from the present point to the face of leaf ray%il where the
  ! ray leaves it.
  !-------------------------------------------------------------------------
  pure subroutine ray_walk_segment(ray, seg)
    type(ray_walk_type), intent(inout) :: ray
    real(wp),            intent(out)   :: seg
    integer :: axis

    axis = 1
    if (ray%t_face(2) < ray%t_face(1)) axis = 2
    if (ray%t_face(3) < ray%t_face(axis)) axis = 3
    ray%axis = axis
    seg      = ray%t_face(axis) - ray%t
  end subroutine ray_walk_segment

  !-------------------------------------------------------------------------
  ! Cross the face found by ray_walk_segment into the next leaf.  ray%il = 0
  ! when the ray left the grid; ray%axis is then the axis normal to the face
  ! it left through.
  !-------------------------------------------------------------------------
  subroutine ray_walk_cross(ray)
    type(ray_walk_type), intent(inout) :: ray
    integer(int64) :: morton_next
    integer        :: axis

    axis             = ray%axis
    ray%t            = ray%t_face(axis)
    ray%t_face(axis) = ray%t_face(axis) + ray%dt_cell(axis)
    morton_next = iand(ior(iand(ray%morton, AXIS_BITS(axis)), ray%bit_carry(axis)) &
                       + ray%bit_step(axis), AXIS_BITS(axis))
    morton_next = ior(morton_next, iand(ray%morton, not(AXIS_BITS(axis))))
    if (ieor(morton_next, ray%morton) < ray%cube_leaves) then
       ray%il     = ray%il + int(morton_next - ray%morton)
       ray%morton = morton_next
    else
       ray%morton = morton_next
       call ray_walk_leave_cube(ray)
    end if
  end subroutine ray_walk_cross

  !-------------------------------------------------------------------------
  ! ray_walk_cross where the ray leaves a cube of leaves of one size.
  ! ray%morton holds the cell of the present size behind the crossed face.
  !-------------------------------------------------------------------------
  subroutine ray_walk_leave_cube(ray)
    type(ray_walk_type), intent(inout) :: ray
    integer :: next, ic, octant, level

    next = amr_grid%leaf_table(ray%face(ray%axis),ray%il)
    if (next > 0) then
       !--- a leaf of the present size or a larger one
       do level = amr_grid%leaf_table(ROW_LEVEL,ray%il), &
                  amr_grid%leaf_table(ROW_LEVEL,next) + 1, -1
          call ray_walk_to_parent(ray)
       end do
       ray%il = next
    else if (next < 0) then
       !--- a cell that is divided further
       ic = -next
       do while (amr_grid%ileaf(ic) == 0)
          call ray_walk_to_child(ray, ic, octant)
          ic = amr_grid%children(octant+1,ic)
       end do
       ray%il = amr_grid%ileaf(ic)
    else
       !--- a face of the box (the octree has open boundaries)
       ray%il = 0
       return
    end if
    ray%cube_leaves = shiftl(1_int64, 3*amr_grid%leaf_table(ROW_CUBE,ray%il))
  end subroutine ray_walk_leave_cube

  !-------------------------------------------------------------------------
  ! From a cell to its parent.  On an axis where the cell is the half of the
  ! parent that the ray meets first, the face of the parent is one cell further.
  !-------------------------------------------------------------------------
  pure subroutine ray_walk_to_parent(ray)
    type(ray_walk_type), intent(inout) :: ray
    integer :: axis, far

    far = ieor(int(iand(ray%morton, 7_int64)), ray%near_octant)
    do axis = 1, 3
       if (.not. btest(far, axis - 1)) &
          ray%t_face(axis) = ray%t_face(axis) + ray%dt_cell(axis)
       ray%dt_cell(axis) = 2.0_wp*ray%dt_cell(axis)
    end do
    ray%morton = shiftr(ray%morton, 3)
  end subroutine ray_walk_to_parent

  !-------------------------------------------------------------------------
  ! From cell ic to the child the ray is in (octant, 0-7).  The ray is in the
  ! half of the cell that it meets first until it meets the middle plane; on an
  ! axis along which it does not move its position decides, as in amr_find_leaf.
  !-------------------------------------------------------------------------
  pure subroutine ray_walk_to_child(ray, ic, octant)
    type(ray_walk_type), intent(inout) :: ray
    integer,             intent(in)    :: ic
    integer,             intent(out)   :: octant
    real(wp) :: t_middle, center(3)
    integer  :: axis

    octant = ray%near_octant
    do axis = 1, 3
       if (ray%dt_cell(axis) > 0.0_wp) then
          ray%dt_cell(axis) = 0.5_wp*ray%dt_cell(axis)
          t_middle = ray%t_face(axis) - ray%dt_cell(axis)
          if (ray%t < t_middle) then
             ray%t_face(axis) = t_middle
          else
             octant = ieor(octant, int(AXIS_UNIT(axis)))
          end if
       else
          center = [amr_grid%cx(ic), amr_grid%cy(ic), amr_grid%cz(ic)]
          if (ray%x0(axis) >= center(axis)) octant = octant + int(AXIS_UNIT(axis))
       end if
    end do
    ray%morton = 8_int64*ray%morton + octant
  end subroutine ray_walk_to_child

  !-------------------------------------------------------------------------
  ! Morton number of a cell with 0-based coordinates ixyz (up to 21 bits each):
  ! bit n of ix, iy and iz becomes bit 3n, 3n+1 and 3n+2.
  !-------------------------------------------------------------------------
  pure integer(int64) function morton_number(ixyz) result(number)
    integer, intent(in) :: ixyz(3)
    integer(int64) :: b(3)

    b = ixyz
    b = iand(ior(b, shiftl(b, 32)), int(z'001F00000000FFFF', int64))
    b = iand(ior(b, shiftl(b, 16)), int(z'001F0000FF0000FF', int64))
    b = iand(ior(b, shiftl(b,  8)), int(z'100F00F00F00F00F', int64))
    b = iand(ior(b, shiftl(b,  4)), int(z'10C30C30C30C30C3', int64))
    b = iand(ior(b, shiftl(b,  2)), int(z'1249249249249249', int64))
    number = b(1) + 2_int64*b(2) + 4_int64*b(3)
  end function morton_number

  !=========================================================================
  ! Build an octree from flat arrays of leaf positions and AMR levels.
  ! Built locally on every rank (identical broadcast data), then transferred
  ! to MPI-3 shared memory (one physical copy per node; h_rank==0 writes).
  !=========================================================================
  subroutine amr_build_tree(xleaf, yleaf, zleaf, leaf_level, nleaf, &
                            box_xmin, box_xmax, box_ymin, box_ymax, box_zmin, box_zmax, &
                            row_of_leaf)
    use mpi
    integer,  intent(in) :: nleaf
    real(wp), intent(in) :: xleaf(nleaf), yleaf(nleaf), zleaf(nleaf)
    integer,  intent(in) :: leaf_level(nleaf)
    real(wp), intent(in) :: box_xmin, box_xmax, box_ymin, box_ymax, box_zmin, box_zmax
    !--- row of the leaf list each leaf of the tree comes from, 0 for a leaf
    !--- that fills a hole; the caller puts its arrays over the leaves in this
    !--- order (amr_grid%nleaf entries).  Not allocated if the list is in Morton
    !--- order and has no hole: then the leaves of the tree are its rows.
    integer,  allocatable, intent(out) :: row_of_leaf(:)

    integer,  allocatable :: t_children(:,:), t_ileaf(:)
    real(wp), allocatable :: t_cx(:), t_cy(:), t_cz(:), t_ch(:)
    integer,  allocatable :: t_cell(:)          ! place in the t_ arrays of a cell of the grid
    integer,  allocatable :: t_number(:)        ! the inverse
    integer,  allocatable :: level_of_leaf(:)
    integer  :: nstack, stack(8*MORTON_LEVELS), stack_level(8*MORTON_LEVELS)
    integer  :: nfill              ! leaves that fill holes
    logical  :: in_order
    integer  :: ncells
    ! A doubled capacity can exceed the largest cell index.
    integer(int64) :: ncells_max
    integer  :: nfaulty            ! leaves that overlap other leaves
    character(len=256) :: message
    integer  :: il, icell, lev, ioct, nc, ierr

    if (minval(leaf_level) < 0 .or. maxval(leaf_level) > MORTON_LEVELS) then
       write(message,'(a,i0,a,i0,a,i0,a)') &
          'The levels of the leaves of an octree must lie between 0 and ', MORTON_LEVELS, &
          '; the leaf list has levels ', minval(leaf_level), ' to ', maxval(leaf_level), '.'
       call abort_octree(trim(message))
    end if

    ncells_max = max(2_int64*nleaf, 16_int64)
    allocate(t_children(8,ncells_max), source=0)
    allocate(t_ileaf(ncells_max),      source=0)
    allocate(t_cx(ncells_max), source=0.0_wp)
    allocate(t_cy(ncells_max), source=0.0_wp)
    allocate(t_cz(ncells_max), source=0.0_wp)
    allocate(t_ch(ncells_max), source=0.0_wp)

    amr_grid%xmin   = box_xmin
    amr_grid%xmax   = box_xmax
    amr_grid%xrange = box_xmax - box_xmin
    amr_grid%ymin   = box_ymin
    amr_grid%ymax   = box_ymax
    amr_grid%yrange = box_ymax - box_ymin
    amr_grid%zmin   = box_zmin
    amr_grid%zmax   = box_zmax
    amr_grid%zrange = box_zmax - box_zmin
    amr_grid%L_box  = box_xmax - box_xmin

    ncells          = 1
    t_children(:,1) = 0
    t_ileaf(1)      = 0
    t_cx(1)         = (box_xmin + box_xmax)*0.5_wp
    t_cy(1)         = (box_ymin + box_ymax)*0.5_wp
    t_cz(1)         = (box_zmin + box_zmax)*0.5_wp
    t_ch(1)         = amr_grid%L_box*0.5_wp

    !--- insert the leaves, creating the cells on the way down
    do il = 1, nleaf
       icell = 1
       do lev = 0, leaf_level(il) - 1
          ioct = 1
          if (xleaf(il) >= t_cx(icell)) ioct = ioct + 1
          if (yleaf(il) >= t_cy(icell)) ioct = ioct + 2
          if (zleaf(il) >= t_cz(icell)) ioct = ioct + 4
          if (t_children(ioct, icell) == 0) call add_child(icell, ioct)
          icell = t_children(ioct, icell)
       end do
       t_ileaf(icell) = il
    end do

    !--- the leaves must not overlap: a cell holds at most one leaf, and a leaf
    !--- is not divided
    nfaulty = nleaf - count(t_ileaf(1:ncells) > 0)
    do icell = 1, ncells
       if (t_ileaf(icell) > 0) then
          if (any(t_children(:,icell) /= 0)) nfaulty = nfaulty + 1
       end if
    end do
    if (nfaulty > 0) then
       write(message,'(a,i0,a)') 'The leaves of the octree must not overlap: ', nfaulty, &
          ' cells of the tree hold more than one leaf.'
       call abort_octree(trim(message))
    end if

    !--- fill the holes: a missing child of a divided cell becomes a leaf of its
    !--- size, numbered after the rows of the file (an empty medium; the
    !--- caller's arrays get row 0 there).  Every divided cell then has eight
    !--- children.  The loop also visits the cells it adds, which are leaves.
    nfill = 0
    icell = 1
    do while (icell <= ncells)
       if (t_ileaf(icell) == 0) then
          do ioct = 1, 8
             if (t_children(ioct, icell) /= 0) cycle
             call add_child(icell, ioct)
             nfill           = nfill + 1
             t_ileaf(ncells) = nleaf + nfill
          end do
       end if
       icell = icell + 1
    end do

    !--- number the cells from the root down, the children of a cell in the order
    !--- of their octants, each one followed by all cells within it.  The leaves
    !--- are then in Morton order.
    allocate(t_cell(ncells), t_number(ncells), row_of_leaf(nleaf+nfill), &
             level_of_leaf(nleaf+nfill))
    nstack         = 1
    stack(1)       = 1
    stack_level(1) = 0
    nc             = 0
    il             = 0
    do while (nstack > 0)
       icell           = stack(nstack)
       lev             = stack_level(nstack)
       nstack          = nstack - 1
       nc              = nc + 1
       t_cell(nc)      = icell
       t_number(icell) = nc
       if (t_ileaf(icell) > 0) then
          il                = il + 1
          row_of_leaf(il)   = t_ileaf(icell)
          if (t_ileaf(icell) > nleaf) row_of_leaf(il) = 0      ! fills a hole
          level_of_leaf(il) = lev
       else
          do ioct = 8, 1, -1
             nstack              = nstack + 1
             stack(nstack)       = t_children(ioct,icell)
             stack_level(nstack) = lev + 1
          end do
       end if
    end do

    amr_grid%ncells   = ncells
    amr_grid%nleaf    = nleaf + nfill
    amr_grid%nrow     = nleaf
    amr_grid%levelmax = maxval(leaf_level)
    if (mpar%p_rank == 0 .and. nfill > 0) write(*,'(a,i0,a)') &
       ' AMR: ', nfill, ' leaves of an empty medium fill the holes of the leaf file'

    call create_shared_mem(amr_grid%children,      [8, ncells])
    call create_shared_mem(amr_grid%ileaf,         [ncells])
    call create_shared_mem(amr_grid%cx,            [ncells])
    call create_shared_mem(amr_grid%cy,            [ncells])
    call create_shared_mem(amr_grid%cz,            [ncells])
    call create_shared_mem(amr_grid%ch,            [ncells])
    call create_shared_mem(amr_grid%icell_of_leaf, [amr_grid%nleaf])
    call create_shared_mem(amr_grid%leaf_table,    [8, amr_grid%nleaf])

    if (mpar%h_rank == 0) then
       il = 0
       do nc = 1, ncells
          icell = t_cell(nc)
          amr_grid%cx(nc) = t_cx(icell)
          amr_grid%cy(nc) = t_cy(icell)
          amr_grid%cz(nc) = t_cz(icell)
          amr_grid%ch(nc) = t_ch(icell)
          if (t_ileaf(icell) > 0) then
             il = il + 1
             amr_grid%icell_of_leaf(il) = nc
             amr_grid%ileaf(nc)         = il
             amr_grid%children(:,nc)    = 0
          else
             amr_grid%ileaf(nc)         = 0
             amr_grid%children(:,nc)    = t_number(t_children(:,icell))
          end if
       end do
       call amr_build_leaf_table(level_of_leaf)
    end if
    call MPI_BARRIER(mpar%hostcomm, ierr)

    deallocate(t_children, t_ileaf, t_cx, t_cy, t_cz, t_ch, t_cell, t_number, level_of_leaf)

    !--- a leaf list in Morton order without holes needs no exchange of rows
    in_order = nfill == 0
    do il = 1, nleaf
       if (row_of_leaf(il) /= il) in_order = .false.
    end do
    if (in_order) then
       deallocate(row_of_leaf)
    else if (mpar%p_rank == 0) then
       allocate(amr_grid%leaf_of_file_row(nleaf))
       do il = 1, amr_grid%nleaf
          if (row_of_leaf(il) > 0) amr_grid%leaf_of_file_row(row_of_leaf(il)) = il
       end do
    end if
  contains

    !--- add the child ioct (1-8) of cell icell of the tree being built
    subroutine add_child(icell, ioct)
      integer, intent(in) :: icell, ioct
      integer :: nc, ix, iy, iz

      ncells = ncells + 1
      if (ncells > ncells_max) then
         call grow_local_arrays(2_int64*ncells_max, ncells_max, &
                                t_children, t_ileaf, t_cx, t_cy, t_cz, t_ch)
         ncells_max = size(t_ileaf, kind=int64)
      end if
      nc = ncells
      t_children(:, nc) = 0
      t_ileaf(nc)       = 0
      t_ch(nc)          = t_ch(icell)*0.5_wp
      ix = mod(ioct - 1, 2)
      iy = mod((ioct - 1)/2, 2)
      iz = (ioct - 1)/4
      t_cx(nc) = t_cx(icell) + real(2*ix - 1, wp)*t_ch(nc)
      t_cy(nc) = t_cy(icell) + real(2*iy - 1, wp)*t_ch(nc)
      t_cz(nc) = t_cz(icell) + real(2*iz - 1, wp)*t_ch(nc)
      t_children(ioct, icell) = nc
    end subroutine add_child
  end subroutine amr_build_tree

  !=========================================================================
  ! Allocate the dust opacity of each leaf as shared memory.  h_rank==0 fills it
  ! and calls MPI_BARRIER(mpar%hostcomm) after this returns.
  !=========================================================================
  subroutine amr_alloc_phys()
    call create_shared_mem(amr_grid%rhokap, [amr_grid%nleaf])
  end subroutine amr_alloc_phys

  !=========================================================================
  ! Fill leaf_table (see amr_grid_type) from the tree.  leaf_level holds the
  ! level of each leaf.
  !=========================================================================
  subroutine amr_build_leaf_table(leaf_level)
    integer, intent(in) :: leaf_level(:)

    integer, allocatable :: cube(:)     ! levels below a cell if all its leaves have one size; else -1
    real(wp) :: center(3), other(3), width
    integer  :: il, ic, jc, axis, iface

    !--- the neighbors, in the order +x, -x, +y, -y, +z, -z
    do il = 1, amr_grid%nleaf
       ic     = amr_grid%icell_of_leaf(il)
       center = [amr_grid%cx(ic), amr_grid%cy(ic), amr_grid%cz(ic)]
       width  = 2.0_wp*amr_grid%ch(ic)
       do iface = 1, 6
          axis        = (iface + 1)/2
          other       = center
          other(axis) = center(axis) + merge(width, -width, mod(iface, 2) == 1)
          jc = amr_find_cell_at_level(other(1), other(2), other(3), leaf_level(il))
          if (jc == 0) then
             amr_grid%leaf_table(iface,il) = 0
          else if (amr_grid%ileaf(jc) > 0) then
             amr_grid%leaf_table(iface,il) = amr_grid%ileaf(jc)
          else
             amr_grid%leaf_table(iface,il) = -jc
          end if
       end do
       amr_grid%leaf_table(ROW_LEVEL,il) = leaf_level(il)
    end do

    !--- the cells whose leaves all have one size.  A child has a larger number
    !--- than its parent.
    allocate(cube(amr_grid%ncells))
    do ic = amr_grid%ncells, 1, -1
       if (amr_grid%ileaf(ic) > 0) then
          cube(ic) = 0
       else if (all(cube(amr_grid%children(:,ic)) == cube(amr_grid%children(1,ic))) .and. &
                cube(amr_grid%children(1,ic)) >= 0) then
          cube(ic) = cube(amr_grid%children(1,ic)) + 1
       else
          cube(ic) = -1
       end if
    end do

    !--- a leaf takes the value of the largest such cell it lies in
    do ic = 1, amr_grid%ncells
       if (amr_grid%ileaf(ic) > 0) then
          amr_grid%leaf_table(ROW_CUBE,amr_grid%ileaf(ic)) = cube(ic)
       else if (cube(ic) > 0) then
          cube(amr_grid%children(:,ic)) = cube(ic)
       end if
    end do
    deallocate(cube)
  end subroutine amr_build_leaf_table

  ! ---- private helpers ----

  !-------------------------------------------------------------------------
  ! Cell of level target_level that holds the point, or the larger leaf
  ! there; 0 outside the box.
  !-------------------------------------------------------------------------
  integer function amr_find_cell_at_level(x, y, z, target_level) result(icell)
    real(wp), intent(in) :: x, y, z
    integer,  intent(in) :: target_level
    integer :: ioct, level

    icell = 0
    if (x < amr_grid%xmin .or. x > amr_grid%xmax .or. &
        y < amr_grid%ymin .or. y > amr_grid%ymax .or. &
        z < amr_grid%zmin .or. z > amr_grid%zmax) return
    icell = 1
    do level = 1, target_level
       if (amr_grid%ileaf(icell) > 0) return
       ioct = 1
       if (x >= amr_grid%cx(icell)) ioct = ioct + 1
       if (y >= amr_grid%cy(icell)) ioct = ioct + 2
       if (z >= amr_grid%cz(icell)) ioct = ioct + 4
       icell = amr_grid%children(ioct, icell)
    end do
  end function amr_find_cell_at_level

  !-------------------------------------------------------------------------
  subroutine grow_local_arrays(new_max, old_max, t_chi, t_ile, t_cx, t_cy, t_cz, t_ch)
    integer(int64),        intent(in)    :: new_max, old_max
    integer,  allocatable, intent(inout) :: t_chi(:,:), t_ile(:)
    real(wp), allocatable, intent(inout) :: t_cx(:), t_cy(:), t_cz(:), t_ch(:)

    integer,  allocatable :: tmp_i1(:), tmp_i2(:,:)
    real(wp), allocatable :: tmp_r(:)

    allocate(tmp_i2(8, new_max))
    tmp_i2(:, 1:old_max)  = t_chi
    tmp_i2(:, old_max+1:) = 0
    call move_alloc(tmp_i2, t_chi)

    allocate(tmp_i1(new_max))
    tmp_i1(1:old_max)  = t_ile
    tmp_i1(old_max+1:) = 0
    call move_alloc(tmp_i1, t_ile)

    allocate(tmp_r(new_max))
    tmp_r(1:old_max)  = t_cx
    tmp_r(old_max+1:) = 0.0_wp
    call move_alloc(tmp_r, t_cx)

    allocate(tmp_r(new_max))
    tmp_r(1:old_max)  = t_cy
    tmp_r(old_max+1:) = 0.0_wp
    call move_alloc(tmp_r, t_cy)

    allocate(tmp_r(new_max))
    tmp_r(1:old_max)  = t_cz
    tmp_r(old_max+1:) = 0.0_wp
    call move_alloc(tmp_r, t_cz)

    allocate(tmp_r(new_max))
    tmp_r(1:old_max)  = t_ch
    tmp_r(old_max+1:) = 0.0_wp
    call move_alloc(tmp_r, t_ch)
  end subroutine grow_local_arrays

  !-------------------------------------------------------------------------
  ! Stop the run with a message from rank 0 (the tree is built on every rank).
  !-------------------------------------------------------------------------
  subroutine abort_octree(message)
    use mpi
    character(len=*), intent(in) :: message
    integer :: ierr

    if (mpar%p_rank == 0) write(*,'(2a)') 'ERROR: ', message
    flush(6)
    call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
  end subroutine abort_octree

end module octree_mod
