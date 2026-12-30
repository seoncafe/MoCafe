module grid_mod_amr
!---------------------------------------------------------------------------
! AMR grid setup for MoCafe (dust-only, par%grid_type = 'amr').
!
! Reads a generic AMR file (FITS/HDF5/text) of leaf cells, builds the octree
! (octree_mod), computes the per-leaf grey dust opacity per par%dust_model,
! and normalizes it to the system target par%taumax (radial pole) or
! par%tauhomo (volume average).  A small vestigial Cartesian box grid is then
! built (grid_create) only so the observer/output machinery runs unchanged --
! the transport uses amr_grid, not grid%rhokap.  Dust-only slim of LaRT's
! grid_mod_amr.f90 (no frequency grid, emissivity, velocity, or Voigt); see
! docs/MoCafe_amr.tex.
!
! The box is recentred on the origin (MoCafe convention: box centered at 0).
!---------------------------------------------------------------------------
  use grid_mod
  use octree_mod
  use read_generic_amr_mod
  use physics_amr_mod
  implicit none

  public :: grid_create_amr, grid_destroy_amr

contains

  !=========================================================================
  subroutine grid_create_amr(grid)
  use define
  use mpi
  implicit none
  type(grid_type), intent(inout) :: grid

  real(wp), allocatable :: xleaf(:), yleaf(:), zleaf(:)
  integer,  allocatable :: lev(:)
  integer,  allocatable :: row_of_leaf(:)   ! row of the leaf list each leaf comes from
  real(wp), allocatable :: nH(:)
  real(wp), allocatable :: Zarr(:), xHIarr(:), ndustarr(:)
  logical  :: have_Z, have_xHI, have_ndust
  integer  :: nleaf, il, ierr
  real(wp) :: boxlen, ox, oy, oz, cxb, cyb, czb, half
  real(wp) :: Zuse, rho, taupole, tauhomo_real, vol, volsum, kapsum, opac_norm
  character(len=128) :: saved_distance_unit
  real(wp) :: saved_distance2cm

  if (trim(par%amr_type) == 'ramses') then
     if (mpar%p_rank == 0) write(*,'(a)') &
        'ERROR: amr_type = ''ramses'' is not read directly; convert with '// &
        'python/AMR_grid/convert_ramses_to_generic.py first.'
     flush(6)
     call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
  end if
  if (len_trim(par%amr_file) == 0) then
     if (mpar%p_rank == 0) write(*,'(a)') 'ERROR: par%amr_file is empty (grid_type=amr).'
     flush(6)
     call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
  end if

  !--- read leaf data (every rank; identical read-only data).
  call generic_amr_read(trim(par%amr_file), xleaf, yleaf, zleaf, lev, &
       nH, nleaf, boxlen, &
       metallicity=Zarr, xHI=xHIarr, ndust=ndustarr, &
       origin_x=ox, origin_y=oy, origin_z=oz)
  have_Z     = allocated(Zarr)
  have_xHI   = allocated(xHIarr)
  have_ndust = allocated(ndustarr)

  !--- recenter the box on the origin: shift leaf coords by the box center.
  cxb = ox + 0.5_wp*boxlen;  cyb = oy + 0.5_wp*boxlen;  czb = oz + 0.5_wp*boxlen
  xleaf = xleaf - cxb;  yleaf = yleaf - cyb;  zleaf = zleaf - czb
  half  = 0.5_wp * boxlen
  !--- par%rmax is left as given: the domain is the box, and a uniform source
  !--- without a positive radius samples the whole box. Reflection and
  !--- periodicity are rejected for AMR in read_input.
  par%xmax = half;  par%ymax = half;  par%zmax = half

  if (mpar%p_rank == 0) then
     write(*,'(a,i12)')   ' AMR: nleaf      = ', nleaf
     write(*,'(a,f12.5)') ' AMR: boxlen     = ', boxlen
     write(*,'(a,a)')     ' AMR: dust_model = ', trim(par%dust_model)
  end if

  !--- build the octree (shared memory).  The leaves are in Morton order and
  !--- the holes of the file are filled with leaves of an empty medium
  !--- (octree_mod): put the columns of the file in that order.
  call amr_build_tree(xleaf, yleaf, zleaf, lev, nleaf, &
                      -half, half, -half, half, -half, half, row_of_leaf)
  if (allocated(row_of_leaf)) then
     call put_in_leaf_order(nH, row_of_leaf)
     call put_in_leaf_order(Zarr, row_of_leaf)
     call put_in_leaf_order(xHIarr, row_of_leaf)
     call put_in_leaf_order(ndustarr, row_of_leaf)
     deallocate(row_of_leaf)
  end if
  call amr_alloc_phys()

  !--- grey dust opacity of each leaf (h_rank=0 fills the shared array).
  if (mpar%h_rank == 0) then
     do il = 1, amr_grid%nleaf
        select case (trim(par%dust_model))
        case ('from_file')
           if (.not. have_ndust) then
              if (mpar%p_rank == 0) write(*,'(a)') &
                 'ERROR: dust_model=''from_file'' requires an ndust column.'
              flush(6)
              call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
           end if
           rho = ndustarr(il) * par%cext_dust * par%distance2cm
        case ('laursen09')
           if (.not. have_xHI) then
              if (mpar%p_rank == 0) write(*,'(a)') &
                 'ERROR: dust_density_law=''laursen09'' requires an xHI column '// &
                 '(T->xHI CIE is deferred with temperature).'
              flush(6)
              call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
           end if
           if (have_Z) then
              Zuse = Zarr(il)
           else
              Zuse = par%Z_global
           end if
           rho = laursen09_ndust(nH(il), xHIarr(il), Zuse, par%Z_ref, par%f_ion_dust) &
                 * par%cext_dust * par%relative_DGR * par%distance2cm
        case default   ! 'global_dgr'
           rho = nH(il) * par%cext_dust * par%relative_DGR * par%distance2cm
        end select
        amr_grid%rhokap(il) = rho
     end do
  end if
  call MPI_BARRIER(mpar%hostcomm, ierr)

  !--- normalize to the system target (rank 0 computes the factor; broadcast).
  opac_norm = 1.0_wp
  if (mpar%p_rank == 0) then
     if (par%taumax > 0.0_wp) then
        taupole = amr_pole_tau()
        if (taupole > 0.0_wp) opac_norm = par%taumax / taupole
     else if (par%tauhomo > 0.0_wp) then
        volsum = 0.0_wp;  kapsum = 0.0_wp
        do il = 1, amr_grid%nleaf
           vol = (2.0_wp * amr_grid%ch(amr_grid%icell_of_leaf(il)))**3
           if (amr_grid%rhokap(il) > 0.0_wp) then
              volsum = volsum + vol
              kapsum = kapsum + amr_grid%rhokap(il) * vol
           end if
        end do
        if (kapsum > 0.0_wp .and. volsum > 0.0_wp) &
           opac_norm = par%tauhomo / (kapsum / volsum * half)
     end if
  end if
  call MPI_BCAST(opac_norm, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
  if (opac_norm /= 1.0_wp .and. mpar%h_rank == 0) then
     do il = 1, amr_grid%nleaf
        amr_grid%rhokap(il) = amr_grid%rhokap(il) * opac_norm
     end do
  end if
  call MPI_BARRIER(mpar%hostcomm, ierr)

  !--- realized system scalars (after normalization), reported to par.
  saved_distance_unit = par%distance_unit
  saved_distance2cm   = par%distance2cm
  if (par%nx < 2) par%nx = 2
  if (par%ny < 2) par%ny = 2
  if (par%nz < 2) par%nz = 2
  call grid_create(grid)                 ! vestigial box grid for observer/output
  par%distance_unit = saved_distance_unit
  par%distance2cm   = saved_distance2cm
  if (mpar%h_rank == 0) grid%rhokap(:,:,:) = 0.0_wp
  call MPI_BARRIER(mpar%hostcomm, ierr)

  if (mpar%p_rank == 0) then
     taupole      = amr_pole_tau()
     volsum = 0.0_wp;  kapsum = 0.0_wp
     do il = 1, amr_grid%nleaf
        vol = (2.0_wp * amr_grid%ch(amr_grid%icell_of_leaf(il)))**3
        if (amr_grid%rhokap(il) > 0.0_wp) then
           volsum = volsum + vol
           kapsum = kapsum + amr_grid%rhokap(il) * vol
        end if
     end do
     tauhomo_real = 0.0_wp
     if (volsum > 0.0_wp) tauhomo_real = kapsum / volsum * half
     par%taumax  = taupole
     par%tauhomo = tauhomo_real
     write(*,'(a,es14.5)') ' AMR derived: taumax (pole)   = ', par%taumax
     write(*,'(a,es14.5)') ' AMR derived: tauhomo (volavg)= ', par%tauhomo
     write(*,'(a,3i5)')    ' AMR box grid: nx,ny,nz = ', grid%nx, grid%ny, grid%nz
  end if
  call MPI_BCAST(par%taumax,  1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
  call MPI_BCAST(par%tauhomo, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)

  if (allocated(xleaf)) deallocate(xleaf, yleaf, zleaf, lev, nH)
  if (allocated(Zarr))     deallocate(Zarr)
  if (allocated(xHIarr))   deallocate(xHIarr)
  if (allocated(ndustarr)) deallocate(ndustarr)
  end subroutine grid_create_amr

  !=========================================================================
  ! Radial dust optical depth from the box center to the +z edge (the AMR
  ! analog of the Cartesian "taupole").  A small transverse offset keeps the
  ! ray off the axis-aligned cell faces.  Called on rank 0 only.
  !=========================================================================
  real(wp) function amr_pole_tau() result(tau)
  implicit none
  type(ray_walk_type) :: ray
  integer  :: il
  real(wp) :: seg, off
  tau = 0.0_wp
  off = amr_grid%L_box / real(2**(amr_grid%levelmax+3), wp)   ! << smallest leaf
  il  = amr_find_leaf(off, off, 0.0_wp)
  if (il <= 0) return
  call ray_walk_start(ray, il, off, off, 0.0_wp, 0.0_wp, 0.0_wp, 1.0_wp)
  do while (ray%il > 0)
     call ray_walk_segment(ray, seg)
     tau = tau + amr_grid%rhokap(ray%il)*seg
     call ray_walk_cross(ray)
  end do
  end function amr_pole_tau

  !=========================================================================
  ! Put an array over the rows of the leaf file in the order of the leaves of
  ! the tree.  A leaf that fills a hole (row 0) is an empty medium: 0.
  !=========================================================================
  subroutine put_in_leaf_order(values, row_of_leaf)
  implicit none
  real(wp), allocatable, intent(inout) :: values(:)
  integer,               intent(in)    :: row_of_leaf(:)
  real(wp), allocatable :: ordered(:)
  integer :: il

  if (.not. allocated(values)) return
  allocate(ordered(size(row_of_leaf)))
  do il = 1, size(row_of_leaf)
     if (row_of_leaf(il) > 0) then
        ordered(il) = values(row_of_leaf(il))
     else
        ordered(il) = 0.0_wp
     end if
  end do
  call move_alloc(ordered, values)
  end subroutine put_in_leaf_order

  !=========================================================================
  subroutine grid_destroy_amr(grid)
  use define
  implicit none
  type(grid_type), intent(inout) :: grid
  ! grid_destroy frees ALL shared-memory windows (box grid + octree); just
  ! nullify the AMR pointers afterwards.
  call grid_destroy(grid)
  nullify(amr_grid%children, amr_grid%ileaf, amr_grid%icell_of_leaf, &
          amr_grid%cx, amr_grid%cy, amr_grid%cz, amr_grid%ch, &
          amr_grid%leaf_table, amr_grid%rhokap)
  amr_grid%ncells = 0
  amr_grid%nleaf  = 0
  amr_grid%nrow   = 0
  end subroutine grid_destroy_amr

end module grid_mod_amr
