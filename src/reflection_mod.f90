module reflection_mod
!--- Reflection symmetry of a Cartesian grid (par%xyz_symmetry: the planes
!--- x = 0, y = 0 and z = 0; par%z_symmetry: the plane z = 0).
!---
!--- The input describes the fundamental domain (the positive octant or the
!--- upper half-space): the cell counts par%nx, par%ny, par%nz and a density
!--- file count the cells of that domain, and a listed point source must lie in
!--- it. An even count along a reflected axis starts at the plane; an odd count
!--- has its first cell centered on the plane, half of it in the fundamental
!--- domain. The transport uses the full physical grid reconstructed from these
!--- cells (2n cells for an even count, 2n-1 for an odd one), so every ray --
!--- interaction, peel-off and observer -- is traced with open faces through
!--- the full box, while the cell opacities are stored once, in the fundamental
!--- order. A point source off a reflection plane has an image across it; each
!--- image is a source of the same luminosity.
  use define, only : wp, grid_type
  use random, only : rand_number
  implicit none
  private
  public :: reflected_axis, input_shape, transport_shape
  public :: reflection_grid, fundamental_ijk, cartesian_extinction, cell_images
  public :: point_images, mirror_point

  logical :: reflected_axis(3) = .false.
  integer :: input_shape(3), transport_shape(3)
contains
  !---------------------------------------------------------------
  subroutine reflection_grid(shape)
  !--- Cell counts of the full grid from those of the fundamental domain.
  integer, intent(in) :: shape(3)
  input_shape = shape
  !--- An odd reduced axis includes one whole cell centered on the plane.
  transport_shape = merge(2*shape-mod(shape,2), shape, reflected_axis)
  end subroutine reflection_grid
  !---------------------------------------------------------------
  pure function fundamental_ijk(ijk) result(q)
  !--- Indices of the stored (fundamental) cell of full-grid cell ijk.
  integer, intent(in) :: ijk(3)
  integer :: q(3), positive(3)
  positive = ijk-(transport_shape-input_shape)
  q = merge(max(positive, 1+mod(input_shape,2)-positive), ijk, reflected_axis)
  end function fundamental_ijk
  !---------------------------------------------------------------
  pure real(wp) function cartesian_extinction(grid, i, j, k) result(extinction)
  !--- Extinction coefficient of full-grid cell (i,j,k).
  type(grid_type), intent(in) :: grid
  integer,         intent(in) :: i, j, k
  integer :: q(3)
  if (any(reflected_axis)) then
     q = fundamental_ijk([i,j,k])
     extinction = grid%rhokap(q(1),q(2),q(3))
  else
     extinction = grid%rhokap(i,j,k)
  endif
  end function cartesian_extinction
  !---------------------------------------------------------------
  pure integer function cell_images(i, j, k)
  !--- Number of full-grid cells represented by stored cell (i,j,k): 2 for
  !--- each reflected axis, except for a cell centered on the plane.
  integer, intent(in) :: i, j, k
  cell_images = 2**count(reflected_axis .and. .not.([i,j,k] == 1 .and. mod(input_shape,2) == 1))
  end function cell_images
  !---------------------------------------------------------------
  pure integer function point_images(x, y, z)
  !--- Number of distinct images of a point source at (x,y,z).
  real(wp), intent(in) :: x, y, z
  point_images = 2**count(reflected_axis .and. [x,y,z] /= 0.0_wp)
  end function point_images
  !---------------------------------------------------------------
  subroutine mirror_point(x, y, z)
  !--- Replaces a point source position by one of its images, each with equal
  !--- probability (the images have equal luminosity).
  real(wp), intent(inout) :: x, y, z
  real(wp) :: pos(3)
  integer  :: i
  if (.not. any(reflected_axis)) return
  pos = [x,y,z]
  do i = 1, 3
     if (.not. reflected_axis(i) .or. pos(i) == 0.0_wp) cycle
     if (rand_number() < 0.5_wp) pos(i) = -pos(i)
  enddo
  x = pos(1);  y = pos(2);  z = pos(3)
  end subroutine mirror_point
end module reflection_mod
