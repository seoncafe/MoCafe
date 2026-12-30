module cellinfo_mod
  use reflection_mod, only: cartesian_extinction
!--- Grid-agnostic cell accessors (MoCafe v2.00) so the dust-emission stages
!--- (J_lambda tally, dust emission, B&W, MRW, all-sky) treat the Cartesian
!--- grid and the AMR octree the same way.  A "cell" is addressed by a linear
!--- id: for 'car' it is (k-1)*nx*ny + (j-1)*nx + i over the regular grid; for
!--- 'amr' it is the leaf index (1..nleaf).  Opacity, code-unit volume, and
!--- center are returned per cell; the photon's current cell id is derived from
!--- its Cartesian indices ('car') or its leaf index ('amr').
  use define
  use clump_mod, only: N_clumps, cl_radius, cl_x, cl_y, cl_z, cl_rhokap
  use octree_mod, only : amr_grid, leaf_of_row
  implicit none
  private
  public :: ncell_total, cell_id_of_photon, cell_rhokap, cell_volume, cell_center, &
            cell_random_position, cell_random_position_u, cell_center_photon, car_ijk

  public :: write_grid_units, write_leaf_sizes, cell_of_row, nrow_leaf_output

contains
  subroutine write_grid_units(file, status)
  use iofile_mod, only: io_file_type, io_put_keyword
  type(io_file_type), intent(inout) :: file
  integer, intent(inout) :: status
  call io_put_keyword(file,'GRIDTYPE',trim(par%grid_type),'cell geometry',status)
  call io_put_keyword(file,'DIST_CM',par%distance2cm,'centimeters in one code length',status)
  end subroutine write_grid_units

  subroutine write_leaf_sizes(file, status)
  use iofile_mod, only: io_file_type, io_append_image, io_put_keyword
  type(io_file_type), intent(inout) :: file
  integer, intent(inout) :: status
  real(wp), allocatable :: size_code(:)
  integer :: i
  if (par%grid_type == 'clump') then
     allocate(size_code(N_clumps))
     size_code = 2.0_wp * cl_radius(1:N_clumps)
     call io_append_image(file,size_code,status,bitpix=-64)
     call io_put_keyword(file,'EXTNAME','LeafSize','diameter; V = (pi/6)(size DIST_CM)^3',status)
     size_code = size_code * cl_rhokap(1:N_clumps)
     call io_append_image(file,size_code,status,bitpix=-64)
     call io_put_keyword(file,'EXTNAME','TauRef','diameter extinction depth at lambda_ref',status)
  else if (par%grid_type == 'amr') then
     allocate(size_code(amr_grid%nrow))
     do i = 1, amr_grid%nrow
        size_code(i) = 2.0_wp * amr_grid%ch(amr_grid%icell_of_leaf(cell_of_row(i)))
     enddo
     call io_append_image(file,size_code,status,bitpix=-64)
     call io_put_keyword(file,'EXTNAME','LeafSize','edge; V = (size DIST_CM)^3',status)
  endif
  end subroutine write_leaf_sizes

  !---------------------------------------------------------------
  !--- rows of an array of leaves or clumps in an output file: the leaves of
  !--- the leaf file (those that fill its holes are not written), or the clumps.
  integer function nrow_leaf_output() result(n)
  if (par%grid_type == 'amr') then
     n = amr_grid%nrow
  else
     n = int(N_clumps)
  endif
  end function nrow_leaf_output

  !---------------------------------------------------------------
  !--- cell written in a row of an array of leaves or clumps in an output
  !--- file.  The leaves of an octree are in Morton order in memory
  !--- (octree_mod) and are written in the order of the leaf file; the
  !--- clumps are written in their own order.  On rank 0 only.
  integer function cell_of_row(row) result(ic)
  integer, intent(in) :: row
  if (par%grid_type == 'amr') then
     ic = leaf_of_row(row)
  else
     ic = row
  endif
  end function cell_of_row

  !---------------------------------------------------------------
  integer function ncell_total(grid) result(n)
  type(grid_type), intent(in) :: grid
  if (par%grid_type == 'clump') then
     n = int(N_clumps)
  else if (par%grid_type == 'amr') then
     n = amr_grid%nleaf
  else
     n = grid%nx*grid%ny*grid%nz
  endif
  end function ncell_total

  !---------------------------------------------------------------
  !--- linear cell id of a photon's current cell.
  integer function cell_id_of_photon(photon, grid) result(ic)
  type(photon_type), intent(in) :: photon
  type(grid_type),   intent(in) :: grid
  if (par%grid_type == 'clump') then
     ic = photon%icell_clump
  else if (par%grid_type == 'amr') then
     ic = photon%icell_amr
  else
     ic = (photon%kcell-1)*grid%nx*grid%ny + (photon%jcell-1)*grid%nx + photon%icell
  endif
  end function cell_id_of_photon

  !---------------------------------------------------------------
  real(kind=wp) function cell_rhokap(grid, ic) result(rhk)
  type(grid_type), intent(in) :: grid
  integer,         intent(in) :: ic
  integer :: i, j, k
  if (par%grid_type == 'clump') then
     rhk = 0.0_wp
     if (ic > 0) rhk = cl_rhokap(ic)
  else if (par%grid_type == 'amr') then
     rhk = amr_grid%rhokap(ic)
  else
     call car_ijk(grid, ic, i, j, k)
     rhk = cartesian_extinction(grid,i,j,k)
  endif
  end function cell_rhokap

  !---------------------------------------------------------------
  real(kind=wp) function cell_volume(grid, ic) result(vol)
  type(grid_type), intent(in) :: grid
  integer,         intent(in) :: ic
  integer :: icell
  if (par%grid_type == 'clump') then
     vol = fourpi/3.0_wp * cl_radius(ic)**3
  else if (par%grid_type == 'amr') then
     icell = amr_grid%icell_of_leaf(ic)
     vol   = (2.0_wp*amr_grid%ch(icell))**3
  else
     vol   = grid%dx*grid%dy*grid%dz
  endif
  end function cell_volume

  !---------------------------------------------------------------
  subroutine cell_center(grid, ic, x, y, z)
  type(grid_type), intent(in)  :: grid
  integer,         intent(in)  :: ic
  real(kind=wp),   intent(out) :: x, y, z
  integer :: i, j, k, icell
  if (par%grid_type == 'clump') then
     x = cl_x(ic)
     y = cl_y(ic)
     z = cl_z(ic)
  else if (par%grid_type == 'amr') then
     icell = amr_grid%icell_of_leaf(ic)
     x = amr_grid%cx(icell);  y = amr_grid%cy(icell);  z = amr_grid%cz(icell)
  else
     call car_ijk(grid, ic, i, j, k)
     x = (grid%xface(i)+grid%xface(i+1))*0.5_wp
     y = (grid%yface(j)+grid%yface(j+1))*0.5_wp
     z = (grid%zface(k)+grid%zface(k+1))*0.5_wp
  endif
  end subroutine cell_center

  !---------------------------------------------------------------
  !--- sample a uniform random position inside cell ic and set the photon's
  !--- cell indices (car) or leaf index (amr) accordingly.
  subroutine cell_random_position(grid, ic, photon)
  use random, only : rand_number
  type(grid_type),   intent(in)    :: grid
  integer,           intent(in)    :: ic
  type(photon_type), intent(inout) :: photon
  integer :: i, j, k, icell
  real(kind=wp) :: h, u1, u2, u3
  if (par%grid_type == 'clump') then
     u1 = rand_number()
     u2 = rand_number()
     u3 = rand_number()
     call cell_random_position_u(grid, ic, photon, u1, u2, u3)
  else if (par%grid_type == 'amr') then
     icell = amr_grid%icell_of_leaf(ic)
     h = amr_grid%ch(icell)
     photon%x = amr_grid%cx(icell) + (2.0_wp*rand_number()-1.0_wp)*h
     photon%y = amr_grid%cy(icell) + (2.0_wp*rand_number()-1.0_wp)*h
     photon%z = amr_grid%cz(icell) + (2.0_wp*rand_number()-1.0_wp)*h
     photon%icell_amr = ic
  else
     call car_ijk(grid, ic, i, j, k)
     photon%x = grid%xface(i) + grid%dx*rand_number()
     photon%y = grid%yface(j) + grid%dy*rand_number()
     photon%z = grid%zface(k) + grid%dz*rand_number()
     photon%icell = i;  photon%jcell = j;  photon%kcell = k
  endif
  end subroutine cell_random_position

  !---------------------------------------------------------------
  !--- quasi-random variant of cell_random_position: the three position
  !--- uniforms are supplied (from the scrambled Sobol point) instead of drawn
  !--- from rand_number().  The sampled distribution is unchanged.
  subroutine cell_random_position_u(grid, ic, photon, u1, u2, u3)
  type(grid_type),   intent(in)    :: grid
  integer,           intent(in)    :: ic
  type(photon_type), intent(inout) :: photon
  real(kind=wp),     intent(in)    :: u1, u2, u3
  integer :: i, j, k, icell
  real(kind=wp) :: h, mu, rho
  if (par%grid_type == 'clump') then
     h = cl_radius(ic)*u1**(1.0_wp/3.0_wp)
     mu = 2.0_wp*u2-1.0_wp
     rho = h*sqrt(max(0.0_wp,1.0_wp-mu*mu))
     photon%x = cl_x(ic) + rho*cos(twopi*u3)
     photon%y = cl_y(ic) + rho*sin(twopi*u3)
     photon%z = cl_z(ic) + h*mu
     call clump_position_indices(grid, ic, photon)
  else if (par%grid_type == 'amr') then
     icell = amr_grid%icell_of_leaf(ic)
     h = amr_grid%ch(icell)
     photon%x = amr_grid%cx(icell) + (2.0_wp*u1-1.0_wp)*h
     photon%y = amr_grid%cy(icell) + (2.0_wp*u2-1.0_wp)*h
     photon%z = amr_grid%cz(icell) + (2.0_wp*u3-1.0_wp)*h
     photon%icell_amr = ic
  else
     call car_ijk(grid, ic, i, j, k)
     photon%x = grid%xface(i) + grid%dx*u1
     photon%y = grid%yface(j) + grid%dy*u2
     photon%z = grid%zface(k) + grid%dz*u3
     photon%icell = i;  photon%jcell = j;  photon%kcell = k
  endif
  end subroutine cell_random_position_u

  !---------------------------------------------------------------
  !--- place a photon at the center of cell ic and set its cell/leaf index
  !--- (used by the emergent-SED ray tracing, which then walks via the
  !--- raytrace_to_edge procedure pointer).
  subroutine cell_center_photon(grid, ic, photon)
  type(grid_type),   intent(in)    :: grid
  integer,           intent(in)    :: ic
  type(photon_type), intent(inout) :: photon
  integer :: i, j, k
  call cell_center(grid, ic, photon%x, photon%y, photon%z)
  if (par%grid_type == 'clump') then
     call clump_position_indices(grid, ic, photon)
  else if (par%grid_type == 'amr') then
     photon%icell_amr = ic
  else
     call car_ijk(grid, ic, i, j, k)
     photon%icell = i;  photon%jcell = j;  photon%kcell = k
  endif
  end subroutine cell_center_photon

  !---------------------------------------------------------------
  subroutine clump_position_indices(grid, ic, photon)
  type(grid_type), intent(in) :: grid
  integer, intent(in) :: ic
  type(photon_type), intent(inout) :: photon
  photon%icell_clump = ic
  photon%icell = max(1,min(grid%nx,floor((photon%x-grid%xmin)/grid%dx)+1))
  photon%jcell = max(1,min(grid%ny,floor((photon%y-grid%ymin)/grid%dy)+1))
  photon%kcell = max(1,min(grid%nz,floor((photon%z-grid%zmin)/grid%dz)+1))
  end subroutine clump_position_indices

  pure subroutine car_ijk(grid, ic, i, j, k)
  type(grid_type), intent(in)  :: grid
  integer,         intent(in)  :: ic
  integer,         intent(out) :: i, j, k
  k = (ic-1)/(grid%nx*grid%ny) + 1
  j = mod((ic-1)/grid%nx, grid%ny) + 1
  i = mod(ic-1, grid%nx) + 1
  end subroutine car_ijk

end module cellinfo_mod
