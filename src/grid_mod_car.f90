module grid_mod
  use define
  use reflection_mod, only: reflection_grid, input_shape, transport_shape, reflected_axis, fundamental_ijk, cell_images, &
                            point_extinction_cells
  use utility
  use memory_mod
  !use read_mod
  implicit none
contains

  !---------------------------------------------------------------------------------
  subroutine grid_create(grid)
  use define
  use mpi
  use read_mod
  implicit none
  type(grid_type), intent(inout) :: grid

  ! local variables
  integer :: status, unit
  integer :: offset(3),q(3)
  integer :: i,j,k
  integer :: idx1,idx2,idx3,icen,jcen,kcen
  integer :: nxcen,nycen,nzcen
  real(kind=wp) :: taueq,taupole
  real(kind=wp) :: dens
  real(kind=wp) :: xx,yy,zz,rr,pp,tanp
  real(kind=wp) :: rmin_positive
  logical :: plummer_scale_set
  character(len=128) :: dens_out

  integer :: ierr

  ! external density, temperature, and velocity field files.
  if (len_trim(par%density_file) > 0) then
     !call get_dimension(trim(par%density_file),par%nx,par%ny,par%nz,par%xmax,par%ymax,par%zmax,status,&
     call get_dimension(trim(par%density_file),par%nx,par%ny,par%nz,status,&
                                               reduce_factor=par%reduce_factor)
     if (status /= 0 .and. mpar%p_rank == 0) then
        write(*,*) 'Density File ',trim(par%density_file),' does not have Dimensional Information!'
        write(*,*) 'You need to specify xmax, ymax, zmax, nx, ny, nz in input parameter file!'
     endif
  endif

  call reflection_grid([par%nx,par%ny,par%nz])
  par%nx=transport_shape(1); par%ny=transport_shape(2); par%nz=transport_shape(3)
  !--- grid's cell faces.
  grid%nx   = par%nx
  grid%ny   = par%ny
  grid%nz   = par%nz
  grid%xmax = par%xmax
  grid%ymax = par%ymax
  grid%zmax = par%zmax
  grid%rmax = par%rmax

  ! center of grid system is always located at (x,y,z) = (0,0,0).
  grid%dx=2*grid%xmax/grid%nx; grid%xmin=-grid%xmax
  grid%dy=2*grid%ymax/grid%ny; grid%ymin=-grid%ymax
  grid%dz=2*grid%zmax/grid%nz; grid%zmin=-grid%zmax
  grid%xrange = grid%xmax - grid%xmin
  grid%yrange = grid%ymax - grid%ymin
  grid%zrange = grid%zmax - grid%zmin

  !--- center indices.
  offset=transport_shape-input_shape
  q=fundamental_ijk((transport_shape+1)/2)
  nxcen=q(1); nycen=q(2); nzcen=q(3)

  ! allocate shared memories for xface, yface, zface
  call create_shared_mem(grid%xface, [grid%nx+1])
  call create_shared_mem(grid%yface, [grid%ny+1])
  call create_shared_mem(grid%zface, [grid%nz+1])
  if (mpar%h_rank == 0) then
     grid%xface(:) = [ ((i-1)*grid%dx + grid%xmin, i=1,grid%nx+1) ]
     grid%yface(:) = [ ((j-1)*grid%dy + grid%ymin, j=1,grid%ny+1) ]
     grid%zface(:) = [ ((k-1)*grid%dz + grid%zmin, k=1,grid%nz+1) ]
  endif

  ! allocate shared memories for rhokap
  call create_shared_mem(grid%rhokap, input_shape)
  call point_extinction_cells(grid)
  if (mpar%h_rank == 0) then
     grid%rhokap(:,:,:) = 0.0_wp
  endif
  call MPI_BARRIER(MPI_COMM_WORLD, ierr)

  !---- Density Setup
  if (mpar%h_rank == 0) then
     if (len_trim(par%density_file) == 0) then
        !--- Note distance unit = 1 when no physical distance unit is provided. (2017-06-27)
        !--- SED/dust-emission mode needs a physical length scale for absolute
        !--- J_lambda and dust temperatures, so it keeps the user's distance_unit
        !--- (1 code unit = 1 distance_unit); the legacy scattering path stays
        !--- unit-agnostic (forced to 1) to preserve its output normalization.
        if (.not. par%use_sed) then
           par%distance_unit  = ''
           par%distance2cm    = 1.0_wp
        endif
        grid%rhokap(:,:,:) = 1.0_wp
     else
        call read_3D(trim(par%density_file),grid%rhokap,reduce_factor=par%reduce_factor,centering=par%centering)
        do k=1,input_shape(3)
           grid%rhokap(:,:,k) = grid%rhokap(:,:,k) * par%cext_dust * par%distance2cm
        enddo
     endif
  endif

  if (mpar%h_rank == 0) then
    !--- a Plummer profile needs a radial scale length; an unset one is NaN and
    !--- must not reach the comparison in the geometry branch below.
    plummer_scale_set = .false.
    if (is_finite(par%density_rscale)) plummer_scale_set = par%density_rscale > 0.0_wp

    ! Cylindrical Geometry
    if (trim(par%geometry) == 'cylinder') then
       if (is_finite(par%density_zscale)) then
         do k=1,input_shape(3)
            zz = (grid%zface(k+offset(3))+grid%zface(k+1+offset(3)))/2.0_wp
            if (trim(par%density_zprofile) == 'sech') then
               grid%rhokap(:,:,k) = grid%rhokap(:,:,k)/cosh(zz/par%density_zscale)**2
            else
               grid%rhokap(:,:,k) = grid%rhokap(:,:,k)*exp(-abs(zz) / par%density_zscale)
            endif
         enddo
       endif
       tanp = tan(par%spiral_pitch*pi/180.0_wp)
       do j=1,input_shape(2)
         yy = (grid%yface(j+offset(2))+grid%yface(j+1+offset(2)))/2.0_wp
         do i=1,input_shape(1)
           xx = (grid%xface(i+offset(1))+grid%xface(i+1+offset(1)))/2.0_wp
           rr = sqrt(xx**2 + yy**2)
           if (par%rmax > 0.0 .and. rr > par%rmax) grid%rhokap(i,j,:) = 0.0_wp
           if (is_finite(par%density_rscale))      grid%rhokap(i,j,:) = grid%rhokap(i,j,:)*exp(-rr / par%density_rscale)
           if (par%spiral_m > 0 .and. par%spiral_amp /= 0 .and. rr > 0.0_wp) then
              pp = atan2(yy, xx)
              grid%rhokap(i,j,:) = grid%rhokap(i,j,:) * &
                 (1.0_wp + par%spiral_amp*sin(par%spiral_m*(log(rr)/tanp - pp)))
           endif
         enddo
       enddo
    ! Spherical Geometry
    else if (trim(par%geometry) == 'sphere') then
       !--- the cell nearest the origin, and the origin cell itself, are located
       !--- while the density is filled in; a negative power law diverges at the
       !--- origin, so that cell takes the density of its nearest neighbor.
       !--- These are set here rather than inside the loop, so they are defined
       !--- whichever branch the loop takes.
       icen = -1;  jcen = -1;  kcen = -1
       idx1 =  1;  idx2 =  1;  idx3 =  1
       rmin_positive = sqrt(par%xmax**2 + par%ymax**2 + par%zmax**2)
       do k=1,input_shape(3)
         zz = (grid%zface(k+offset(3))+grid%zface(k+1+offset(3)))/2.0_wp
         do j=1,input_shape(2)
           yy = (grid%yface(j+offset(2))+grid%yface(j+1+offset(2)))/2.0_wp
           do i=1,input_shape(1)
             xx = (grid%xface(i+offset(1))+grid%xface(i+1+offset(1)))/2.0_wp
             rr = sqrt(xx**2 + yy**2 + zz**2)
             if (par%rmax > 0.0 .and. rr > par%rmax) grid%rhokap(i,j,k) = 0.0_wp
             if (is_finite(par%density_rscale)) then
                grid%rhokap(i,j,k) = grid%rhokap(i,j,k)*exp(-rr / par%density_rscale)
             else if (is_finite(par%density_powerlaw_index)) then
                if (par%density_powerlaw_index > 0.0_wp .or. rr > 0.0_wp) then
                   grid%rhokap(i,j,k) = grid%rhokap(i,j,k)*rr**(par%density_powerlaw_index)
                endif
                if (par%density_powerlaw_index < 0.0_wp) then
                   if (rr > 0.0_wp .and. rr < rmin_positive) then
                      idx1 = i
                      idx2 = j
                      idx3 = k
                      rmin_positive = rr
                   endif
                   if (rr == 0.0_wp) then
                      icen = i
                      jcen = j
                      kcen = k
                   endif
                endif
             endif
           enddo
         enddo
       enddo
       !--- an unset power-law index is NaN, which must not reach the comparison.
       if (is_finite(par%density_powerlaw_index)) then
          if (par%density_powerlaw_index < 0.0_wp .and. icen > 0 .and. jcen > 0 .and. kcen > 0) then
             grid%rhokap(icen,jcen,kcen) = grid%rhokap(idx1,idx2,idx3)
          endif
       endif
    else if (trim(par%geometry) == 'Plummer' .and. plummer_scale_set) then
       if (.not. is_finite(par%density_powerlaw_index)) par%density_powerlaw_index = 1.8
       do k=1,input_shape(3)
         zz = (grid%zface(k+offset(3))+grid%zface(k+1+offset(3)))/2.0_wp
         do j=1,input_shape(2)
           yy = (grid%yface(j+offset(2))+grid%yface(j+1+offset(2)))/2.0_wp
           do i=1,input_shape(1)
             xx = (grid%xface(i+offset(1))+grid%xface(i+1+offset(1)))/2.0_wp
             rr = sqrt(xx**2 + yy**2 + zz**2)
             if (par%rmax > 0.0 .and. rr > par%rmax) grid%rhokap(i,j,k) = 0.0_wp
             grid%rhokap(i,j,k) = grid%rhokap(i,j,k)/(1.0_wp + (rr/par%density_rscale)**2)**(par%density_powerlaw_index/2.0_wp)
           enddo
         enddo
       enddo 
    endif
  endif

  ! Normalize density if density is not given in a physical unit (hydrogen number per cm^3).
  ! Note that normalization is done even when the density is not a constant.
  if (mpar%h_rank == 0) then
     if (par%taumax > 0.0_wp) then
        taupole = midplane_optical_depth(grid%rhokap(nxcen,nycen,:),grid%dz,merge(1+mod(input_shape(3),2),0,reflected_axis(3)))
        if (taupole<=0) error stop 'Cannot set taumax on an empty polar column'
        dens = par%taumax/taupole
        grid%rhokap(:,:,:) = grid%rhokap(:,:,:) * dens
     else if (par%tauhomo > 0.0_wp) then
        dens = mean_positive_extinction(grid%rhokap)
        if (.not.(dens>0.0_wp)) error stop 'Cannot set tauhomo on an empty grid'
        do k=1,input_shape(3)
           grid%rhokap(:,:,k) = grid%rhokap(:,:,k)*(par%tauhomo/grid%zmax)/dens
        enddo
     endif
  endif
  call MPI_BARRIER(MPI_COMM_WORLD, ierr)

  !--- Calculate equatorial and polar optical depths
  if (mpar%p_rank == 0) then
     taueq = midplane_optical_depth(grid%rhokap(:,nycen,nzcen),grid%dx,merge(1+mod(input_shape(1),2),0,reflected_axis(1)))
     taupole = midplane_optical_depth(grid%rhokap(nxcen,nycen,:),grid%dz,merge(1+mod(input_shape(3),2),0,reflected_axis(3)))
     dens        = mean_positive_extinction(grid%rhokap)
     par%tauhomo = dens*grid%zmax
     par%taumax  = taupole
  endif
  !--- every rank keeps the realized depths (the tau scan takes its reference
  !--- from them on all ranks).
  call MPI_BCAST(par%taumax,  1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
  call MPI_BCAST(par%tauhomo, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)

  !--- print out important parameters (not for the placeholder box grid of
  !--- the clump and AMR media, whose depths their own setup prints).
  if (mpar%p_rank == 0 .and. trim(par%grid_type) /= 'clump' .and. trim(par%grid_type) /= 'amr') then
     write(6,'(a,es16.3)') 'tau_equat (dust) : ',taueq
     write(6,'(a,es16.3)') 'tau_pole  (dust) : ',taupole
     write(6,'(a,es16.3)') 'tau_homo  (dust) : ',par%tauhomo
  endif
  end subroutine grid_create

  real(wp) function mean_positive_extinction(opacity) result(mean)
    real(wp),intent(in) :: opacity(:,:,:)
    integer :: i,j,k,ic,copies,positive
    mean=0; positive=0; ic=0
    do k=1,size(opacity,3)
       do j=1,size(opacity,2)
          do i=1,size(opacity,1)
             ic=ic+1
             if(opacity(i,j,k)<=0) cycle
             copies=cell_images(ic)
             mean=mean+copies*opacity(i,j,k)
             positive=positive+copies
          enddo
       enddo
    enddo
    if(positive>0) mean=mean/positive
  end function

  ! Optical depth from the midplane to the outer face of a symmetric column.
  ! A reduced grid with reflection index 2 includes the entire central cell.
  pure real(wp) function midplane_optical_depth(opacity,spacing,reflection_index) result(tau)
    real(wp), intent(in) :: opacity(:),spacing
    integer, intent(in) :: reflection_index
    tau=sum(opacity*spacing)
    select case(reflection_index)
    case(0)
       tau=tau/2
    case(2)
       tau=tau-opacity(1)*spacing/2
    end select
  end function midplane_optical_depth

  !------------------------------------
  subroutine grid_destroy(grid)
  use define
  use mpi
  implicit none
  type(grid_type), intent(inout) :: grid
  integer :: ierr

  call destroy_shared_mem_all()
  nullify(grid%rhokap_cells)
  end subroutine grid_destroy
  !=================================================
end module grid_mod
