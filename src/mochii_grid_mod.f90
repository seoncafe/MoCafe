module mochii_grid_mod
  ! Final MoCHII leaves supply both the transport geometry and gas density.
  ! Initial ionization and metallicity alone set the static dust abundance.
  use define
  use octree_mod
  use memory_mod
  use physics_amr_mod, only: laursen09_ndust
  use read_generic_amr_mod, only: generic_amr_read
  use reflection_mod, only: reflection_grid, reflected_axis
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: mochii_grid_create, mochii_center_shift, mochii_optical_depths
  real(wp) :: mochii_center_shift(3)=0
  real(wp),allocatable :: mochii_effective_density(:)
contains
  subroutine mochii_grid_create(grid,xyz,leaf_size,nh,reference_cext)
    use mpi
    type(grid_type),intent(inout) :: grid
    real(wp),intent(in) :: xyz(:,:),leaf_size(:),nh(:)
    real(wp),intent(in) :: reference_cext
    real(wp),allocatable :: position(:,:),x0(:),metal(:),opacity(:)
    integer,allocatable :: levels(:),seen(:)
    real(wp) :: lower(3),upper(3),extent(3),spacing,level_real,scale,tolerance
    integer :: n,il,ic,q(3),shape(3),axis,ierr
    n=size(leaf_size)
    if(n<1.or.size(xyz,1)/=3.or.size(xyz,2)/=n.or.size(nh)/=n) &
         error stop 'Invalid MoCHII leaf array dimensions'
    if(any(.not.ieee_is_finite(xyz)).or.any(.not.ieee_is_finite(leaf_size))) &
         error stop 'Non-finite MoCHII leaf geometry'
    if(any(leaf_size<=0).or.any(.not.ieee_is_finite(nh)).or.any(nh<0)) &
         error stop 'Invalid MoCHII leaf size or hydrogen density'
    if(any(reflected_axis).or.par%reduce_factor/=1.or.par%xy_periodic) &
         error stop 'MoCHII final leaves require unreduced open boundaries without mirror symmetry'
    do axis=1,3
       lower(axis)=minval(xyz(axis,:)-leaf_size/2)
       upper(axis)=maxval(xyz(axis,:)+leaf_size/2)
    enddo
    extent=upper-lower
    tolerance=1.e-10_wp*maxval(extent)
    mochii_center_shift=(upper+lower)/2
    allocate(position(3,n),x0(n),metal(n),opacity(n))
    do axis=1,3
       position(axis,:)=xyz(axis,:)-mochii_center_shift(axis)
    enddo
    if(.not.ieee_is_finite(par%Z_ref).or.par%Z_ref<=0) error stop 'MoCHII dust requires positive Z_ref'
    if(.not.ieee_is_finite(par%f_ion_dust).or.par%f_ion_dust<0.or.par%f_ion_dust>1) &
         error stop 'MoCHII f_ion_dust must lie between zero and one'
    call initial_dust_fields(xyz,leaf_size,nh,x0,metal,reference_cext,scale)
    if(.not.ieee_is_finite(scale).or.scale<0) error stop 'Invalid MoCHII dust normalization'
    if(allocated(mochii_effective_density)) deallocate(mochii_effective_density)
    allocate(mochii_effective_density(n))
    mochii_effective_density=scale*laursen09_ndust(nh,x0,metal,par%Z_ref,par%f_ion_dust)
    opacity=mochii_effective_density*par%cext_dust*par%distance2cm
    if(any(.not.ieee_is_finite(opacity)).or.any(opacity<0)) error stop 'Invalid MoCHII line extinction'
    call line_depths(xyz,leaf_size,opacity,trim(par%grid_type)=='amr',par%taumax,par%tauhomo)
    par%xmax=extent(1)/2; par%ymax=extent(2)/2; par%zmax=extent(3)/2
    select case(trim(par%grid_type))
    case('amr')
       if(any(abs(extent-extent(1))>tolerance)) error stop 'MoCHII AMR domain must be cubic'
       allocate(levels(n))
       do il=1,n
          level_real=log(extent(1)/leaf_size(il))/log(2._wp)
          if(level_real<0.or.level_real>100) error stop 'Invalid MoCHII AMR level'
          levels(il)=nint(level_real)
          if(abs(extent(1)*2._wp**(-levels(il))-leaf_size(il))>1.e-10_wp*leaf_size(il)) &
               error stop 'MoCHII leaf size is not an integer AMR level'
       enddo
       call amr_build_tree(position(1,:),position(2,:),position(3,:),levels,n, &
            -par%xmax,par%xmax,-par%ymax,par%ymax,-par%zmax,par%zmax)
       ! Check every octree node: there must be no overlapping leaves or holes.
       do ic=1,amr_grid%ncells
          if(amr_grid%ileaf(ic)>0) then
             if(any(amr_grid%children(:,ic)/=0)) error stop 'Overlapping MoCHII AMR leaves'
          else
             if(any(amr_grid%children(:,ic)==0)) error stop 'Incomplete MoCHII AMR domain'
          endif
       enddo
       do il=1,n
          ic=amr_grid%icell_of_leaf(il)
          if(amr_grid%ileaf(ic)/=il) error stop 'Duplicate MoCHII AMR leaf'
          if(any(abs(position(:,il)-[amr_grid%cx(ic),amr_grid%cy(ic),amr_grid%cz(ic)]) &
               >1.e-10_wp*leaf_size(il))) error stop 'MoCHII AMR center is off its cell lattice'
       enddo
       call amr_build_neighbors
       call amr_alloc_phys()
       if(mpar%h_rank==0) amr_grid%rhokap=opacity
       ! Observer coordinates need a small Cartesian box, without a second
       ! density initialization or optical-depth normalization.
       shape=[2,2,2]
       call allocate_box(grid,shape)
       if(mpar%h_rank==0) grid%rhokap=0
    case('car')
       spacing=leaf_size(1)
       if(any(abs(leaf_size-spacing)>1.e-10_wp*spacing)) error stop 'MoCHII Cartesian leaf sizes differ'
       if(any(extent/spacing>real(huge(1),wp))) error stop 'MoCHII Cartesian dimensions exceed integer range'
       shape=nint(extent/spacing)
       if(any(shape<1).or.any(abs(real(shape,wp)*spacing-extent)>tolerance)) &
            error stop 'MoCHII Cartesian bounds are not integer cell counts'
       if(product(real(shape,wp))/=real(n,wp)) error stop 'Incomplete MoCHII Cartesian raster'
       call allocate_box(grid,shape)
       allocate(seen(n),source=0)
       do il=1,n
          q=nint((xyz(:,il)-lower)/spacing+0.5_wp)
          if(any(q<1).or.any(q>shape)) error stop 'MoCHII Cartesian center lies outside raster'
          if(any(abs(xyz(:,il)-(lower+(real(q,wp)-0.5_wp)*spacing))>1.e-10_wp*spacing)) &
               error stop 'MoCHII Cartesian center is off its cell lattice'
          ic=q(1)+shape(1)*(q(2)-1+shape(2)*(q(3)-1))
          if(seen(ic)/=0) error stop 'Duplicate MoCHII Cartesian cell'
          seen(ic)=il
          if(mpar%h_rank==0) grid%rhokap(q(1),q(2),q(3))=opacity(il)
       enddo
       if(any(seen==0)) error stop 'Missing MoCHII Cartesian cell'
    case default
       error stop 'MoCHII line sources require car or amr grid_type'
    end select
    call MPI_BARRIER(mpar%hostcomm,ierr)
    if(mpar%p_rank==0) then
       write(*,'(a)') ' MoCHII dust assigned with static laursen09 for every source run.'
       write(*,'(a,2es16.7)') ' Realized line optical depths (pole, homogeneous): ',par%taumax,par%tauhomo
       write(*,'(a,i0)') ' MoCHII final transport leaves: ',n
       write(*,'(a,3es16.7)') ' MoCHII coordinate center shift: ',mochii_center_shift
       write(*,'(a,2es16.7)') ' MoCHII line extinction range (code length inverse): ',minval(opacity),maxval(opacity)
    endif
  end subroutine

  subroutine allocate_box(grid,shape)
    use mpi
    type(grid_type),intent(inout) :: grid
    integer,intent(in) :: shape(3)
    integer :: i,ierr
    call reflection_grid(shape)
    par%nx=shape(1); par%ny=shape(2); par%nz=shape(3)
    grid%nx=shape(1); grid%ny=shape(2); grid%nz=shape(3)
    grid%xmax=par%xmax; grid%ymax=par%ymax; grid%zmax=par%zmax
    grid%xmin=-grid%xmax; grid%ymin=-grid%ymax; grid%zmin=-grid%zmax
    grid%xrange=2*grid%xmax; grid%yrange=2*grid%ymax; grid%zrange=2*grid%zmax
    grid%rmax=par%rmax
    grid%dx=grid%xrange/grid%nx; grid%dy=grid%yrange/grid%ny; grid%dz=grid%zrange/grid%nz
    call create_shared_mem(grid%xface,[grid%nx+1])
    call create_shared_mem(grid%yface,[grid%ny+1])
    call create_shared_mem(grid%zface,[grid%nz+1])
    call create_shared_mem(grid%rhokap,shape)
    if(mpar%h_rank==0) then
       grid%xface=[(grid%xmin+(i-1)*grid%dx,i=1,grid%nx+1)]
       grid%yface=[(grid%ymin+(i-1)*grid%dy,i=1,grid%ny+1)]
       grid%zface=[(grid%zmin+(i-1)*grid%dz,i=1,grid%nz+1)]
       grid%rhokap=0
    endif
    call MPI_BARRIER(mpar%hostcomm,ierr)
  end subroutine

  subroutine initial_dust_fields(xyz,leaf_size,final_nh,x0,metal,reference_cext,scale)
    real(wp),intent(in) :: xyz(:,:),leaf_size(:),final_nh(:),reference_cext
    real(wp),intent(out) :: x0(:),metal(:)
    real(wp),intent(out) :: scale
    real(wp),allocatable :: x(:),y(:),z(:),nh(:),zi(:),xi(:),half(:),center(:,:)
    integer,allocatable :: levels(:),children(:,:),leaf(:)
    real(wp) :: length,origin(3),pos(3),tol
    real(wp),allocatable :: initial_xyz(:,:),initial_size(:),initial_x0(:),initial_z(:)
    real(wp),allocatable :: reconstructed_nh(:),covered_volume(:)
    integer :: n,nodes,capacity,il,ic,lev,octant,axis,j
    x0=par%mochii_xhi_init; metal=par%Z_global
    scale=1
    if(len_trim(par%amr_file)>0) then
       ! Always read the original table, including when just one optional
       ! column exists. A failed read is an input error.
       call generic_amr_read(trim(par%amr_file),x,y,z,levels,nh,n,length, &
            metallicity=zi,xHI=xi,origin_x=origin(1),origin_y=origin(2),origin_z=origin(3))
       if(.not.ieee_is_finite(length).or.length<=0.or.any(.not.ieee_is_finite(origin))) &
            error stop 'Invalid initial MoCHII AMR domain'
       if(any(.not.ieee_is_finite(x)).or.any(.not.ieee_is_finite(y)).or.any(.not.ieee_is_finite(z))) &
            error stop 'Non-finite initial MoCHII AMR centers'
       if(any(levels<0).or.any(levels>100)) error stop 'Invalid initial MoCHII AMR levels'
       ! MoCHII recenters its original table before building the grid, and
       ! LeafXYZ contains these centered coordinates, not the table frame.
       ! Apply that same transform before containment and normalization.
       x=x-(origin(1)+length/2)
       y=y-(origin(2)+length/2)
       z=z-(origin(3)+length/2)
       capacity=max(16,2*n); nodes=1
       allocate(children(8,capacity),leaf(capacity),half(capacity),center(3,capacity))
       children=0; leaf=0; half=0; center=0
       center(:,1)=0; half(1)=length/2
       do il=1,n
          ic=1; pos=[x(il),y(il),z(il)]
          do lev=1,levels(il)
             if(leaf(ic)>0) error stop 'Overlapping initial MoCHII AMR leaves'
             octant=1
             do axis=1,3
                if(pos(axis)>=center(axis,ic)) octant=octant+2**(axis-1)
             enddo
             if(children(octant,ic)==0) then
                nodes=nodes+1
                if(nodes>capacity) call enlarge_initial_tree(children,leaf,half,center,capacity)
                children(octant,ic)=nodes
                half(nodes)=half(ic)/2
                do axis=1,3
                   center(axis,nodes)=center(axis,ic)+real(2*ibits(octant-1,axis-1,1)-1,wp)*half(nodes)
                enddo
             endif
             ic=children(octant,ic)
          enddo
          if(leaf(ic)>0.or.any(children(:,ic)/=0)) error stop 'Duplicate or overlapping initial MoCHII AMR leaf'
          if(any(abs(pos-center(:,ic))>1.e-10_wp*half(ic))) &
               error stop 'Initial MoCHII AMR center is off its cell lattice'
          leaf(ic)=il
       enddo
       do ic=1,nodes
          if(leaf(ic)==0.and.any(children(:,ic)==0)) error stop 'Incomplete initial MoCHII AMR domain'
       enddo
       allocate(initial_xyz(3,n),initial_size(n),initial_x0(n),initial_z(n))
       initial_xyz(1,:)=x; initial_xyz(2,:)=y; initial_xyz(3,:)=z
       initial_size=length*2._wp**(-levels)
       initial_x0=par%mochii_xhi_init; initial_z=par%Z_global
       if(allocated(xi)) initial_x0=xi
       if(allocated(zi)) initial_z=zi
       call validate_initial_fields(initial_x0,initial_z)
       allocate(reconstructed_nh(n),covered_volume(n))
       reconstructed_nh=0; covered_volume=0
       do il=1,size(leaf_size)
          pos=xyz(:,il); ic=1
          do while(leaf(ic)==0)
             octant=1
             do axis=1,3
                if(pos(axis)>=center(axis,ic)) octant=octant+2**(axis-1)
             enddo
             ic=children(octant,ic)
          enddo
          tol=1.e-10_wp*max(half(ic),leaf_size(il))
          if(any(abs(pos-center(:,ic))+leaf_size(il)/2>half(ic)+tol)) &
               error stop 'Final MoCHII leaf is not contained in one initial leaf'
          j=leaf(ic)
          covered_volume(j)=covered_volume(j)+leaf_size(il)**3
          reconstructed_nh(j)=reconstructed_nh(j)+final_nh(il)*leaf_size(il)**3
          if(allocated(xi)) x0(il)=xi(j)
          if(allocated(zi)) metal(il)=zi(j)
       enddo
       if(any(abs(covered_volume-initial_size**3)>1.e-9_wp*initial_size**3)) &
            error stop 'Final MoCHII leaves do not cover the entire original domain'
       ! MoCHII can replace table density with nH_const and spherical cuts.
       ! Hydrogen density is static; refinement remaps it by overlap volume
       ! (amr_refine_mod::remap_leaf). Recover that resolved initial density
       ! from its final children, rather than assuming the raw table density.
       reconstructed_nh=reconstructed_nh/covered_volume
       if(mpar%p_rank==0.and.any(abs(reconstructed_nh-nh)>1.e-9_wp*max(abs(nh),1.e-99_wp))) &
            write(*,'(a)') ' MoCHII reference density reconstructed from final leaves differs from the original table.'
       scale=original_normalization(initial_xyz,initial_size,reconstructed_nh,initial_x0,initial_z, &
            reference_cext,trim(par%grid_type)=='amr')
    else
       if(trim(par%grid_type)=='amr'.and.(par%mochii_taumax>0.or.par%mochii_tauhomo>0)) &
            error stop 'Normalized MoCHII AMR dust requires the original amr_file'
       scale=original_normalization(xyz,leaf_size,final_nh,x0,metal,reference_cext,.false.)
    endif
    call validate_initial_fields(x0,metal)
    if(mpar%p_rank==0) write(*,'(a,es16.7)') ' MoCHII original dust normalization: ',scale
  end subroutine

  subroutine validate_initial_fields(x0,metal)
    real(wp),intent(in) :: x0(:),metal(:)
    if(any(.not.ieee_is_finite(x0)).or.any(x0<0).or.any(x0>1)) &
         error stop 'Initial MoCHII neutral fractions must lie between zero and one'
    if(any(.not.ieee_is_finite(metal)).or.any(metal<0)) error stop 'Invalid initial MoCHII metallicity'
  end subroutine

  real(wp) function original_normalization(xyz,sizes,nh,x0,metal,reference_cext,is_amr) result(scale)
    real(wp),intent(in) :: xyz(:,:),sizes(:),nh(:),x0(:),metal(:),reference_cext
    logical,intent(in) :: is_amr
    real(wp),allocatable :: opacity(:)
    real(wp) :: column,mean
    scale=1
    if(par%mochii_taumax<=0.and.par%mochii_tauhomo<=0) return
    if(.not.ieee_is_finite(reference_cext).or.reference_cext<0) error stop 'Invalid MoCHII reference cross section'
    if(any(.not.ieee_is_finite(nh)).or.any(nh<0)) error stop 'Invalid initial MoCHII hydrogen density'
    allocate(opacity(size(nh)))
    opacity=laursen09_ndust(nh,x0,metal,par%Z_ref,par%f_ion_dust)*reference_cext*par%distance2cm
    call line_depths(xyz,sizes,opacity,is_amr,column,mean)
    if(par%mochii_taumax>0) then
       if(column>0) scale=par%mochii_taumax/column
    else if(mean>0) then
       scale=par%mochii_tauhomo/mean
    end if
  end function

  subroutine line_depths(xyz,sizes,opacity,is_amr,column,homogeneous)
    real(wp),intent(in) :: xyz(:,:),sizes(:),opacity(:)
    logical,intent(in) :: is_amr
    real(wp),intent(out) :: column,homogeneous
    real(wp) :: lower(3),upper(3),center(3),start(3),mean,half,length,off
    real(wp),allocatable :: volumes(:)
    integer :: axis,il,nx
    volumes=sizes**3
    do axis=1,3
       lower(axis)=minval(xyz(axis,:)-sizes/2)
       upper(axis)=maxval(xyz(axis,:)+sizes/2)
    enddo
    center=(lower+upper)/2; length=upper(1)-lower(1); half=length/2
    column=0
    ! MoCHII main calls grid_mod_amr for both grid types. Its pole ray
    ! starts at off=L/2**(levelmax+3); amr_build_car sets levelmax to
    ! nint(log2(nx)), including non-power-of-two rectangular rasters.
    off=minval(sizes)/8
    if(.not.is_amr) then
       nx=nint(length/sizes(1))
       off=length*2._wp**(-nint(log(real(nx,wp))/log(2._wp))-3)
    endif
    start=center+[off,off,0._wp]
    do il=1,size(sizes)
       column=column+opacity(il)*axis_length(xyz(:,il),sizes(il),start,3,1)
    enddo
    mean=0
    if(any(opacity>0)) mean=sum(opacity*volumes)/sum(volumes,mask=opacity>0)
    homogeneous=mean*half
  end subroutine

  ! Ray/leaf intersection for the six axis directions. The half-open
  ! transverse interval chooses a unique leaf when a ray lies on a face.
  real(wp) function axis_length(center,size,start,axis,sign) result(length)
    real(wp),intent(in) :: center(3),size,start(3)
    integer,intent(in) :: axis,sign
    real(wp) :: lo,hi
    integer :: j
    length=0
    do j=1,3
       if(j==axis) cycle
       if(start(j)<center(j)-size/2.or.start(j)>=center(j)+size/2) return
    enddo
    lo=sign*(center(axis)-start(axis))-size/2
    hi=lo+size
    length=max(0._wp,hi-max(0._wp,lo))
  end function

  subroutine mochii_optical_depths(xyz,sizes,xhii,luminosity,sigma)
    ! sigma order: line wavelength, 0.55 micron, 912 Angstrom.
    real(wp),intent(in) :: xyz(:,:),sizes(:),xhii(:),luminosity(:),sigma(3)
    real(wp),allocatable :: entry(:),exit(:)
    real(wp) :: center(3),tau(3,6),ion_tau(6),path,far,boundary
    integer,allocatable :: order(:)
    integer :: il,axis,direction,sgn,n,j,k
    if(mpar%p_rank/=0) return
    n=size(sizes)
    if(.not.allocated(mochii_effective_density)) error stop 'MoCHII diagnostic called before dust initialization'
    if(size(mochii_effective_density)/=n) error stop 'MoCHII diagnostic leaf count changed'
    if(size(luminosity)/=n.or.size(xhii)/=n.or.any(.not.ieee_is_finite(sigma)).or.any(sigma<0)) &
         error stop 'Invalid MoCHII optical-depth diagnostic inputs'
    if(sum(luminosity)<=0) error stop 'No MoCHII luminosity for optical-depth diagnostics'
    allocate(entry(n),exit(n),order(n))
    ! The diagnostics must use exactly the same normalization and static
    ! abundance as transport. Recover them from the retained physical field.
    do axis=1,3
       center(axis)=sum(xyz(axis,:)*luminosity)/sum(luminosity)
    enddo
    tau=0; ion_tau=0
    do axis=1,3
       do sgn=-1,1,2
          direction=2*axis-merge(0,1,sgn>0)
          k=0
          do il=1,n
             path=axis_length(xyz(:,il),sizes(il),center,axis,sgn)
             if(path<=0) cycle
             tau(:,direction)=tau(:,direction)+mochii_effective_density(il)*par%distance2cm*path*sigma
             k=k+1; order(k)=il
             far=sgn*(xyz(axis,il)-center(axis))+sizes(il)/2
             entry(il)=max(0._wp,far-sizes(il)); exit(il)=far
          enddo
          ! Edge of the ionized region: first neutral cell reached from the
          ! emission center. Detached ionized volumes beyond it are excluded.
          boundary=huge(1._wp)
          do j=1,k
             il=order(j)
             if(xhii(il)<=0.5_wp) boundary=min(boundary,entry(il))
          enddo
          do j=1,k
             il=order(j)
             if(xhii(il)<=0.5_wp) cycle
             path=max(0._wp,min(exit(il),boundary)-entry(il))
             ion_tau(direction)=ion_tau(direction)+mochii_effective_density(il)*par%distance2cm*path*sigma(3)
          enddo
       enddo
    enddo
    write(*,'(a,3es16.7)') ' MoCHII luminosity-weighted emission center (input coordinates): ',center
    write(*,'(a)') ' MoCHII axis dust optical depths: -x,+x,-y,+y,-z,+z'
    write(*,'(a,6es14.5)') ' line wavelength: ',tau(1,:)
    write(*,'(a,6es14.5)') ' 0.55 micron:     ',tau(2,:)
    write(*,'(a,6es14.5)') ' 912 Angstrom:    ',tau(3,:)
    write(*,'(a,es14.5)') ' Maximum 912 Angstrom optical depth to ionized-region edge (six rays): ',maxval(ion_tau)
    if(maxval(ion_tau)>0.1_wp) write(*,'(a)') &
         ' WARNING: ionizing dust optical depth exceeds 0.1; dust can change the supplied intrinsic emission.'
  end subroutine

  subroutine enlarge_initial_tree(children,leaf,half,center,capacity)
    integer,allocatable,intent(inout) :: children(:,:),leaf(:)
    real(wp),allocatable,intent(inout) :: half(:),center(:,:)
    integer,intent(inout) :: capacity
    integer,allocatable :: ci(:,:),li(:)
    real(wp),allocatable :: hi(:),ce(:,:)
    allocate(ci(8,2*capacity),li(2*capacity),hi(2*capacity),ce(3,2*capacity))
    ci=0; li=0; hi=0; ce=0
    ci(:,:capacity)=children; li(:capacity)=leaf
    hi(:capacity)=half; ce(:,:capacity)=center
    call move_alloc(ci,children); call move_alloc(li,leaf)
    call move_alloc(hi,half); call move_alloc(ce,center)
    capacity=2*capacity
  end subroutine
end module mochii_grid_mod
