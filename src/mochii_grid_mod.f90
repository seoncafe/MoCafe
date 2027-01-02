module mochii_grid_mod
  ! Final MoCHII leaves supply the transport geometry and gas state.  The dust
  ! amount follows the rules of the MoCHII solve (grid_mod_amr and
  ! gas_opacity_mod there): the law dust_density_law, evaluated on the start
  ! state of the solve, normalized there to taumax or tauhomo at lambda_ref,
  ! and for 'laursen09_live' evaluated again on the final ionization state
  ! with the same normalization.
  use define
  use octree_mod
  use memory_mod
  use physics_amr_mod, only: laursen09_ndust
  use read_generic_amr_mod, only: generic_amr_read
  use reflection_mod, only: reflection_grid, reflected_axis, point_extinction_cells
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: mochii_grid_create, mochii_center_shift, mochii_optical_depths
  real(wp) :: mochii_center_shift(3)=0
  ! Normalized dust abundance of each leaf as an H-equivalent density
  ! [cm^-3]: the extinction per code length is this times C_ext/H times
  ! distance2cm at every wavelength.
  real(wp),allocatable :: mochii_effective_density(:)
contains
  ! Dust abundance of the law dust_density_law as an H-equivalent density
  ! [cm^-3] (the grey opacity of MoCHII divided by cext_dust*distance2cm):
  ! nh hydrogen density, xh and xhp the H I and H II fractions, metal the
  ! metallicity, ndust the tabulated abundance.  'laursen09' uses the
  ! metallicity of the leaf, 'laursen09_live' Z_global; both carry relative_DGR.
  elemental real(wp) function law_abundance(nh,xh,xhp,metal,ndust) result(abundance)
    real(wp),intent(in) :: nh,xh,xhp,metal,ndust
    select case(trim(par%dust_density_law))
    case('global_dgr')
       abundance=nh*par%relative_DGR
    case('from_file')
       abundance=ndust
    case('laursen09')
       abundance=laursen09_ndust(nh,xh,metal,par%Z_ref,par%f_ion_dust)*par%relative_DGR
    case('laursen09_live')
       abundance=par%Z_global/par%Z_ref*nh*((1-par%f_pah)*(xh+par%f_ion_dust*xhp) &
            +par%f_pah*(xh+par%f_ion_pah*xhp))*par%relative_DGR
    case default
       abundance=0
    end select
  end function

  subroutine mochii_grid_create(grid,xyz,leaf_size,nh,xhi,xhii,reference_cext)
    use mpi
    use mochii_source_mod, only: mochii_sphere_r, mochii_rmin
    use clump_mod, only: install_clump_spheres
    type(grid_type),intent(inout) :: grid
    real(wp),intent(in) :: xyz(:,:),leaf_size(:),nh(:),xhi(:),xhii(:)
    real(wp),intent(in) :: reference_cext
    real(wp),allocatable :: position(:,:),x0(:),metal(:),ndust(:),opacity(:)
    integer,allocatable :: levels(:),seen(:),row_of_leaf(:)
    real(wp) :: lower(3),upper(3),extent(3),spacing,level_real,scale,tolerance
    real(wp) :: target_pole,target_homogeneous
    integer :: n,il,ic,q(3),shape(3),axis,ierr
    logical :: clump
    n=size(leaf_size)
    if(n<1.or.size(xyz,1)/=3.or.size(xyz,2)/=n.or.size(nh)/=n.or.size(xhi)/=n.or.size(xhii)/=n) &
         error stop 'Invalid MoCHII leaf array dimensions'
    if(any(.not.ieee_is_finite(xyz)).or.any(.not.ieee_is_finite(leaf_size))) &
         error stop 'Non-finite MoCHII leaf geometry'
    if(any(leaf_size<=0).or.any(.not.ieee_is_finite(nh)).or.any(nh<0)) &
         error stop 'Invalid MoCHII leaf size or hydrogen density'
    if(any(reflected_axis).or.par%reduce_factor/=1.or.par%xy_periodic) &
         error stop 'MoCHII final leaves require unreduced open boundaries without mirror symmetry'
    clump=trim(par%grid_type)=='clump'
    ! taumax and tauhomo are the targets of the solve at lambda_ref; they are
    ! replaced below by the realized depths at the line wavelength.
    target_pole=par%taumax; target_homogeneous=par%tauhomo
    allocate(position(3,n),x0(n),metal(n),ndust(n),opacity(n))
    if(clump) then
       if(abs(mochii_sphere_r-par%rmax)>1.e-12_wp*par%rmax.or. &
          abs(max(0._wp,mochii_rmin)-max(0._wp,par%rmin))>1.e-12_wp*par%rmax) &
            error stop 'MoCHII clump rmax or rmin differs from SPHERE_R or RMIN of the solve'
       mochii_center_shift=0
       lower=-par%rmax; upper=par%rmax
       position=xyz
       call clump_initial_fields(xyz,leaf_size,nh,x0,metal,ndust,reference_cext, &
            target_pole,target_homogeneous,scale)
    else
       do axis=1,3
          lower(axis)=minval(xyz(axis,:)-leaf_size/2)
          upper(axis)=maxval(xyz(axis,:)+leaf_size/2)
       enddo
       mochii_center_shift=(upper+lower)/2
       do axis=1,3
          position(axis,:)=xyz(axis,:)-mochii_center_shift(axis)
       enddo
       call initial_dust_fields(xyz,leaf_size,nh,x0,metal,ndust,reference_cext, &
            target_pole,target_homogeneous,scale)
    endif
    extent=upper-lower
    tolerance=1.e-10_wp*maxval(extent)
    if(.not.ieee_is_finite(scale).or.scale<0) error stop 'Invalid MoCHII dust normalization'
    if(allocated(mochii_effective_density)) deallocate(mochii_effective_density)
    allocate(mochii_effective_density(n))
    ! Static laws keep the start state of the leaf (MoCHII remaps the opacity
    ! of a refined leaf to its children); 'laursen09_live' takes the final
    ! ionization state.
    if(trim(par%dust_density_law)=='laursen09_live') then
       mochii_effective_density=scale*law_abundance(nh,xhi,xhii,metal,ndust)
    else
       mochii_effective_density=scale*law_abundance(nh,x0,1-x0,metal,ndust)
    endif
    opacity=mochii_effective_density*par%cext_dust*par%distance2cm
    if(any(.not.ieee_is_finite(opacity)).or.any(opacity<0)) error stop 'Invalid MoCHII line extinction'
    ! Without dust (no grains, the law 'none' or a zero abundance) every photon
    ! escapes unscattered: the direct image is the unattenuated one and is
    ! written as Direct0 alone, so no separate Direct0 image is collected.
    mochii_dust_free=all(opacity==0)
    if(mochii_dust_free) par%save_direc0=.false.
    if(clump) then
       call clump_depths(xyz,leaf_size,opacity,par%taumax,par%tauhomo)
    else
       call line_depths(xyz,leaf_size,opacity,trim(par%grid_type)=='amr',par%taumax,par%tauhomo)
    endif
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
       ! amr_build_tree refuses overlapping leaves.  The leaves are in Morton
       ! order: row_of_leaf(il) is the row of leaf il in the table.
       call amr_build_tree(position(1,:),position(2,:),position(3,:),levels,n, &
            -par%xmax,par%xmax,-par%ymax,par%ymax,-par%zmax,par%zmax,row_of_leaf)
       ! The MoCHII leaves must fill the box: no leaf was added to fill a hole.
       if(amr_grid%nleaf/=n) error stop 'Incomplete MoCHII AMR domain'
       if(.not.allocated(row_of_leaf)) row_of_leaf=[(il,il=1,n)]
       do il=1,n
          ic=amr_grid%icell_of_leaf(il)
          if(any(abs(position(:,row_of_leaf(il))-[amr_grid%cx(ic),amr_grid%cy(ic),amr_grid%cz(ic)]) &
               >1.e-10_wp*leaf_size(row_of_leaf(il)))) error stop 'MoCHII AMR center is off its cell lattice'
       enddo
       call amr_alloc_phys()
       if(mpar%h_rank==0) amr_grid%rhokap=opacity(row_of_leaf)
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
    case('clump')
       call install_clump_spheres(xyz,leaf_size,opacity,par%rmax,par%rmin)
       ! Observer coordinates need the Cartesian box around the sphere
       ! (grid_mod_clump::grid_create_clump).
       shape=[par%nx,par%ny,par%nz]
       where(shape<1) shape=11
       call allocate_box(grid,shape)
       if(mpar%h_rank==0) grid%rhokap=0
    case default
       error stop 'MoCHII line sources require car, amr or clump grid_type'
    end select
    call MPI_BARRIER(mpar%hostcomm,ierr)
    if(mpar%p_rank==0) then
       write(*,'(3a,es16.7)') ' MoCHII dust law ',trim(par%dust_density_law),', normalization ',scale
       write(*,'(a,2es16.7)') ' Realized line optical depths (pole, homogeneous): ',par%taumax,par%tauhomo
       write(*,'(a,i0)') ' MoCHII final transport leaves: ',n
       write(*,'(a,3es16.7)') ' MoCHII coordinate center shift: ',mochii_center_shift
       write(*,'(a,2es16.7)') ' MoCHII line extinction range (code length inverse): ',minval(opacity),maxval(opacity)
       if(mochii_dust_free) write(*,'(a)') ' MoCHII model without dust: the unattenuated image is written as Direct0'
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
    call point_extinction_cells(grid)
    if(mpar%h_rank==0) then
       grid%xface=[(grid%xmin+(i-1)*grid%dx,i=1,grid%nx+1)]
       grid%yface=[(grid%ymin+(i-1)*grid%dy,i=1,grid%ny+1)]
       grid%zface=[(grid%zmin+(i-1)*grid%dz,i=1,grid%nz+1)]
       grid%rhokap=0
    endif
    call MPI_BARRIER(mpar%hostcomm,ierr)
  end subroutine

  ! Start state of a car or amr solve on the final leaves (x0, metal, ndust
  ! of the start leaf holding each final leaf) and the normalization of the
  ! solve, from the start leaves.  Without amr_file the start leaves are the
  ! final ones, with xHI_init and Z_global.
  subroutine initial_dust_fields(xyz,leaf_size,final_nh,x0,metal,ndust,reference_cext, &
       target_pole,target_homogeneous,scale)
    real(wp),intent(in) :: xyz(:,:),leaf_size(:),final_nh(:),reference_cext
    real(wp),intent(in) :: target_pole,target_homogeneous
    real(wp),intent(out) :: x0(:),metal(:),ndust(:)
    real(wp),intent(out) :: scale
    real(wp),allocatable :: x(:),y(:),z(:),nh(:),zi(:),xi(:),di(:),half(:),center(:,:)
    integer,allocatable :: levels(:),children(:,:),leaf(:)
    real(wp) :: length,origin(3),pos(3),tol
    real(wp),allocatable :: initial_xyz(:,:),initial_size(:),initial_x0(:),initial_z(:),initial_d(:)
    real(wp),allocatable :: reconstructed_nh(:),covered_volume(:)
    integer :: n,nodes,capacity,il,ic,lev,octant,axis,j
    x0=par%xHI_init; metal=par%Z_global; ndust=0
    scale=1
    if(len_trim(par%amr_file)>0) then
       ! Always read the original table, including when just one optional
       ! column exists. A failed read is an input error.
       call generic_amr_read(trim(par%amr_file),x,y,z,levels,nh,n,length, &
            metallicity=zi,xHI=xi,ndust=di,origin_x=origin(1),origin_y=origin(2),origin_z=origin(3))
       call require_columns(allocated(xi),allocated(di))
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
       allocate(initial_xyz(3,n),initial_size(n),initial_x0(n),initial_z(n),initial_d(n))
       initial_xyz(1,:)=x; initial_xyz(2,:)=y; initial_xyz(3,:)=z
       initial_size=length*2._wp**(-levels)
       initial_x0=par%xHI_init; initial_z=par%Z_global; initial_d=0
       if(allocated(xi)) initial_x0=xi
       if(allocated(zi)) initial_z=zi
       if(allocated(di)) initial_d=di
       call validate_initial_fields(initial_x0,initial_z,initial_d)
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
          if(allocated(di)) ndust(il)=di(j)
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
       scale=original_normalization(initial_xyz,initial_size, &
            law_abundance(reconstructed_nh,initial_x0,1-initial_x0,initial_z,initial_d), &
            reference_cext,trim(par%grid_type)=='amr',target_pole,target_homogeneous)
    else
       call require_columns(.false.,.false.)
       if(trim(par%grid_type)=='amr'.and.(target_pole>0.or.target_homogeneous>0)) &
            error stop 'Normalized MoCHII AMR dust requires the original amr_file'
       scale=original_normalization(xyz,leaf_size,law_abundance(final_nh,x0,1-x0,metal,ndust), &
            reference_cext,.false.,target_pole,target_homogeneous)
    endif
    call validate_initial_fields(x0,metal,ndust)
    if(mpar%p_rank==0) write(*,'(a,es16.7)') ' MoCHII original dust normalization: ',scale
  end subroutine

  subroutine validate_initial_fields(x0,metal,ndust)
    real(wp),intent(in) :: x0(:),metal(:),ndust(:)
    if(any(.not.ieee_is_finite(x0)).or.any(x0<0).or.any(x0>1)) &
         error stop 'Initial MoCHII neutral fractions must lie between zero and one'
    if(any(.not.ieee_is_finite(metal)).or.any(metal<0)) error stop 'Invalid initial MoCHII metallicity'
    if(any(.not.ieee_is_finite(ndust)).or.any(ndust<0)) error stop 'Invalid initial MoCHII dust abundance'
  end subroutine

  ! Columns a law needs in the start table of a car or amr solve (MoCHII
  ! grid_mod_amr): 'laursen09' an xHI column, 'from_file' an ndust column.
  subroutine require_columns(have_xhi,have_ndust)
    logical,intent(in) :: have_xhi,have_ndust
    if(trim(par%dust_density_law)=='laursen09'.and..not.have_xhi) &
         error stop 'dust_density_law=laursen09 requires an xHI column in amr_file'
    if(trim(par%dust_density_law)=='from_file'.and..not.have_ndust) &
         error stop 'dust_density_law=from_file requires an ndust column in amr_file'
  end subroutine

  ! Normalization of a car or amr solve: the scale that puts the start
  ! opacity (abundance times C_ext/H at lambda_ref) on the target pole depth,
  ! else on the target homogeneous depth; 1 when the realized depth is zero.
  real(wp) function original_normalization(xyz,sizes,abundance,reference_cext,is_amr, &
       target_pole,target_homogeneous) result(scale)
    real(wp),intent(in) :: xyz(:,:),sizes(:),abundance(:),reference_cext,target_pole,target_homogeneous
    logical,intent(in) :: is_amr
    real(wp) :: column,mean
    scale=1
    if(target_pole<=0.and.target_homogeneous<=0) return
    if(.not.ieee_is_finite(reference_cext).or.reference_cext<0) error stop 'Invalid MoCHII reference cross section'
    if(any(.not.ieee_is_finite(abundance)).or.any(abundance<0)) error stop 'Invalid initial MoCHII dust abundance'
    call line_depths(xyz,sizes,abundance*reference_cext*par%distance2cm,is_amr,column,mean)
    if(target_pole>0) then
       if(column>0) scale=target_pole/column
    else if(mean>0) then
       scale=target_homogeneous/mean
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
             if(trim(par%grid_type)=='clump') then
                call sphere_axis_interval(xyz(:,il),sizes(il)/2,center,axis,sgn,entry(il),exit(il))
                path=exit(il)-entry(il)
             else
                path=axis_length(xyz(:,il),sizes(il),center,axis,sgn)
             endif
             if(path<=0) cycle
             tau(:,direction)=tau(:,direction)+mochii_effective_density(il)*par%distance2cm*path*sigma
             k=k+1; order(k)=il
             if(trim(par%grid_type)/='clump') then
                far=sgn*(xyz(axis,il)-center(axis))+sizes(il)/2
                entry(il)=max(0._wp,far-sizes(il)); exit(il)=far
             endif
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

  ! Forward interval [entry, exit] of the ray from start along sgn times
  ! axis through the sphere (center, radius); entry = exit = 0 on a miss.
  subroutine sphere_axis_interval(center,radius,start,axis,sgn,entry,exit)
    use clump_mod, only: sphere_roots
    real(wp),intent(in) :: center(3),radius,start(3)
    integer,intent(in) :: axis,sgn
    real(wp),intent(out) :: entry,exit
    real(wp) :: k(3),t_in,t_out,chord
    logical :: hit
    k=0; k(axis)=sgn
    call sphere_roots(start(1),start(2),start(3),center(1),center(2),center(3), &
         k(1),k(2),k(3),radius,t_in,t_out,chord,hit)
    entry=0; exit=0
    if(hit) then
       entry=max(0._wp,t_in); exit=entry+chord
    endif
  end subroutine

  ! Depths of a clump medium as the MoCHII solve defines them
  ! (grid_mod_amr::clump_dust_depths): the pole depth along +z from the
  ! center, and the shell depth, the mean extinction times rmax - rmin.
  subroutine clump_depths(xyz,diameter,opacity,pole,shell)
    real(wp),intent(in) :: xyz(:,:),diameter(:),opacity(:)
    real(wp),intent(out) :: pole,shell
    real(wp) :: entry,exit,radius,inner_fraction
    integer :: il
    pole=0; shell=0
    inner_fraction=par%rmin/par%rmax
    do il=1,size(diameter)
       radius=diameter(il)/2
       call sphere_axis_interval(xyz(:,il),radius,[0._wp,0._wp,0._wp],3,1,entry,exit)
       pole=pole+opacity(il)*(exit-entry)
       shell=shell+opacity(il)*radius*(radius/par%rmax)**2
    enddo
    shell=shell/(1+inner_fraction+inner_fraction**2)
  end subroutine

  ! Start state of a clump solve (MoCHII clump_population_mod): XHI and
  ! NDUST of the population table clump_input_file when present, else
  ! xHI_init; the metallicity is Z_global; the hydrogen density is static.
  ! The table rows are the leaves in order.  Then the normalization of the
  ! solve: a positive target with a zero start depth stops, as there.
  subroutine clump_initial_fields(xyz,diameter,nh,x0,metal,ndust,reference_cext, &
       target_pole,target_homogeneous,scale)
    use mpi
    use iofile_mod
    real(wp),intent(in) :: xyz(:,:),diameter(:),nh(:),reference_cext,target_pole,target_homogeneous
    real(wp),intent(out) :: x0(:),metal(:),ndust(:),scale
    type(io_file_type) :: file
    real(wp),allocatable :: column(:,:)
    real(wp) :: pole,shell
    character(80) :: comment
    integer :: n,status,colnum,rows,j,ierr,flags(2)
    character(*),parameter :: names(4)=['X      ','Y      ','Z      ','R_CLUMP']
    n=size(diameter)
    x0=par%xHI_init; metal=par%Z_global; ndust=0; flags=0
    if(len_trim(par%clump_input_file)>0) then
       if(mpar%p_rank==0) then
          status=0
          call io_open_old(file,io_resolve_filename(trim(par%clump_input_file)),status)
          if(status==0) call io_move_to_next_section(file,status)
          if(status/=0) error stop 'Cannot read the MoCHII clump population table clump_input_file'
          rows=-1
          call io_get_keyword(file,'N_CLUMPS',rows,status,comment)
          if(status==0.and.rows/=n) error stop 'MoCHII clump population differs from the leaves in count'
          allocate(column(n,4))
          do j=1,4
             status=0
             call io_get_column_number(file,trim(names(j)),colnum,status)
             if(status==0) call io_read_table_column(file,colnum,column(:,j),status)
             if(status/=0) error stop 'MoCHII clump population lacks X, Y, Z or R_CLUMP'
          enddo
          do j=1,3
             if(any(abs(column(:,j)-xyz(j,:))>1.e-10_wp*column(:,4))) &
                  error stop 'MoCHII clump population centers differ from the leaves'
          enddo
          if(any(abs(2*column(:,4)-diameter)>1.e-10_wp*diameter)) &
               error stop 'MoCHII clump population radii differ from the leaves'
          status=0
          call io_get_column_number(file,'XHI',colnum,status)
          if(status==0.and.colnum>0) then
             call io_read_table_column(file,colnum,x0,status)
             if(status/=0) error stop 'Cannot read XHI of the MoCHII clump population'
             flags(1)=1
          endif
          status=0
          call io_get_column_number(file,'NDUST',colnum,status)
          if(status==0.and.colnum>0) then
             call io_read_table_column(file,colnum,ndust,status)
             if(status/=0) error stop 'Cannot read NDUST of the MoCHII clump population'
             flags(2)=1
          endif
          status=0
          call io_close(file,status)
       endif
       call MPI_BCAST(flags,2,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
       call MPI_BCAST(x0,n,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
       call MPI_BCAST(ndust,n,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    endif
    if(trim(par%dust_density_law)=='from_file'.and.flags(2)==0) &
         error stop 'Clump dust law from_file requires NDUST in clump_input_file'
    call validate_initial_fields(x0,metal,ndust)
    scale=1
    if(target_pole<=0.and.target_homogeneous<=0) return
    call clump_depths(xyz,diameter,law_abundance(nh,x0,1-x0,metal,ndust)*reference_cext*par%distance2cm, &
         pole,shell)
    if(target_pole>0) then
       if(pole<=0) error stop 'Clump pole has zero optical depth. Use tauhomo for shell normalization.'
       scale=target_pole/pole
    else
       if(shell<=0) error stop 'Positive tauhomo requires nonzero clump dust opacity.'
       scale=target_homogeneous/shell
    endif
    if(mpar%p_rank==0) write(*,'(a,es16.7)') ' MoCHII original dust normalization: ',scale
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
