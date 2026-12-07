module mochii_source_mod
  use define
  use iofile_mod
  use memory_mod, only: create_shared_mem
  use cellinfo_mod, only: ncell_total, cell_center, cell_volume, cell_random_position_u
  use octree_mod, only: amr_find_leaf
  use mpi
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: read_mochii_emissivity, setup_mochii_source, gen_mochii_photon, gen_mochii_photon_qmc
  public :: mochii_leaf_lum
  public :: mochii_xyz, mochii_size, mochii_nh, mochii_xhi, mochii_xhii, mochii_dist_cm, mochii_nleaf, mochii_wavelength
  public :: mochii_sphere_r, mochii_rmin
  integer :: mochii_nleaf = 0
  real(wp) :: mochii_dist_cm = 0.0_wp, mochii_wavelength = 0.0_wp
  real(wp), pointer :: mochii_xyz(:,:) => null(), mochii_size(:) => null()
  real(wp), pointer :: mochii_nh(:) => null(), mochii_xhi(:) => null(), mochii_xhii(:) => null()
  ! Clump medium of the solve (SPHERE_R, RMIN keywords; negative when absent).
  real(wp) :: mochii_sphere_r = -1.0_wp, mochii_rmin = -1.0_wp
  real(wp), pointer :: mochii_leaf_lum(:) => null(), luminosity_cdf(:) => null()
  integer, pointer :: emitting_cell(:) => null()
  logical :: source_ready = .false.
  ! Vacuum wavelength tolerance accommodates tabulation rounding of the same
  ! transition; it must never combine distinct lines in a grey transport run.
  real(wp), parameter :: wavelength_tolerance = 1.0e-5_wp
contains
  subroutine source_error(message)
    character(*), intent(in) :: message
    integer :: ierr
    write(*,'(a,i0,2a)') 'MoCHII source error on rank ',mpar%p_rank,': ',trim(message)
    flush(6)
    call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
    error stop 'MoCHII source input rejected'
  end subroutine

  subroutine find_section(file, name, found)
    type(io_file_type), intent(out) :: file
    character(*), intent(in) :: name
    logical, optional, intent(out) :: found
    character(128) :: extname
    integer :: status, key_status
    if (present(found)) found = .true.
    status = 0
    call io_open_old(file, trim(par%mochii_emis_file), status)
    if (status /= 0) call source_error('cannot open '//trim(par%mochii_emis_file))
    do
      extname = ''
      key_status = 0
      call io_get_keyword(file, 'EXTNAME', extname, key_status)
      if (key_status == 0 .and. trim(extname) == name) return
      call io_move_to_next_section(file, status)
      if (status /= 0) then
        if (present(found)) then
          found = .false.
          status = 0
          call io_close(file,status)
          return
        endif
        call source_error('missing section '//name)
      endif
    enddo
  end subroutine

  subroutine read_vector(name, values, distance_cm, found)
    character(*), intent(in) :: name
    real(wp), allocatable, intent(out) :: values(:)
    real(wp), optional, intent(out) :: distance_cm
    logical, optional, intent(out) :: found
    logical :: exists
    type(io_file_type) :: file
    integer :: status, ndim, n
    call find_section(file, name, exists)
    if (present(found)) found = exists
    if (.not.exists) then
      if (.not.present(found)) call source_error('missing section '//name)
      return
    endif
    status = 0
    call io_get_keyword(file, 'NAXIS', ndim, status)
    call io_get_keyword(file, 'NAXIS1', n, status)
    if (status /= 0) call source_error('invalid dimensions in '//name)
    if (ndim /= 1 .or. n < 1) call source_error('expected vector in '//name)
    allocate(values(n))
    call io_read_image(file, values, status)
    if (present(distance_cm)) call io_get_keyword(file, 'DIST_CM', distance_cm, status)
    if (status /= 0) call source_error('cannot read '//name)
    call io_close(file, status)
  end subroutine

  subroutine read_matrix(name, values, distance_cm)
    character(*), intent(in) :: name
    real(wp), allocatable, intent(out) :: values(:,:)
    real(wp), optional, intent(out) :: distance_cm
    type(io_file_type) :: file
    integer :: status, ndim, n1, n2
    call find_section(file, name)
    status = 0
    call io_get_keyword(file, 'NAXIS', ndim, status)
    call io_get_keyword(file, 'NAXIS1', n1, status)
    call io_get_keyword(file, 'NAXIS2', n2, status)
    if (status /= 0) call source_error('invalid dimensions in '//name)
    if (ndim /= 2 .or. min(n1,n2) < 1) call source_error('expected matrix in '//name)
    allocate(values(n1,n2))
    call io_read_image(file, values, status)
    if (present(distance_cm)) call io_get_keyword(file, 'DIST_CM', distance_cm, status)
    if (status /= 0) call source_error('cannot read '//name)
    call io_close(file, status)
  end subroutine

  ! Medium keywords of the solve on the LeafXYZ section (cellinfo_mod::
  ! write_medium_keywords of MoCHII): GRIDTYPE, and for clumps SPHERE_R and
  ! RMIN.  Files written before GRIDTYPE existed hold cube leaves.
  subroutine read_medium_keywords()
    type(io_file_type) :: file
    character(80) :: comment
    character(32) :: gridtype
    integer :: status
    call find_section(file, 'LeafXYZ')
    status = 0
    gridtype = ''
    call io_get_keyword(file, 'GRIDTYPE', gridtype, status, comment)
    if (status /= 0) gridtype = ''
    if (gridtype == '' .and. trim(par%grid_type) == 'clump') &
      call source_error('emission file has no GRIDTYPE; it does not hold a clump medium')
    if (gridtype /= '' .and. trim(gridtype) /= trim(par%grid_type)) &
      call source_error('grid_type differs from the GRIDTYPE '//trim(gridtype)//' of the solve')
    if (trim(par%grid_type) == 'clump') then
      status = 0
      call io_get_keyword(file, 'SPHERE_R', mochii_sphere_r, status, comment)
      if (status /= 0) call source_error('clump emission file has no SPHERE_R')
      call io_get_keyword(file, 'RMIN', mochii_rmin, status, comment)
      if (status /= 0) call source_error('clump emission file has no RMIN')
    endif
    status = 0
    call io_close(file, status)
  end subroutine

  subroutine read_mochii_emissivity()
    real(wp), allocatable :: sizes(:), xyz(:,:), nh(:), xhi(:), xhii(:), wave(:), emis(:,:), lum(:)
    integer :: ierr, b, t, nt, axis, nmatch, previous
    logical :: has_xhii, has_xhi
    real(wp) :: volume_factor
    real(wp) :: selected, reference, block_luminosity
    if (mochii_nleaf > 0) return
    if (mpar%p_rank == 0) then
      call read_vector('LeafSize', sizes)
      mochii_nleaf = size(sizes)
    endif
    call MPI_BCAST(mochii_nleaf, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
    call create_shared_mem(mochii_xyz, [3,mochii_nleaf])
    call create_shared_mem(mochii_size, [mochii_nleaf])
    call create_shared_mem(mochii_nh, [mochii_nleaf])
    call create_shared_mem(mochii_xhi, [mochii_nleaf])
    call create_shared_mem(mochii_xhii, [mochii_nleaf])
    call create_shared_mem(mochii_leaf_lum, [mochii_nleaf])
    if (mpar%p_rank == 0) then
      call read_matrix('LeafXYZ', xyz, mochii_dist_cm)
      if (size(xyz,1) == 3 .and. size(xyz,2) == mochii_nleaf .and. mochii_nleaf /= 3) then
        mochii_xyz = xyz
      else if (size(xyz,2) == 3 .and. size(xyz,1) == mochii_nleaf .and. mochii_nleaf /= 3) then
        mochii_xyz = transpose(xyz)
      else
        call source_error('LeafXYZ dimensions do not uniquely identify the leaf axis')
      endif
      call read_medium_keywords()
      ! A clump leaf is a sphere of diameter LeafSize (V = pi/6 size^3).
      volume_factor = 1.0_wp
      if (trim(par%grid_type) == 'clump') volume_factor = pi/6.0_wp
      call read_vector('n_H', nh)
      call read_vector('x_HII', xhii, found=has_xhii)
      call read_vector('x_HI', xhi, found=has_xhi)
      if (.not.has_xhii .and. .not.has_xhi) call source_error('missing sections x_HII and x_HI')
      if (.not.has_xhii) then
        xhii = 1.0_wp-xhi
        write(*,'(a)') 'MoCHII: x_HII inferred as 1-x_HI (legacy file).'
      endif
      if (.not.has_xhi) then
        xhi = 1.0_wp-xhii
        write(*,'(a)') 'MoCHII: x_HI inferred as 1-x_HII (legacy file).'
      endif
      if (size(nh) /= mochii_nleaf .or. size(xhii) /= mochii_nleaf .or. size(xhi) /= mochii_nleaf) &
        call source_error('hydrogen fields do not match LeafSize')
      if (any(.not.ieee_is_finite(xhi)) .or. any(xhi < 0.0_wp) .or. any(xhi > 1.0_wp)) &
        call source_error('invalid x_HI')
      if (any(.not.ieee_is_finite(xyz)) .or. any(.not.ieee_is_finite(sizes))) &
        call source_error('non-finite leaf geometry')
      if (any(sizes <= 0.0_wp)) call source_error('non-positive leaf size')
      if (any(.not.ieee_is_finite(nh)) .or. any(nh < 0.0_wp)) call source_error('invalid n_H')
      if (any(.not.ieee_is_finite(xhii)) .or. any(xhii < 0.0_wp) .or. any(xhii > 1.0_wp)) &
        call source_error('invalid x_HII')
      if (.not.ieee_is_finite(mochii_dist_cm)) call source_error('non-finite DIST_CM')
      if (mochii_dist_cm <= 0.0_wp) call source_error('non-positive DIST_CM')
      if (.not.ieee_is_finite(par%distance2cm)) call source_error('non-finite distance2cm')
      ! The length unit of the solve must be the one of distance_unit.  The
      ! tolerance 1e-6 catches a wrong unit (pc against kpc or au) and accepts
      ! files written with the parsec 3.0856776e18 cm of MoCHII v1.00 instead
      ! of the IAU value (relative difference 6e-9).
      if (abs(mochii_dist_cm-par%distance2cm) > 1.0e-6_wp*mochii_dist_cm) &
        call source_error('DIST_CM differs from distance2cm')
      mochii_size = sizes
      mochii_nh = nh
      mochii_xhi = xhi
      mochii_xhii = xhii
      allocate(lum(mochii_nleaf))
      lum = 0.0_wp
      reference = 0.0_wp
      do b=1,8
        if (len_trim(par%mochii_emis_block(b)) == 0) then
          if (par%mochii_emis_wavelength(b)/=0) call source_error('wavelength supplied without an emissivity block')
          cycle
        end if
        do previous=1,b-1
          if (trim(par%mochii_emis_block(previous)) == trim(par%mochii_emis_block(b))) &
            call source_error('duplicate emissivity block selection')
        enddo
        call read_vector('wl_'//trim(par%mochii_emis_block(b)), wave)
        if (any(.not.ieee_is_finite(wave)) .or. any(wave <= 0.0_wp)) call source_error('invalid wavelengths')
        selected = par%mochii_emis_wavelength(b)
        if (.not.ieee_is_finite(selected)) call source_error('invalid selected wavelength')
        if (selected <= 0.0_wp) call source_error('non-positive selected wavelength')
        nt = 0
        nmatch = 0
        do t=1,size(wave)
          if (abs(wave(t)-selected) <= wavelength_tolerance*selected) then
            nt = t
            nmatch = nmatch+1
          endif
        enddo
        if (nmatch /= 1) call source_error('selected wavelength must match exactly one transition')
        if (reference == 0.0_wp) reference = wave(nt)
        if (abs(wave(nt)-reference) > wavelength_tolerance*reference) &
          call source_error('selected transitions have different wavelengths')
        call read_matrix('emis_'//trim(par%mochii_emis_block(b)), emis)
        axis = 0
        if (size(emis,1) == mochii_nleaf) axis = 1
        if (size(emis,2) == mochii_nleaf) then
          if (axis /= 0) call source_error('ambiguous emissivity leaf axis')
          axis = 2
        endif
        if (axis == 0) call source_error('emissivity has no leaf axis')
        if (size(emis,3-axis) /= size(wave)) call source_error('emissivity transition count differs from wavelengths')
        if (any(.not.ieee_is_finite(emis)) .or. any(emis < 0.0_wp)) call source_error('invalid emissivity')
        if (axis == 1) then
          lum = lum + emis(:,nt)
          block_luminosity = sum(emis(:,nt)*volume_factor*(sizes*mochii_dist_cm)**3)
        else
          lum = lum + emis(nt,:)
          block_luminosity = sum(emis(nt,:)*volume_factor*(sizes*mochii_dist_cm)**3)
        endif
        write(*,'(a,a,a,es18.10,a,es18.10)') 'MoCHII block ', trim(par%mochii_emis_block(b)), &
          ': wavelength [Angstrom] = ', wave(nt), ', luminosity [erg/s] = ', &
          block_luminosity
        call compare_text_luminosity(trim(par%mochii_emis_block(b)),wave(nt),block_luminosity)
        deallocate(wave, emis)
      enddo
      if (reference == 0.0_wp) call source_error('no emissivity blocks selected')
      if (abs(reference-1215.67_wp)<0.2_wp) call source_error('Ly-alpha requires resonant transfer')
      mochii_wavelength = reference
      mochii_leaf_lum = lum*volume_factor*(sizes*mochii_dist_cm)**3
      if (any(.not.ieee_is_finite(mochii_leaf_lum))) call source_error('non-finite leaf luminosity')
      if (sum(mochii_leaf_lum) <= 0.0_wp) call source_error('zero line luminosity')
      deallocate(sizes, xyz, nh, xhi, xhii, lum)
    endif
    call MPI_BCAST(mochii_dist_cm, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(mochii_wavelength, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(mochii_sphere_r, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(mochii_rmin, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
    if (mpar%h_rank == 0) then
      call MPI_BCAST(mochii_xyz, 3*mochii_nleaf, MPI_DOUBLE_PRECISION, 0, mpar%SAME_HRANK_COMM, ierr)
      call MPI_BCAST(mochii_size, mochii_nleaf, MPI_DOUBLE_PRECISION, 0, mpar%SAME_HRANK_COMM, ierr)
      call MPI_BCAST(mochii_nh, mochii_nleaf, MPI_DOUBLE_PRECISION, 0, mpar%SAME_HRANK_COMM, ierr)
      call MPI_BCAST(mochii_xhi, mochii_nleaf, MPI_DOUBLE_PRECISION, 0, mpar%SAME_HRANK_COMM, ierr)
      call MPI_BCAST(mochii_xhii, mochii_nleaf, MPI_DOUBLE_PRECISION, 0, mpar%SAME_HRANK_COMM, ierr)
      call MPI_BCAST(mochii_leaf_lum, mochii_nleaf, MPI_DOUBLE_PRECISION, 0, mpar%SAME_HRANK_COMM, ierr)
    endif
    call MPI_BARRIER(MPI_COMM_WORLD, ierr)
  end subroutine

  subroutine compare_text_luminosity(block_name, wavelength, luminosity)
    character(*), intent(in) :: block_name
    real(wp), intent(in) :: wavelength, luminosity
    character(1024) :: filename, line
    character(32) :: element, wanted
    integer :: cut, unit, status, stage, wanted_stage, separator, matches
    real(wp) :: text_wave, text_lum, matched_lum
    cut = index(trim(par%mochii_emis_file),'_emis',back=.true.)
    if (cut == 0) then
      write(*,'(a)') 'MoCHII luminosity text check: source filename has no _emis suffix.'
      return
    endif
    filename = par%mochii_emis_file(:cut-1)//'_lines.txt'
    open(newunit=unit,file=trim(filename),status='old',action='read',iostat=status)
    if (status /= 0) then
      write(*,'(2a)') 'MoCHII luminosity text check unavailable: ',trim(filename)
      return
    endif
    wanted = block_name
    wanted_stage = 1
    if (block_name == 'he'.or.block_name == 'heii') then
      wanted = 'he'
      wanted_stage = 2
    endif
    if (block_name == 'hei') then
      wanted = 'he'
      wanted_stage = 1
    endif
    separator = index(block_name,'_')
    if (separator > 0) then
      wanted = block_name(:separator-1)
      read(block_name(separator+1:),*,iostat=status) wanted_stage
      if (status /= 0) wanted_stage = -1
    endif
    matches = 0
    do
      read(unit,'(a)',iostat=status) line
      if (status /= 0) exit
      if (len_trim(line) == 0) cycle
      if (line(1:1) == '#') cycle
      read(line,*,iostat=status) element,stage,text_wave,text_lum
      if (status /= 0) cycle
      if (trim(element) /= trim(wanted).or.stage /= wanted_stage) cycle
      if (abs(text_wave-wavelength) > wavelength_tolerance*wavelength) cycle
      matches = matches+1
      matched_lum = text_lum
    enddo
    close(unit)
    if (matches == 1) then
      write(*,'(a,a,a,es18.10,a,es12.4)') 'MoCHII sibling _lines.txt ',block_name, &
        ' luminosity [erg/s] = ',matched_lum,', emissivity/text - 1 = ',luminosity/max(tiny(1.0_wp),matched_lum)-1.0_wp
      write(*,'(a)') 'Sibling text is a comparison only; matching run provenance is not established.'
    else
      write(*,'(2a)') 'MoCHII sibling text has no unique matching transition: ',block_name
    endif
  end subroutine

  subroutine setup_mochii_source(grid, center_shift, luminosity_explicit)
    type(grid_type), intent(in) :: grid
    real(wp), intent(in) :: center_shift(3)
    logical, optional, intent(in) :: luminosity_explicit
    integer :: n, row, cell, i, j, k, ierr
    logical, allocatable :: seen(:)
    real(wp) :: position(3), center(3), total
    logical :: check_luminosity
    n = ncell_total(grid)
    if (n /= mochii_nleaf) call source_error('transport cell count differs from emissivity leaf count')
    total = sum(mochii_leaf_lum)
    if (.not.ieee_is_finite(total) .or. total <= 0.0_wp) call source_error('invalid total line luminosity')
    check_luminosity = .false.
    if (present(luminosity_explicit)) check_luminosity = luminosity_explicit
    if (check_luminosity) then
      if (.not.ieee_is_finite(par%luminosity)) call source_error('non-finite explicit luminosity')
      if (abs(par%luminosity-total) > 1.0e-10_wp*total) call source_error('explicit luminosity differs from emissivity integral')
    endif
    par%luminosity = total
    call create_shared_mem(luminosity_cdf, [n])
    call create_shared_mem(emitting_cell, [n])
    if (mpar%h_rank == 0) then
      allocate(seen(n))
      seen = .false.
      do row=1,n
        position = mochii_xyz(:,row)-center_shift
        if (trim(par%grid_type) == 'clump') then
          ! mochii_grid_create installs the spheres in the leaf order.
          cell = row
        else if (trim(par%grid_type) == 'amr') then
          cell = amr_find_leaf(position(1), position(2), position(3))
        else
          i = floor((position(1)-grid%xmin)/grid%dx)+1
          j = floor((position(2)-grid%ymin)/grid%dy)+1
          k = floor((position(3)-grid%zmin)/grid%dz)+1
          if (i<1.or.i>grid%nx.or.j<1.or.j>grid%ny.or.k<1.or.k>grid%nz) &
            call source_error('emitting leaf lies outside Cartesian grid')
          cell = (k-1)*grid%nx*grid%ny+(j-1)*grid%nx+i
        endif
        if (cell<1.or.cell>n) call source_error('emitting leaf lies outside transport grid')
        if (seen(cell)) call source_error('multiple emitting leaves map to one transport cell')
        seen(cell) = .true.
        call cell_center(grid,cell,center(1),center(2),center(3))
        if (maxval(abs(position-center)) > 1.0e-10_wp*mochii_size(row)) &
          call source_error('emission and transport leaf centers differ')
        if (trim(par%grid_type) == 'clump') then
          ! sphere of diameter LeafSize
          if (abs((6.0_wp*cell_volume(grid,cell)/pi)**(1.0_wp/3.0_wp)-mochii_size(row)) > 1.0e-10_wp*mochii_size(row)) &
            call source_error('emission and transport clump diameters differ')
        else if (abs(cell_volume(grid,cell)**(1.0_wp/3.0_wp)-mochii_size(row)) > 1.0e-10_wp*mochii_size(row)) then
          call source_error('emission and transport leaf sizes differ')
        endif
        emitting_cell(row) = cell
        luminosity_cdf(row) = mochii_leaf_lum(row)
        if (row > 1) luminosity_cdf(row) = luminosity_cdf(row)+luminosity_cdf(row-1)
      enddo
      if (.not.all(seen)) call source_error('emissivity map does not cover every transport cell')
      luminosity_cdf = luminosity_cdf/luminosity_cdf(n)
      luminosity_cdf(n) = 1.0_wp
      deallocate(seen)
    endif
    call MPI_BARRIER(MPI_COMM_WORLD, ierr)
    source_ready = .true.
    if (mpar%p_rank == 0) write(*,'(a,es22.14)') 'MoCHII total line luminosity [erg/s] = ',total
  end subroutine

  subroutine gen_mochii_photon(grid, photon)
    use random, only: rand_number
    type(grid_type), intent(in) :: grid
    type(photon_type), intent(inout) :: photon
    real(wp) :: u(6)
    integer :: j
    do j=1,6
      u(j) = rand_number()
    enddo
    call gen_mochii_photon_qmc(grid, photon, u)
  end subroutine

  subroutine gen_mochii_photon_qmc(grid, photon, u)
    type(grid_type), intent(in) :: grid
    type(photon_type), intent(inout) :: photon
    ! One Sobol point: cell, position x/y/z, direction cosine/azimuth.
    real(wp), intent(in) :: u(:)
    integer :: lo, hi, mid
    real(wp) :: cost, sint, phi
    if (.not.source_ready) call source_error('source CDF is not initialized')
    lo = 1
    hi = mochii_nleaf
    do while (lo < hi)
      mid = lo+(hi-lo)/2
      ! Strict comparison skips zero-luminosity plateaus even for Sobol u=0.
      if (u(1) < luminosity_cdf(mid)) then
        hi = mid
      else
        lo = mid+1
      endif
    enddo
    call cell_random_position_u(grid, emitting_cell(lo), photon, u(2),u(3),u(4))
    cost = 2.0_wp*u(5)-1.0_wp
    sint = sqrt(max(0.0_wp,1.0_wp-cost*cost))
    phi = twopi*u(6)
    photon%kx = sint*cos(phi)
    photon%ky = sint*sin(phi)
    photon%kz = cost
    photon%lambda = mochii_wavelength*1.0e-4_wp ! transport wavelengths are micrometers
    photon%s_ext = 1.0_wp
    photon%albedo = par%albedo
    photon%hgg = par%hgg
    photon%Lpacket = par%luminosity/real(par%nphotons,wp)
    photon%wgt = 1.0_wp
    photon%nscatt = 0
    photon%inside = .true.
  end subroutine
end module mochii_source_mod
