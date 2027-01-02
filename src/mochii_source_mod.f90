module mochii_source_mod
  use define
  use iofile_mod
  use memory_mod, only: create_shared_mem
  use cellinfo_mod, only: ncell_total, cell_center, cell_volume, cell_random_position_u
  use octree_mod, only: amr_find_leaf
  use mochii_lines_mod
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
  !--- transition index of each line in its block (mochii_all_lines)
  integer, allocatable :: line_transition(:)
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
    !--- leaf volume [cm^3], kept for the line luminosities of mochii_all_lines
    real(wp), allocatable :: leaf_volume(:)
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
      leaf_volume = volume_factor*(sizes*mochii_dist_cm)**3
      if (mochii_all_lines) call survey_line_blocks(leaf_volume)
      do b=1,8
        if (mochii_all_lines) exit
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
      if (.not.mochii_all_lines) then
        if (reference == 0.0_wp) call source_error('no emissivity blocks selected')
        if (abs(reference-1215.67_wp)<0.2_wp) call source_error('Ly-alpha requires resonant transfer')
        mochii_wavelength = reference
        mochii_leaf_lum = lum*leaf_volume
        if (any(.not.ieee_is_finite(mochii_leaf_lum))) call source_error('non-finite leaf luminosity')
        if (sum(mochii_leaf_lum) <= 0.0_wp) call source_error('zero line luminosity')
      endif
      deallocate(sizes, xyz, nh, xhi, xhii, lum)
    endif
    if (mochii_all_lines) call read_line_maps(leaf_volume)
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

  !---------------------------------------------------------------------------
  !--- names of the emissivity blocks: sections wl_<block> of the file
  subroutine list_line_blocks(blocks)
    character(len=32), allocatable, intent(out) :: blocks(:)
    type(io_file_type) :: file
    character(len=128) :: extname
    character(len=32)  :: found(256)
    integer :: status, key_status, n

    status = 0
    call io_open_old(file, trim(par%mochii_emis_file), status)
    if (status /= 0) call source_error('cannot open '//trim(par%mochii_emis_file))
    n = 0
    do
      extname    = ''
      key_status = 0
      call io_get_keyword(file, 'EXTNAME', extname, key_status)
      if (key_status == 0 .and. extname(1:3) == 'wl_') then
        if (n == size(found)) call source_error('more than 256 emissivity blocks')
        n        = n + 1
        found(n) = extname(4:)
      endif
      call io_move_to_next_section(file, status)
      if (status /= 0) exit
    enddo
    status = 0
    call io_close(file, status)
    blocks = found(1:n)
  end subroutine list_line_blocks

  !---------------------------------------------------------------------------
  !--- emissivity of one block with the leaf axis first: emis(nleaf, nwave)
  subroutine read_block_emissivity(block, nwave, emis)
    character(*),          intent(in)  :: block
    integer,               intent(in)  :: nwave
    real(wp), allocatable, intent(out) :: emis(:,:)
    real(wp), allocatable :: matrix(:,:)
    integer :: axis

    call read_matrix('emis_'//trim(block), matrix)
    axis = 0
    if (size(matrix,1) == mochii_nleaf) axis = 1
    if (size(matrix,2) == mochii_nleaf) then
      if (axis /= 0) call source_error('ambiguous emissivity leaf axis')
      axis = 2
    endif
    if (axis == 0) call source_error('emissivity has no leaf axis')
    if (size(matrix,3-axis) /= nwave) call source_error('emissivity transition count differs from wavelengths')
    if (any(.not.ieee_is_finite(matrix)) .or. any(matrix < 0.0_wp)) call source_error('invalid emissivity')
    if (axis == 1) then
      call move_alloc(matrix, emis)
    else
      emis = transpose(matrix)
    endif
  end subroutine read_block_emissivity

  !---------------------------------------------------------------------------
  !--- mochii_all_lines, rank 0: every transition of every block with a
  !--- positive luminosity, Ly-alpha excepted (it needs resonant transfer)
  subroutine survey_line_blocks(leaf_volume)
    real(wp), intent(in) :: leaf_volume(:)
    character(len=32), allocatable :: blocks(:), tmp_block(:)
    real(wp), allocatable :: wave(:), emis(:,:), tmp_wave(:), tmp_lum(:)
    integer,  allocatable :: tmp_t(:)
    integer  :: b, t, total
    real(wp) :: lum

    call list_line_blocks(blocks)
    if (size(blocks) == 0) call source_error('no emissivity blocks in the file')

    !--- capacity: all transitions of all blocks
    total = 0
    do b = 1, size(blocks)
      call read_vector('wl_'//trim(blocks(b)), wave)
      total = total + size(wave)
    enddo
    allocate(tmp_block(total), tmp_wave(total), tmp_lum(total), tmp_t(total))

    !--- lines with a positive luminosity
    nline = 0
    do b = 1, size(blocks)
      call read_vector('wl_'//trim(blocks(b)), wave)
      if (any(.not.ieee_is_finite(wave)) .or. any(wave <= 0.0_wp)) call source_error('invalid wavelengths')
      call read_block_emissivity(blocks(b), size(wave), emis)
      do t = 1, size(wave)
        if (abs(wave(t)-1215.67_wp) < 0.2_wp) then
          write(*,'(3a)') 'MoCHII all lines: Ly-alpha of block ', trim(blocks(b)), &
            ' skipped (resonant transfer)'
          cycle
        endif
        lum = sum(emis(:,t)*leaf_volume)
        if (.not.(lum > 0.0_wp)) cycle
        nline            = nline + 1
        tmp_block(nline) = blocks(b)
        tmp_wave(nline)  = wave(t)
        tmp_lum(nline)   = lum
        tmp_t(nline)     = t
      enddo
    enddo
    if (nline == 0) call source_error('zero line luminosity')
    line_block      = tmp_block(1:nline)
    line_wave       = tmp_wave(1:nline)
    line_lum        = tmp_lum(1:nline)
    line_transition = tmp_t(1:nline)
  end subroutine survey_line_blocks

  !---------------------------------------------------------------------------
  !--- mochii_all_lines, all ranks: broadcast the line list and fill the
  !--- node-shared leaf luminosity of each line (rank 0 reads the blocks)
  subroutine read_line_maps(leaf_volume)
    real(wp), allocatable, intent(in) :: leaf_volume(:)
    real(wp), allocatable :: wave(:), emis(:,:)
    integer :: l, ierr

    !--- line list
    call MPI_BCAST(nline, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
    if (mpar%p_rank /= 0) then
      allocate(line_block(nline), line_wave(nline), line_lum(nline), line_transition(nline))
    endif
    call MPI_BCAST(line_block, 32*nline, MPI_CHARACTER, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(line_wave, nline, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(line_lum, nline, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(line_transition, nline, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
    allocate(line_w(nline))
    line_w = 0.0_wp

    !--- leaf luminosities; their sum is the total leaf luminosity
    call create_shared_mem(line_leaf_lum, [mochii_nleaf,nline])
    if (mpar%p_rank == 0) then
      do l = 1, nline
        if (l == 1) then
          call read_vector('wl_'//trim(line_block(l)), wave)
          call read_block_emissivity(line_block(l), size(wave), emis)
        else if (line_block(l) /= line_block(l-1)) then
          call read_vector('wl_'//trim(line_block(l)), wave)
          call read_block_emissivity(line_block(l), size(wave), emis)
        endif
        line_leaf_lum(:,l) = emis(:,line_transition(l))*leaf_volume
      enddo
      mochii_leaf_lum = sum(line_leaf_lum, dim=2)
      write(*,'(a,i0,a)') 'MoCHII all lines: ', nline, ' lines'
      do l = 1, nline
        write(*,'(a,a8,a,f12.3,a,es14.6)') '   block ', trim(line_block(l)), '  lambda [A] = ', &
          line_wave(l), '  L [erg/s] = ', line_lum(l)
      enddo
    endif
    if (mpar%h_rank == 0) then
      call MPI_BCAST(line_leaf_lum, mochii_nleaf*nline, MPI_DOUBLE_PRECISION, 0, &
                     mpar%SAME_HRANK_COMM, ierr)
    endif
  end subroutine read_line_maps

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
    if (mochii_all_lines) call setup_line_groups()
    source_ready = .true.
    if (mpar%p_rank == 0) write(*,'(a,es22.14)') 'MoCHII total line luminosity [erg/s] = ',total
  end subroutine

  !---------------------------------------------------------------------------
  !--- mochii_all_lines: group the lines (rank 0), broadcast the groups, set
  !--- the photons of each group and the node-shared mixture distributions
  subroutine setup_line_groups()
    integer,  allocatable :: nmember(:)
    real(wp), allocatable :: eta(:)
    integer(int64) :: id_last
    integer  :: g, i, l, ierr, n

    !--- without dust no line interacts, whatever its cross section: s = 1
    if (mochii_dust_free) line_s = 1.0_wp

    !--- groups (rank 0); par%taumax is the realized depth at C_grid
    if (mpar%p_rank == 0) call group_lines(par%taumax)
    call MPI_BCAST(ngroup, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
    if (mpar%p_rank /= 0) allocate(group_first(ngroup), group_last(ngroup), group_line(nline))
    call MPI_BCAST(group_first, ngroup, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(group_last, ngroup, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(group_line, nline, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)

    !--- reference cross section, simulated asymmetry factor (mean of the
    !--- members), and photons proportional to the line count
    allocate(line_group(nline), group_s0(ngroup), group_g0(ngroup), group_id_last(ngroup))
    allocate(nmember(ngroup))
    id_last = 0
    do g = 1, ngroup
       nmember(g)  = group_last(g) - group_first(g) + 1
       group_s0(g) = line_s(group_line(group_first(g)))
       group_g0(g) = 0.0_wp
       do i = group_first(g), group_last(g)
          l             = group_line(i)
          line_group(l) = g
          group_g0(g)   = group_g0(g) + line_hgg(l)
       enddo
       group_g0(g) = group_g0(g)/nmember(g)
       if (g < ngroup) then
          id_last = id_last + nint(real(par%nphotons,wp)*nmember(g)/nline, int64)
       else
          id_last = par%nphotons
       endif
       group_id_last(g) = id_last
    enddo
    if (any(group_id_last(1:ngroup) - [0_int64, group_id_last(1:ngroup-1)] < 1)) &
       call source_error('fewer photons than line groups')

    !--- cumulative mixture distribution p_g = (1/N_g) sum_l q_l of each group
    call create_shared_mem(group_cdf, [mochii_nleaf,ngroup])
    if (mpar%h_rank == 0) then
       do g = 1, ngroup
          group_cdf(:,g) = 0.0_wp
          do i = group_first(g), group_last(g)
             l = group_line(i)
             group_cdf(:,g) = group_cdf(:,g) + line_leaf_lum(:,l)/line_lum(l)
          enddo
          do n = 2, mochii_nleaf
             group_cdf(n,g) = group_cdf(n,g) + group_cdf(n-1,g)
          enddo
          group_cdf(:,g)            = group_cdf(:,g)/group_cdf(mochii_nleaf,g)
          group_cdf(mochii_nleaf,g) = 1.0_wp
       enddo
    endif
    call MPI_BARRIER(MPI_COMM_WORLD, ierr)

    !--- table of the groups: s = C_ext/C_0, tau_crit = ln(s)*taumax_l, and
    !--- eta*N/s of criterion (3) (mochii_lines_mod)
    if (mpar%p_rank == 0) then
       write(*,'(a,i0,a,i0,a,es11.4)') 'MoCHII line groups: ', nline, ' lines in ', ngroup, &
          ' groups; taumax(C_grid) = ', par%taumax
       write(*,'(a,f7.3,a,f7.3,a,f7.3)') '   line_group_tau = ', par%line_group_tau, &
          ', line_group_smax = ', par%line_group_smax, ', line_group_emin = ', par%line_group_emin
       write(*,'(a)') '  group  block     lambda[A]           s   tau_crit   albedo       g    eta' // &
                      '  eta*N/s     g0      photons'
       do g = 1, ngroup
          allocate(eta(nmember(g)))
          call mixture_eta(group_line(group_first(g):group_last(g)), eta)
          do i = group_first(g), group_last(g)
             l = group_line(i)
             write(*,'(i7,2x,a8,f12.3,f12.5,f11.4,f9.4,f8.4,f7.3,f9.3,f7.3,i13)') g, line_block(l), &
                line_wave(l), line_s(l)/group_s0(g), &
                log(line_s(l)/group_s0(g))*par%taumax*line_s(l), line_albedo(l), line_hgg(l), &
                eta(i-group_first(g)+1), eta(i-group_first(g)+1)*nmember(g)*group_s0(g)/line_s(l), &
                group_g0(g), group_id_last(g) - merge(0_int64, group_id_last(max(g-1,1)), g == 1)
          enddo
          deallocate(eta)
       enddo
    endif
  end subroutine setup_line_groups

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
    if (mochii_all_lines) then
      call gen_line_group_photon(grid, photon, u)
      return
    endif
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

  !---------------------------------------------------------------------------
  !--- mochii_all_lines: the group follows from the photon id; the leaf is
  !--- drawn from the mixture of the group, and each member line gets the source
  !--- weight w_l = L_l(c)/L_norm * nphotons/(M_g p_g(c)), L_l(c) the leaf
  !--- luminosity of the line and p_g(c) the mixture probability of the leaf
  subroutine gen_line_group_photon(grid, photon, u)
    type(grid_type),   intent(in)    :: grid
    type(photon_type), intent(inout) :: photon
    real(wp),          intent(in)    :: u(:)
    integer  :: g, i, l, lo, hi, mid
    real(wp) :: cost, sint, phi, p, nphot_group

    !--- group of the photon id
    g = 1
    do while (photon%id > group_id_last(g))
      g = g + 1
    enddo
    photon_group = g
    nphot_group  = real(group_id_last(g) - merge(0_int64, group_id_last(max(g-1,1)), g == 1), wp)

    !--- leaf from the mixture of the group
    lo = 1
    hi = mochii_nleaf
    do while (lo < hi)
      mid = lo+(hi-lo)/2
      if (u(1) < group_cdf(mid,g)) then
        hi = mid
      else
        lo = mid+1
      endif
    enddo

    !--- mixture probability of the leaf and source weights of the members
    p = 0.0_wp
    do i = group_first(g), group_last(g)
      l = group_line(i)
      p = p + line_leaf_lum(lo,l)/line_lum(l)
    enddo
    p = p/(group_last(g)-group_first(g)+1)
    do i = group_first(g), group_last(g)
      l         = group_line(i)
      line_w(l) = line_leaf_lum(lo,l)/par%luminosity*real(par%nphotons,wp)/(nphot_group*p)
    enddo

    !--- position and isotropic direction
    call cell_random_position_u(grid, emitting_cell(lo), photon, u(2),u(3),u(4))
    cost = 2.0_wp*u(5)-1.0_wp
    sint = sqrt(max(0.0_wp,1.0_wp-cost*cost))
    phi  = twopi*u(6)
    photon%kx = sint*cos(phi)
    photon%ky = sint*sin(phi)
    photon%kz = cost

    !--- transport at the reference line of the group; the photon is not
    !--- absorbed (the albedo enters the line weights)
    l = group_line(group_first(g))
    photon%lambda  = line_wave(l)*1.0e-4_wp
    photon%s_ext   = group_s0(g)
    photon%albedo  = line_albedo(l)
    photon%hgg     = group_g0(g)
    photon%Lpacket = par%luminosity/real(par%nphotons,wp)
    photon%wgt     = 1.0_wp
    photon%nscatt  = 0
    photon%inside  = .true.
  end subroutine gen_line_group_photon
end module mochii_source_mod
