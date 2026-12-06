module setup_mod
contains
!+++++++++++++++++++++++++++++++++++++++++++
  subroutine read_input
  use define
  use utility
  use iofile_mod, only : io_file_extension
  use scan_mod,   only : scan_setup, scan_na, scan_ng, scan_alist, scan_glist, scan_g0, &
                         scan_nt, scan_tlist, scan_s, scan_taumax_ref
  use qmc_mod,     only : qmc_setup
  use sources_mod, only : setup_sources
  use reflection_mod, only : reflected_axis, point_images
  use read_generic_amr_mod, only : amr_box_length
  use mpi
  use parameter_input_mod, only : parameter_group, check_character_keys
  implicit none

! local variables
  character(len=:), allocatable :: model_infile
  character(len=256) :: msg
  integer :: unit, ierr, status
  logical :: amr_input

!--- The input file holds one namelist group, &parameters.
  namelist /parameters/ par

  if (command_argument_count() < 1) error stop 'Usage: '//command_argument(0)//' input_file'
  model_infile = command_argument(1)

  open(newunit=unit,file=model_infile,status='old',action='read',iostat=status,iomsg=msg)
  if (status /= 0) error stop 'Cannot open input file '//model_infile//': '//trim(msg)
  call parameter_group(unit, model_infile)
  read(unit,parameters,iostat=status,iomsg=msg)
  if (status /= 0) error stop 'Input file '//model_infile//', group &parameters: '//trim(msg)
  call check_character_keys(model_infile)
  close(unit)

  par%nprint = par%no_print
  if (par%nprint >= par%no_photons) par%nprint = par%no_photons/10
  if (par%no_photons < 10) par%nprint = 1

  par%nphotons   = par%no_photons
  par%nscatt_tot = 0.0_wp

  !--- AMR: the box of the mesh replaces the input box before anything uses it
  !--- (the area and luminosity of a composed external field in setup_compose).
  !--- The Cartesian rewrites below (sphere or cylinder box from rmax) do not
  !--- apply to AMR: the domain is the mesh box, and a given rmax keeps its
  !--- meaning as a source radius.
  amr_input = par%use_amr_grid .or. trim(par%grid_type) == 'amr'
  if (amr_input .and. trim(par%amr_type) /= 'ramses' .and. len_trim(par%amr_file) > 0) then
     par%xmax = 0.5_wp*amr_box_length(trim(par%amr_file))
     par%ymax = par%xmax
     par%zmax = par%xmax
  endif

  !--- 2024.05.08/2023.10.14
  if (trim(par%source_geometry(1:12)) == 'external_cyl' .and. par%rmax < 0.0_wp) then
     if (len_trim(par%geometry)==0) par%geometry = 'cylinder'
     par%rmax = minval([par%xmax, par%ymax])
  endif

  if (trim(par%source_geometry(1:12)) == 'external_sph' .and. par%rmax < 0.0_wp) then
     if (len_trim(par%geometry)==0) par%geometry = 'sphere'
     par%rmax = minval([par%xmax, par%ymax, par%zmax])
  endif

  !--- Cylinderical Geometry
  if (.not. amr_input .and. par%geometry == 'cylinder') then
     if (par%rmax < 0.0_wp) par%rmax = maxval([par%xmax, par%ymax])
     if (par%nr > 1) then
        par%nx = par%nr
        par%ny = par%nr
     endif
     par%nx = maxval([par%nx,par%ny])
     par%ny = par%nx
     if (trim(par%source_geometry(1:8)) == 'external') par%source_geometry = 'external_cyl'
  endif

  !--- Spherical Geometry
  ! if rmax > 0 and geometry is not a cyliner, then the system is regarded as a sphere.
  if (.not. amr_input .and. par%rmax > 0.0_wp .and. trim(par%geometry) /= 'cylinder') then
     if (len_trim(par%geometry)==0) par%geometry = 'sphere'
     par%xmax = par%rmax
     par%ymax = par%rmax
     par%zmax = par%rmax
     if (par%nr > 1) then
        par%nx = par%nr
        par%ny = par%nr
        par%nz = par%nr
     endif
     par%nx   = maxval([par%nx,par%ny,par%nz])
     par%ny   = par%nx
     par%nz   = par%nx
     !--- 2023.10.14
     if (trim(par%source_geometry(1:8)) == 'external') par%source_geometry = 'external_sph'
  endif

  !--- MPI-related parameters
  call MPI_COMM_SIZE(MPI_COMM_WORLD, mpar%nproc, ierr)
  call MPI_COMM_RANK(MPI_COMM_WORLD, mpar%p_rank, ierr)
  !The third argument, key, determines the ordering (rank) within each new communicator.
  !call MPI_COMM_SPLIT_TYPE(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, mpar%hostcomm, ierr)
  call MPI_COMM_SPLIT_TYPE(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, mpar%p_rank, MPI_INFO_NULL, mpar%hostcomm, ierr)
  call MPI_COMM_RANK(mpar%hostcomm, mpar%h_rank, ierr)
  call MPI_COMM_SPLIT(MPI_COMM_WORLD, mpar%h_rank, mpar%p_rank, mpar%SAME_HRANK_COMM, ierr)
  call MPI_COMM_SIZE(mpar%SAME_HRANK_COMM, mpar%SAME_HRANK_NPROC, ierr)
  !--- The master-slave scheme needs at least one worker besides the master
  !--- (with one process the master waits forever); a single process computes
  !--- its photons itself.
  if (mpar%nproc == 1) par%use_master_slave = .false.

  !--- grid-type selector (LaRT v2.10 style): map legacy booleans and validate.
  if (par%use_clump_medium) par%grid_type = 'clump'
  if (par%use_amr_grid)     par%grid_type = 'amr'
  if (trim(par%grid_type) == 'amr') then
     if (trim(par%amr_type) == 'ramses') then
        if (mpar%p_rank == 0) write(*,'(a)') &
           'ERROR: amr_type = ''ramses'' is not read directly; convert with '// &
           'python/AMR_grid/convert_ramses_to_generic.py first.'
        call MPI_FINALIZE(ierr);  stop 1
     endif
     if (len_trim(par%amr_file) == 0) then
        if (mpar%p_rank == 0) write(*,'(a)') 'ERROR: grid_type=''amr'' requires par%amr_file.'
        call MPI_FINALIZE(ierr);  stop 1
     endif
  endif
  if (trim(par%grid_type) == 'clump') then
     if (par%rmax <= 0.0_wp) then
        if (mpar%p_rank == 0) write(*,'(a)') 'ERROR: clump medium requires par%rmax > 0 (sphere radius).'
        call MPI_FINALIZE(ierr);  stop 1
     endif
     if (par%clump_radius <= 0.0_wp .and. len_trim(par%clump_input_file) == 0) then
        if (mpar%p_rank == 0) write(*,'(a)') &
           'ERROR: a generated clump population requires par%clump_radius > 0.'
        call MPI_FINALIZE(ierr);  stop 1
     endif
     if (len_trim(par%clump_input_file) == 0 .and. par%clump_N_clumps <= 0 .and. &
         par%clump_f_vol <= 0.0_wp .and. par%clump_f_cov <= 0.0_wp) then
        if (mpar%p_rank == 0) write(*,'(a)') &
           'ERROR: clump medium requires one of clump_N_clumps / clump_f_vol / clump_f_cov (or clump_input_file).'
        call MPI_FINALIZE(ierr);  stop 1
     endif
  endif

  !--- Reflection (reflection_mod): the input describes the fundamental domain
  !--- and the transport uses the full grid reconstructed from it, with open
  !--- faces. The flags are cleared once the reflected axes are recorded, so no
  !--- routine applies a reflecting boundary.
  reflected_axis = [par%xyz_symmetry, par%xyz_symmetry, par%xyz_symmetry .or. par%z_symmetry]
  if ((any(reflected_axis) .or. par%xy_periodic) .and. trim(par%grid_type) /= 'car') &
     error stop 'xyz_symmetry, z_symmetry and xy_periodic require the Cartesian grid (par%grid_type = ''car'')'
  if (par%xyz_symmetry .and. par%xy_periodic) &
     error stop 'xyz_symmetry and xy_periodic cannot be combined: they set different boundaries on the x and y faces'
  call check_source_scales()
  if (any(reflected_axis)) then
     call check_fundamental_sources()
     par%xyz_symmetry = .false.
     par%z_symmetry   = .false.
  endif

  if (len_trim(par%scatt_mat_file) == 0) par%use_stokes = .false.
  if (par%use_stokes) then
     call setup_scattering_matrix(par%scatt_mat_file)
  endif

  !--- Scan modes: (a,g) -- Seon 2010, PKAS, 25, 177; tau (polychromatic) -- Jonsson
  !--- 2006, MNRAS, 372, 2.  The two compose into scatt(x,y,a,g,tau).
  if (par%use_ag_list .or. par%use_tau_list) then
     if (par%use_stokes) then
        if (mpar%p_rank == 0) write(*,'(a)') &
           'ERROR: scan (use_ag_list / use_tau_list) is incompatible with par%use_stokes (Henyey-Greenstein path only).'
        call MPI_FINALIZE(ierr);  stop 1
     endif
     !--- (tau scan + external illumination is now supported: the external
     !--- direct peel writes the tau-axis direct image; see external_radiation.f90.)
     if (.not. par%use_reduced_wgt .and. mpar%p_rank == 0) write(*,'(a)') &
        'WARNING: scan forces a continuous/immortal forward pass (par%use_reduced_wgt ignored).'
     call scan_setup()
     if (mpar%p_rank == 0) then
        if (par%use_ag_list) then
           write(*,'(a,i0,a,i0,a)') 'Scan: (a,g) = ', scan_na, ' albedo x ', scan_ng, ' hgg values'
           write(*,'(a,f7.4)')      'Scan: simulated g0 (par%hgg) = ', scan_g0
           write(*,'(a,10f6.2)')    'Scan: albedo_list = ', scan_alist(1:min(scan_na,10))
           write(*,'(a,10f6.2)')    'Scan: hgg_list    = ', scan_glist(1:min(scan_ng,10))
           if (scan_g0 < 0.4_wp .or. scan_g0 > 0.5_wp) write(*,'(a)') &
              'Scan: note - Seon 2010 finds g0 = 0.4-0.5 most efficient for g = 0.0-0.9.'
        endif
        if (par%use_tau_list) write(*,'(a)') &
           'Scan: tau list; its reference is the realized depth of the medium (printed after it is built).'
     endif
  endif

  !--- quasi-random (Owen-scrambled Sobol) photon launching: validate the
  !--- launch_sequence selection, reject the configurations outside this
  !--- monochromatic version's scope, then initialize the generator.  Runs after
  !--- the source geometry, use_stokes, and the scan flags are all finalized.
  select case (trim(par%launch_sequence))
  case ('random')
     !--- default pseudo-random launch; nothing to set up.
  case ('sobol')
     if (par%use_stokes) then
        if (mpar%p_rank == 0) write(*,'(a)') &
           'ERROR: par%launch_sequence=''sobol'' is incompatible with par%use_stokes.'
        call MPI_FINALIZE(ierr);  stop 1
     endif
     if (par%use_ag_list .or. par%use_tau_list) then
        if (mpar%p_rank == 0) write(*,'(a)') &
           'ERROR: par%launch_sequence=''sobol'' is incompatible with the (a,g)/tau scans '// &
           '(use_ag_list / use_tau_list).'
        call MPI_FINALIZE(ierr);  stop 1
     endif
     if (len_trim(par%radiation_angular_PDF_file) > 0) then
        if (mpar%p_rank == 0) write(*,'(a)') &
           'ERROR: par%launch_sequence=''sobol'' does not support an anisotropic external '// &
           'field (par%radiation_angular_PDF_file).'
        call MPI_FINALIZE(ierr);  stop 1
     endif
     !--- qmc_seed <= 0 (the default): rank 0 draws the scramble key once,
     !--- from /dev/urandom or else the clock, and every rank receives it,
     !--- because all ranks take their points from one scrambled net indexed
     !--- by the global photon number (a key that differed between ranks
     !--- would mix nets).  The drawn key replaces par%qmc_seed, so the log
     !--- records the value that reproduces the run.
     if (par%qmc_seed <= 0) then
        block
          integer :: key, un, ios
          if (mpar%p_rank == 0) then
             open(newunit=un, file='/dev/urandom', access='stream', &
                  form='unformatted', action='read', status='old', iostat=ios)
             if (ios == 0) then
                read(un, iostat=ios) key
                close(un)
             end if
             if (ios /= 0) call system_clock(key)
             key = iand(key, huge(key))
             if (key == 0) key = 1
          end if
          call MPI_BCAST(key, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
          par%qmc_seed = key
        end block
     endif
     call qmc_setup(par%qmc_seed)
     if (mpar%p_rank == 0) then
        write(*,'(a)')    '--- quasi-random launch (Owen-scrambled Sobol) ---'
        write(*,'(a,i0)') 'qmc_seed                  : ', par%qmc_seed
     endif
  case default
     if (mpar%p_rank == 0) write(*,'(3a)') &
        'ERROR: par%launch_sequence = ''', trim(par%launch_sequence), &
        ''' (use ''random'' or ''sobol'').'
     call MPI_FINALIZE(ierr);  stop 1
  end select

  select case(trim(par%distance_unit))
     case ('kpc')
        par%distance2cm = kpc2cm
     case ('pc')
        par%distance2cm = pc2cm
     case ('au')
        par%distance2cm = au2cm
     case ('')
        par%distance2cm = 1.0_wp
     case default
        par%distance2cm = kpc2cm
  end select

  !--- the source catalog (listed_sources: nsource > 1 or a populated entry 1) and the
  !--- composition of an internal source with an external field.  Both run
  !--- after par has been fully rewritten (geometry, rmax, distance2cm), and
  !--- setup_sources runs first because setup_compose reads the internal
  !--- luminosity it leaves in par%luminosity.
  if (listed_sources()) call setup_sources()
  !--- a single point source off a reflection plane stands for its images too,
  !--- each with the luminosity given (listed points: setup_sources).
  if (.not. listed_sources() .and. is_point_source(par%source_geometry)) &
     par%luminosity = par%luminosity*point_images(par%xs_point, par%ys_point, par%zs_point)
  call setup_compose()

  !--- Output names. Without par%out_file the outputs are named after the input
  !--- file and written in the launch directory. A given par%out_file keeps its
  !--- directory: par%base_name is par%out_file without its extension, and every
  !--- derived output (observer, Stokes, sightline and clump files) is named
  !--- from it, so all outputs of a run land in that directory.
  if (len_trim(par%out_file) == 0) then
     call check_name_capacity('par%base_name', get_base_input_name(model_infile), len(par%base_name))
     par%base_name = get_base_input_name(model_infile)
     call check_name_capacity('par%out_file', trim(par%base_name)//'_obs'//trim(io_file_extension(par%file_format)), &
        len(par%out_file))
     par%out_file  = trim(par%base_name)//'_obs'//trim(io_file_extension(par%file_format))
  else
     par%base_name = output_stem(trim(par%out_file))
     !--- par%file_format is authoritative. If par%out_file carries a different
     !    extension than par%file_format implies, replace the extension
     !    (keeping the directory) and warn the user; a name without an
     !    extension takes it silently. This avoids the silent
     !    mismatch where the main file would land in one format and derived
     !    files (Stokes, sightline, ...) in another, since the derived names
     !    always use par%file_format.
     block
       character(len=:), allocatable :: expected_ext, new_out_file
       expected_ext = trim(io_file_extension(par%file_format))
       if (trim(par%out_file) /= trim(par%base_name)//expected_ext) then
          new_out_file = trim(par%base_name)//expected_ext
          call check_name_capacity('par%out_file', new_out_file, len(par%out_file))
          !--- a name without an extension takes it silently
          if (mpar%p_rank == 0 .and. trim(par%out_file) /= trim(par%base_name)) then
             write(*,'(a)')  '---'
             write(*,'(4a)') 'WARNING: par%out_file (', trim(par%out_file), &
                  ') does not match par%file_format = ', trim(par%file_format)
             write(*,'(2a)') '         Overriding par%out_file to: ', new_out_file
             write(*,'(a)')  '---'
          endif
          par%out_file = new_out_file
       endif
     end block
  endif

  if (mpar%p_rank == 0) then
     write(*,'(a)')        ''
     write(*,'(3a)')       '+++++ ',trim(model_infile),' +++++'
     write(*,'(2a)')       ' >>> START @ ', get_date_time()
     write(*,'(a,L1)')     'Use_Master_Slave          : ', par%use_master_slave
     write(*,'(2a)')       'Launch sequence           : ', trim(par%launch_sequence)
     write(*,'(a,2f7.4)')  'Dust Parameters(a, g)     : ', par%albedo, par%hgg
     write(*,'(a,es12.3)') 'Dust Extinction per H     : ', par%cext_dust
     write(6,'(a,i14)')    'Total photons             : ', par%nphotons
  endif

  return
  contains
  subroutine check_name_capacity(key, name, capacity)
  !--- Stops when a composed output name does not fit its key.
  character(len=*), intent(in) :: key, name
  integer,          intent(in) :: capacity
  if (len_trim(name) <= capacity) return
  write(msg,'(a,i0,a,i0,a)') ' has ',len_trim(name),' characters; the capacity of the key is ',capacity, &
     ' (set a shorter par%out_file or rename the input file)'
  error stop 'Output name too long for '//key//': '//trim(name)//trim(msg)
  end subroutine check_name_capacity
  function command_argument(i) result(argument)
  !--- Command argument i at its full length.
  integer, intent(in) :: i
  character(len=:), allocatable :: argument
  integer :: n, status
  call get_command_argument(i, length=n, status=status)
  if (status /= 0) then
     write(msg,'(a,i0,a,i0)') 'Cannot retrieve command argument ',i,': status ',status
     error stop trim(msg)
  endif
  allocate(character(len=n) :: argument)
  if (n > 0) call get_command_argument(i, argument, status=status)
  if (status /= 0) then
     write(msg,'(a,i0,a,i0)') 'Cannot retrieve command argument ',i,': status ',status
     error stop trim(msg)
  endif
  end function command_argument
  end subroutine read_input
  !---------------------------------------
  logical function is_point_source(geometry)
  !--- gen_photon emits from (xs_point,ys_point,zs_point) for every
  !--- source_geometry other than the extended and external ones.
  character(len=*), intent(in) :: geometry
  select case (trim(geometry))
  case ('uniform', 'uniform_xy', 'gaussian', 'exponential', 'external_cyl', 'external_sph', 'external_rec')
     is_point_source = .false.
  case default
     is_point_source = .true.
  end select
  end function is_point_source
  !---------------------------------------
  subroutine check_source_scales()
  !--- The vertical scale height of a Gaussian or exponential source layer must
  !--- be finite and positive (the single-source default is NaN, the listed
  !--- default -999).
  use define
  use utility, only : is_finite
  integer :: i
  if (trim(par%source_geometry(1:8)) == 'external') return
  if (.not. listed_sources()) then
     select case (trim(par%source_geometry))
     case ('gaussian', 'exponential')
        if (.not. is_finite(par%source_zscale)) error stop &
           'par%source_zscale must be finite and positive for a '//trim(par%source_geometry)//' source'
        if (.not. (par%source_zscale > 0.0_wp)) error stop &
           'par%source_zscale must be finite and positive for a '//trim(par%source_geometry)//' source'
     end select
  else
     do i = 1, min(par%nsource, MAX_SRC)
        select case (trim(par%src_geometry(i)))
        case ('gaussian', 'exponential')
           if (.not. is_finite(par%src_zscale(i))) error stop &
              'par%src_zscale must be finite and positive for a '//trim(par%src_geometry(i))//' source'
           if (.not. (par%src_zscale(i) > 0.0_wp)) error stop &
              'par%src_zscale must be finite and positive for a '//trim(par%src_geometry(i))//' source'
        end select
     enddo
  endif
  end subroutine check_source_scales
  !---------------------------------------
  subroutine check_fundamental_sources()
  !--- Under reflection a point source is given in the fundamental domain
  !--- (x, y >= 0 under xyz_symmetry, z >= 0); its images are created with the
  !--- same luminosity. A point outside the domain stops the run.
  use define
  use utility, only : is_finite
  real(wp) :: lower(3), upper(3), position(3)
  integer  :: i
  upper    = [par%xmax, par%ymax, par%zmax]
  lower    = -upper
  lower(3) = 0.0_wp
  if (par%xyz_symmetry) lower(1:2) = 0.0_wp
  if (.not. listed_sources()) then
     if (trim(par%source_geometry(1:8)) == 'external') return
     if (.not. is_point_source(par%source_geometry)) return
     position = [par%xs_point, par%ys_point, par%zs_point]
     if (.not. all(is_finite(position)) .or. any(position < lower) .or. any(position > upper)) &
        error stop 'Under reflection the point source must lie in the fundamental domain '// &
                   '(z >= 0; also x, y >= 0 under xyz_symmetry)'
  else
     do i = 1, min(par%nsource, MAX_SRC)
        if (trim(par%src_geometry(i)) /= 'point') cycle
        position = [par%src_x(i), par%src_y(i), par%src_z(i)]
        if (.not. all(is_finite(position)) .or. any(position < lower) .or. any(position > upper)) &
           error stop 'Under reflection the source list must hold sources of the fundamental domain only '// &
                      '(z >= 0; also x, y >= 0 under xyz_symmetry)'
     enddo
  endif
  end subroutine check_fundamental_sources
  !---------------------------------------
  subroutine setup_scattering_matrix(scatt_mat_file)
  use define
  use mathlib
  use memory_mod
  use random
  use mpi
  implicit none
  character(len=*), intent(in) :: scatt_mat_file

  character(len=128) :: string_tmp
  real(kind=wp) :: lambda,cext,albedo,hgg
  real(kind=wp) :: S11_norm
  integer       :: i, unit, ierr

  !--- setup Mueller Matrix
  !--- In this code, we will assume spherical dust grains.
  !--- For non-spherical grains, we also need to consider componets (i.e., S22, S21, S13, etc)
  if (len_trim(scatt_mat_file) > 0) then
     if (mpar%h_rank == 0) then
        open(newunit=unit,file=trim(scatt_mat_file),status='old')
        read(unit,*) string_tmp
        read(unit,*) lambda,cext,albedo,hgg,scatt_mat%nPDF
        !read(unit,*) lambda,albedo,hgg,scatt_mat%nPDF
        par%albedo  = albedo
        par%hgg     = hgg
        ! par%lambda0 and lambda is in units of micron.
        par%lambda0 = lambda
        read(unit,*) string_tmp
     endif
     call MPI_BCAST(par%albedo,     1, MPI_DOUBLE_PRECISION, 0, mpar%hostcomm, ierr)
     call MPI_BCAST(par%hgg,        1, MPI_DOUBLE_PRECISION, 0, mpar%hostcomm, ierr)
     call MPI_BCAST(par%lambda0,    1, MPI_DOUBLE_PRECISION, 0, mpar%hostcomm, ierr)
     call MPI_BCAST(scatt_mat%nPDF, 1, MPI_INTEGER,          0, mpar%hostcomm, ierr)

     call create_shared_mem(scatt_mat%coss,      [scatt_mat%nPDF])
     call create_shared_mem(scatt_mat%S11,       [scatt_mat%nPDF])
     call create_shared_mem(scatt_mat%S12,       [scatt_mat%nPDF])
     call create_shared_mem(scatt_mat%S33,       [scatt_mat%nPDF])
     call create_shared_mem(scatt_mat%S34,       [scatt_mat%nPDF])
     call create_shared_mem(scatt_mat%alias,     [scatt_mat%nPDF-1])
     call create_shared_mem(scatt_mat%phase_PDF, [scatt_mat%nPDF-1])

     if (mpar%h_rank == 0) then
        do i=1,scatt_mat%nPDF
           read(unit,*) scatt_mat%coss(i),scatt_mat%S11(i),scatt_mat%S12(i),scatt_mat%S33(i),scatt_mat%S34(i)
        enddo
        close(unit)

        ! Normalize the Mueller matrixes
        S11_norm      = calc_Integral(scatt_mat%coss,scatt_mat%S11)
        scatt_mat%S11 = scatt_mat%S11/S11_norm
        scatt_mat%S12 = scatt_mat%S12/S11_norm
        scatt_mat%S33 = scatt_mat%S33/S11_norm
        scatt_mat%S34 = scatt_mat%S34/S11_norm

        ! setup alias (2021.08.30)
        do i=1,scatt_mat%nPDF-1
           !--- bug-fixed, 2025.03.16
           !scatt_mat%phase_PDF(i) = (scatt_mat%S11(i) + scatt_mat%S12(i))/2.0_wp
           scatt_mat%phase_PDF(i) = (scatt_mat%S11(i) + scatt_mat%S11(i+1))/2.0_wp
        enddo
        scatt_mat%phase_PDF = scatt_mat%phase_PDF / sum(scatt_mat%phase_PDF)
        call random_alias_setup(scatt_mat%phase_PDF, scatt_mat%alias)
     endif
  else
     scatt_mat%nPDF = 0
  endif
  end subroutine setup_scattering_matrix
  !---------------------------------------
  subroutine setup_procedure
  use define
  use raytrace
  use raytrace_clump_mod
  use raytrace_amr_mod
  use peelingoff_mod
  use external_radiation
  use scatter_mod
  use run_simulation_mod
  use write_mod
  implicit none

  !--- Initialize Random Number Generator
  call init_random_seed(par%iseed)

  !--- procedure pointer for raytrace routine
  raytrace_to_edge => raytrace_to_edge_car

  if (par%xy_periodic) then
     if (par%nx == 1 .and. par%ny == 1) then
        raytrace_to_tau => raytrace_to_tau_car_zonly
     else
        raytrace_to_tau => raytrace_to_tau_car_xyper
     endif
  else
     raytrace_to_tau => raytrace_to_tau_car
  endif

  !--- procedure pointer for peelingoff_mod
  if (par%use_stokes) then
    peeling_direct_photon    => peeling_direct_photon_nostokes
    peeling_scattered_photon => peeling_scattered_photon_stokes
  else
    select case(trim(par%source_geometry))
    case ('external_sph', 'external_sph_radial')
       peeling_direct_photon => peeling_direct_external_sph
    case ('external_cyl')
       peeling_direct_photon => peeling_direct_external_cyl
    case ('external_rec')
       peeling_direct_photon => peeling_direct_external_rec
    case default
       peeling_direct_photon => peeling_direct_photon_nostokes
    end select

    peeling_scattered_photon => peeling_scattered_photon_nostokes
  endif

  !--- procedure pointer for scattering routine
  if (par%use_tau_list) then
     !--- polychromatic (tau) scan, optionally combined with (a,g).  H-G no-Stokes
     !--- path only; the (a,g) axes collapse to length 1 when use_ag_list = .false.
     scattering               => scatter_dust_nostokes_scan
     peeling_scattered_photon => peeling_scattered_photon_nostokes_scan_tau
     !--- External sources keep the (now tau-aware) external direct peel bound
     !--- above; only an internal source uses the point-source tau direct peel.
     if (trim(par%source_geometry(1:8)) /= 'external') &
        peeling_direct_photon => peeling_direct_photon_nostokes_tau
  else if (par%use_ag_list) then
     !--- (albedo, asymmetry-factor) scan: H-G no-Stokes path only.
     scattering               => scatter_dust_nostokes_scan
     peeling_scattered_photon => peeling_scattered_photon_nostokes_scan
  else if (par%use_stokes) then
     scattering => scatter_dust_stokes
  else
     scattering => scatter_dust_nostokes
  endif

  !--- procedure pointer for simulation run
  if (par%use_master_slave) then
     run_simulation => run_master_slave
  else
     run_simulation => run_equal_number
  endif

  !--- procedure pointer to write output
  write_output => write_output_car

  !--- clump medium: override only the raytrace pointers.  Scattering and
  !--- peeling-off are SHARED with the Cartesian dust path (the physics is
  !--- identical; only the optical-depth integration through the medium
  !--- differs).  This binding runs last so it composes with the (a,g)/tau
  !--- scan and Stokes scattering selections above.
  if (trim(par%grid_type) == 'clump') then
     raytrace_to_tau  => raytrace_to_tau_clump
     raytrace_to_edge => raytrace_to_edge_clump
  else if (trim(par%grid_type) == 'amr') then
     raytrace_to_tau  => raytrace_to_tau_amr
     raytrace_to_edge => raytrace_to_edge_amr
  endif

  end subroutine setup_procedure
  !=================================================
  subroutine setup_compose
  !--- decide whether an internal source and an isotropic external radiation
  !--- field are simulated together in one run, and fix the luminosity split.
  use define
  use compose_mod
  use mpi
  implicit none
  real(kind=wp) :: L_int, L_ext, L_tot, A_surf
  integer :: ierr

  compose_ext  = .false.
  int_lum_frac = 0.0_wp

  !--- the 'external_*' shorthand is the external-only path: never composed.
  if (trim(par%source_geometry(1:8)) == 'external') return
  if (par%nsource < 1) return
  if (.not. (par%ext_intensity > 0.0_wp)) return

  !--- restrictions outside the scope of this version.
  if (par%use_stokes) then
     if (mpar%p_rank == 0) write(*,'(a)') &
        'ERROR: composing an internal source with an external field is not supported with par%use_stokes.'
     call MPI_FINALIZE(ierr);  stop 1
  endif
  if (par%use_ag_list .or. par%use_tau_list) then
     if (mpar%p_rank == 0) write(*,'(a)') &
        'ERROR: composing an internal source with an external field is not supported with the '// &
        '(a,g)/tau scans (use_ag_list / use_tau_list).'
     call MPI_FINALIZE(ierr);  stop 1
  endif

  !--- resolve the external-field boundary geometry (default from geometry/rmax).
  if (len_trim(par%ext_geometry) == 0) then
     if (trim(par%geometry) == 'cylinder') then
        par%ext_geometry = 'cyl'
     else if (par%rmax > 0.0_wp) then
        par%ext_geometry = 'sph'
     else
        par%ext_geometry = 'rec'
     endif
  endif
  select case (trim(par%ext_geometry))
  case ('sph')
     if (.not. (par%rmax > 0.0_wp)) then
        if (mpar%p_rank == 0) write(*,'(a)') &
           'ERROR: par%ext_geometry = ''sph'' requires par%rmax > 0.'
        call MPI_FINALIZE(ierr);  stop 1
     endif
  case ('cyl', 'rec')
     !--- ok (quasi-random entry mappings exist for all three boundaries)
  case default
     if (mpar%p_rank == 0) write(*,'(3a)') &
        'ERROR: par%ext_geometry = ''', trim(par%ext_geometry), ''' (use ''sph'', ''cyl'', or ''rec'').'
     call MPI_FINALIZE(ierr);  stop 1
  end select

  !--- internal luminosity (already fixed by setup_sources for a source catalog).
  L_int = par%luminosity

  !--- external luminosity L_ext = pi * J * A_surface.
  A_surf = ext_surface_area(par%ext_geometry)
  L_ext  = pi * par%ext_intensity * A_surf
  if (.not. (L_ext > 0.0_wp)) then
     if (mpar%p_rank == 0) write(*,'(a)') &
        'ERROR: composed external luminosity L_ext = pi*J*A is not positive (check par%ext_intensity).'
     call MPI_FINALIZE(ierr);  stop 1
  endif

  L_tot          = L_int + L_ext
  int_lum_frac   = L_int/L_tot
  par%luminosity = L_tot
  compose_ext    = .true.

  if (mpar%p_rank == 0) then
     write(*,'(a)')        '--- Compose: internal source + external field ---'
     write(*,'(2a)')       'external boundary geometry: ', trim(par%ext_geometry)
     write(*,'(a,es12.4)') 'L_internal                : ', L_int
     write(*,'(a,es12.4)') 'L_external                : ', L_ext
     write(*,'(a,es12.4)') 'L_total                   : ', L_tot
     write(*,'(a,f9.5)')   'internal photon fraction  : ', int_lum_frac
  endif
  end subroutine setup_compose
  !=================================================
end module setup_mod
