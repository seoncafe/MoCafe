module setup_mod
  use mochii_optics_mod, only: prepare_mochii_optics
contains
!+++++++++++++++++++++++++++++++++++++++++++
  subroutine read_input
  use define
  use parameter_input_mod, only: explicit_line_optics
  use read_generic_amr_mod, only: amr_box_length
  use utility
  use parameter_input_mod, only: parameter_group, check_character_keys
  use iofile_mod, only : io_file_extension
  use scan_mod,   only : scan_setup, scan_na, scan_ng, scan_alist, scan_glist, scan_g0, &
                         scan_nt, scan_tlist, scan_s, scan_taumax_ref
  use sed_mod,     only : setup_sed
  use reflection_mod, only: reflected_axis,point_images
  use sources_mod, only : setup_sources
  use qmc_mod,     only : qmc_setup
  use mpi
  implicit none

! local variables
  character(len=:), allocatable :: model_infile, exepath
  character(len=256) :: msg
  integer :: unit, ierr, status, islash
  logical :: output_directory_exists, amr_input

!--- Namelist groups of the input file named by command argument 1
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
  if (par%mochii_emis_file /= '') then
     if (par%use_clump_medium.or.par%xy_periodic.or.par%z_symmetry.or. &
         par%xyz_symmetry.or.par%reduce_factor/=1.or.par%geometry/='') &
         error stop 'MoCHII emission requires the full original AMR, Cartesian or clump medium'
     if (par%grid_type/='car'.and.par%grid_type/='amr'.and.par%grid_type/='clump') &
         error stop 'MoCHII emission requires grid_type car, amr or clump'
     if (par%use_sed.or.listed_sources().or.par%source_geometry/='point'.or.par%use_ag_list.or. &
         par%use_tau_list.or.par%scatt_mat_file/=''.or.par%kext_file/=''.or. &
         par%ext_intensity>0.or.par%ext_spectrum/=''.or.par%ext_tstar>0.or.explicit_line_optics) &
         error stop 'MoCHII emission requires a single grey line, table optics (ion_dust_kext), and internal illumination'
     !--- the dust laws and parameters of the MoCHII solve (grid_mod_amr there)
     select case (trim(par%dust_density_law))
     case ('none','global_dgr','from_file','laursen09','laursen09_live')
     case default
        error stop 'MoCHII dust_density_law must be none, global_dgr, from_file, laursen09 or laursen09_live'
     end select
     if (.not.(par%xHI_init>=0.and.par%xHI_init<=1).or..not.(par%f_ion_dust>=0.and.par%f_ion_dust<=1).or. &
         .not.(par%f_pah>=0.and.par%f_pah<=1).or..not.(par%f_ion_pah>=0.and.par%f_ion_pah<=1)) &
         error stop 'MoCHII xHI_init, f_ion_dust, f_pah and f_ion_pah must lie between zero and one'
     if (.not.(par%relative_DGR>=0.and.par%relative_DGR<huge(1.0_wp)).or..not.(par%Z_global>=0.and.par%Z_global<huge(1.0_wp))) &
         error stop 'MoCHII relative_DGR and Z_global must be finite and nonnegative'
     if (par%dust_density_law(1:8)=='laursen0'.and..not.(par%Z_ref>0.and.par%Z_ref<huge(1.0_wp))) &
         error stop 'MoCHII laursen09 dust requires a finite positive Z_ref'
     if (par%grid_type=='clump') then
        if (.not.(par%rmax>0.and.par%rmax<huge(1.0_wp))) error stop 'MoCHII clumps require finite rmax > 0'
        if (.not.(abs(par%rmin)<huge(1.0_wp)).or.max(0.0_wp,par%rmin)>=par%rmax) &
           error stop 'MoCHII clumps require rmin < rmax'
     end if
     !--- without mochii_emis_block every line is imaged in one run; the
     !--- photons carry line weights and are not absorbed, so only the
     !--- scattered, direct and unattenuated direct images are supported
     mochii_all_lines = all(par%mochii_emis_block == '')
     if (mochii_all_lines) then
        if (any(par%mochii_emis_wavelength /= 0)) &
           error stop 'MoCHII mochii_emis_wavelength needs its mochii_emis_block'
        if (par%save_jlam .or. par%use_dustemis .or. par%use_mrw .or. par%allsky) &
           error stop 'MoCHII all-lines images support the scattered, direct and direct0 images only '// &
                      '(no save_jlam, use_dustemis, use_mrw, allsky)'
        if (.not.(par%line_group_tau >= 0) .or. .not.(par%line_group_smax >= 1) .or. &
            .not.(par%line_group_emin >= 0)) &
           error stop 'MoCHII all-lines images need line_group_tau >= 0, line_group_smax >= 1 '// &
                      'and line_group_emin >= 0'
     end if
  else if (any(par%mochii_emis_block/='').or.any(par%mochii_emis_wavelength/=0)) then
     error stop 'MoCHII line selection requires mochii_emis_file'
  end if

  !--- Resolve the SEDust data directory relative to the executable when the
  !--- user leaves par%sed_datadir blank, so a fresh checkout runs dust emission
  !--- from any working directory without editing paths.  argv(0) is the path to
  !--- MoCafe.x (e.g. '../../MoCafe.x'); take its directory and append SEDust/data.
  !--- That directory is the data root for the whole build -- the dielectric
  !--- functions and the default extinction curves resolve inside it too -- so
  !--- there is nothing else to point at and no directory to change into.
  if (len_trim(par%sed_datadir) == 0) then
     exepath = command_argument(0)
     islash = index(exepath, '/', back=.true.)
     if (islash > 0) then
        if (islash-1+len('/SEDust/data') > len(par%sed_datadir)) error stop &
           'Executable path too long for par%sed_datadir; set par%sed_datadir in the input file'
        par%sed_datadir = exepath(1:islash-1) // '/SEDust/data'
     else
        par%sed_datadir = 'SEDust/data'
     endif
  endif

  par%nprint = par%no_print
  if (par%nprint >= par%no_photons) par%nprint = par%no_photons/10
  if (par%no_photons < 10) par%nprint = 1

  par%nphotons   = par%no_photons
  par%nscatt_tot = 0.0_wp


  ! SED and external-source normalization need the physical box before grid creation.
  amr_input=par%use_amr_grid.or.par%grid_type=='amr'
  if (amr_input.and.par%amr_type/='ramses'.and.len_trim(par%amr_file)>0) then
     par%xmax=0.5_wp*amr_box_length(trim(par%amr_file))
     par%ymax=par%xmax
     par%zmax=par%xmax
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
  if (.not.amr_input.and.par%geometry == 'cylinder') then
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
  if (.not.amr_input.and.par%rmax > 0.0_wp .and. trim(par%geometry) /= 'cylinder') then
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
  ! The master needs a worker, so one rank processes its own photons.
  if (mpar%nproc==1) par%use_master_slave=.false.
  call MPI_COMM_RANK(MPI_COMM_WORLD, mpar%p_rank, ierr)
  !The third argument, key, determines the ordering (rank) within each new communicator.
  !call MPI_COMM_SPLIT_TYPE(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, mpar%hostcomm, ierr)
  call MPI_COMM_SPLIT_TYPE(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, mpar%p_rank, MPI_INFO_NULL, mpar%hostcomm, ierr)
  call MPI_COMM_RANK(mpar%hostcomm, mpar%h_rank, ierr)
  call MPI_COMM_SPLIT(MPI_COMM_WORLD, mpar%h_rank, mpar%p_rank, mpar%SAME_HRANK_COMM, ierr)
  call MPI_COMM_SIZE(mpar%SAME_HRANK_COMM, mpar%SAME_HRANK_NPROC, ierr)

  !--- grid-type selector (LaRT v2.10 style): map legacy booleans and validate.
  reflected_axis=[par%xyz_symmetry,par%xyz_symmetry,par%xyz_symmetry.or.par%z_symmetry]
  if ((par%use_amr_grid.or.par%grid_type=='amr').and.(any(reflected_axis).or.par%xy_periodic)) &
       error stop 'AMR requires open boundaries: xyz_symmetry, z_symmetry and xy_periodic are unsupported'
  if ((par%use_clump_medium.or.par%grid_type=='clump').and.par%xy_periodic) &
       error stop 'xy_periodic requires a Cartesian grid'
  if (par%xyz_symmetry.and.par%xy_periodic) &
       error stop 'xyz_symmetry and xy_periodic cannot be combined on the x and y faces'
  call check_source_scales()
  if (par%nsource==1.and.listed_sources().and.par%src_tstar(1)<=0.and.par%src_spectrum(1)=='') then
     par%src_tstar(1)=par%tstar
     par%src_spectrum(1)=par%source_spectrum
  endif
  if (any(reflected_axis)) then
     if (par%use_clump_medium.or.par%use_amr_grid.or.par%grid_type/='car') &
         error stop 'Reflected domains require a Cartesian grid'
     call check_fundamental_sources()
     if (par%xyz_symmetry.and.par%geometry=='cylinder'.and.par%spiral_m>0.and.par%spiral_amp/=0) &
         error stop 'xyz_symmetry is incompatible with spiral modulation of cylinder density; use the full x,y grid'
     ! Rays propagate across the reconstructed full box, including observer rays.
     par%xyz_symmetry=.false.
     par%z_symmetry=.false.
  endif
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
     !--- a MoCHII clump medium takes its spheres from the emission file.
     if (par%clump_radius <= 0.0_wp .and. len_trim(par%clump_input_file) == 0 .and. &
         par%mochii_emis_file == '') then
        if (mpar%p_rank == 0) write(*,'(a)') &
           'ERROR: a generated clump population requires par%clump_radius > 0.'
        call MPI_FINALIZE(ierr);  stop 1
     endif
     if (len_trim(par%clump_input_file) == 0 .and. par%clump_N_clumps <= 0 .and. &
         par%clump_f_vol <= 0.0_wp .and. par%clump_f_cov <= 0.0_wp .and. par%mochii_emis_file == '') then
        if (mpar%p_rank == 0) write(*,'(a)') &
           'ERROR: clump medium requires one of clump_N_clumps / clump_f_vol / clump_f_cov (or clump_input_file).'
        call MPI_FINALIZE(ierr);  stop 1
     endif
     !--- a thermal zone and the J tally divide by the whole volume of each
     !--- clump, so a clump cut by rmax is not allowed there.
     if (.not. par%clump_fully_inside .and. (par%use_dustemis .or. par%save_jlam)) then
        if (mpar%p_rank == 0) write(*,'(a)') &
           'ERROR: par%clump_fully_inside = .false. is not available with par%use_dustemis or '// &
           'par%save_jlam (a clump cut by rmax has no whole volume for its dust zone).'
        call MPI_FINALIZE(ierr);  stop 1
     endif
  endif

  if (len_trim(par%scatt_mat_file) == 0) par%use_stokes = .false.
  if (par%use_stokes) then
     call setup_scattering_matrix(par%scatt_mat_file)
  endif

  !--- source spectrum shape/absolute mode (par%spectrum_type).  It sets the
  !--- column units of every source spectrum file; a physical type makes the
  !--- file luminosity ABSOLUTE (derived from the file integral when the scale is
  !--- unset), while 'shape' keeps the legacy renormalize-to-scale behavior.
  block
    logical :: is_phys, has_global_spec, has_any_srcspec, src_is_absolute, ext_is_absolute
    integer :: is
    select case (trim(par%spectrum_type))
    case ('shape', 'per_um', 'per_ang', 'per_hz', 'per_ev')
       is_phys = trim(par%spectrum_type) /= 'shape'
    case default
       if (mpar%p_rank == 0) write(*,'(a)') &
          'ERROR: par%spectrum_type must be ''shape'' (default), ''per_um'', '// &
          '''per_ang'', ''per_hz'', or ''per_ev''.'
       call MPI_FINALIZE(ierr);  stop 1
    end select
    if (is_phys .and. .not. par%use_sed) then
       if (mpar%p_rank == 0) write(*,'(a)') &
          'ERROR: a physical par%spectrum_type requires par%use_sed = .true. (SED mode only).'
       call MPI_FINALIZE(ierr);  stop 1
    endif
    has_global_spec = len_trim(par%source_spectrum) > 0
    has_any_srcspec = .false.
    if (listed_sources()) then
       do is = 1, min(par%nsource, MAX_SRC)
          if (len_trim(par%src_spectrum(is)) > 0) has_any_srcspec = .true.
       enddo
    endif
    src_is_absolute = par%use_sed .and. is_phys .and. (has_global_spec .or. has_any_srcspec)
    !--- external SED illumination also DERIVES the luminosity (pi*J*A_surface)
    !--- when the mean intensity J is known: par%ext_intensity is set, or a
    !--- physical par%spectrum_type + par%ext_spectrum file yields J from its integral.
    ext_is_absolute = par%use_sed .and. (trim(par%source_geometry(1:8)) == 'external') .and. &
       ( par%ext_intensity > -900.0_wp .or. (is_phys .and. len_trim(par%ext_spectrum) > 0) )
    !--- luminosity sentinel (default -999 = unset): map to the legacy 1.0
    !--- unless an absolute file spectrum will DERIVE it from the file integral.
    if (par%luminosity < -900.0_wp .and. .not. src_is_absolute .and. .not. ext_is_absolute) &
       par%luminosity = 1.0_wp
  end block

  !--- resolve the physical length scale (code unit -> cm) before the SED /
  !--- external-field setup, which converts the illuminated boundary area to cm^2
  !--- for the pi*J*A luminosity.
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

  !--- SED (multi-wavelength) mode: Stage 1 restrictions and setup.
  if (par%use_sed) then
     if (par%use_stokes) then
        if (mpar%p_rank == 0) write(*,'(a)') &
           'ERROR: par%use_sed is incompatible with par%use_stokes (Henyey-Greenstein path only, Stage 1).'
        call MPI_FINALIZE(ierr);  stop 1
     endif
     if (par%use_ag_list .or. par%use_tau_list) then
        if (mpar%p_rank == 0) write(*,'(a)') &
           'ERROR: par%use_sed is incompatible with the (a,g)/tau scans (use_ag_list / use_tau_list).'
        call MPI_FINALIZE(ierr);  stop 1
     endif
     if (trim(par%source_geometry(1:8)) == 'external' .and. &
         trim(par%spectrum_type) /= 'shape' .and. len_trim(par%distance_unit) == 0 .and. &
         mpar%p_rank == 0) write(*,'(a)') &
        'WARNING: external SED with a physical par%spectrum_type and blank par%distance_unit: '// &
        'the surface-area conversion uses code units (par%distance2cm = 1).'
     call setup_sed()
     !--- Stage 6: multiple stellar source components (activated when nsource>1).
     if (listed_sources()) call setup_sources()
  endif

  !--- monochromatic multiple internal sources (the SED path is handled above).
  !--- setup_sources sets use_sources = .true. so gen_photon dispatches to the
  !--- luminosity-weighted component sampler.
  if (.not. par%use_sed .and. listed_sources()) call setup_sources()

  if (.not.listed_sources().and.is_point_source(par%source_geometry,.false.)) &
      par%luminosity=par%luminosity*point_images(par%xs_point,par%ys_point,par%zs_point)

  !--- compose (task C2): an internal source coexisting with an external field
  !--- (not the 'external_*' external-only shorthand).  Runs after the internal
  !--- luminosity is fixed (par%luminosity = L_int at this point).
  call setup_compose()

  !--- quasi-random (Owen-scrambled Sobol) photon launching: validate the
  !--- launch_sequence selection, reject the configurations outside this
  !--- version's scope, then initialize the generator.  Runs after the source
  !--- geometry, compose split, and use_stokes are all finalized.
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

  !--- the all-sky map is a wavelength-resolved (SED) product: its peels are
  !--- the SED ones, and without use_sed it would be written with no
  !--- wavelength plane.
  if (par%allsky .and. .not. par%use_sed) then
     if (mpar%p_rank == 0) write(*,'(a)') &
        'ERROR: par%allsky requires par%use_sed = .true. (the HEALPix map is written for each wavelength bin).'
     call MPI_FINALIZE(ierr);  stop 1
  endif

  !--- Stage 2: J_lambda tally restrictions.
  if (par%save_jlam) then
     if (.not. par%use_sed) then
        if (mpar%p_rank == 0) write(*,'(a)') 'ERROR: par%save_jlam requires par%use_sed = .true.'
        call MPI_FINALIZE(ierr);  stop 1
     endif
     if (par%xy_periodic) then
        if (mpar%p_rank == 0) write(*,'(a)') &
           'ERROR: par%save_jlam is incompatible with xy_periodic.'
        call MPI_FINALIZE(ierr);  stop 1
     endif
  endif


  !--- Stage 3/4: dust thermal emission.
  if (par%use_dustemis) then
     if (.not. par%use_sed) then
        if (mpar%p_rank == 0) write(*,'(a)') 'ERROR: par%use_dustemis requires par%use_sed = .true.'
        call MPI_FINALIZE(ierr);  stop 1
     endif
     select case (trim(par%dust_emission_method))
     case ('lucy')
        if (.not. par%save_jlam) then
           if (mpar%p_rank == 0) write(*,'(a)') &
              'ERROR: dust_emission_method=''lucy'' requires par%save_jlam = .true.'
           call MPI_FINALIZE(ierr);  stop 1
        endif
     case ('bw01')
        !--- The B&W transport writes its own absorbed power and temperature
        !--- (_bwdust); it has no J_lambda output, so the tally would be
        !--- filled and never written.
        if (par%save_jlam) then
           if (mpar%p_rank == 0) write(*,'(a)') &
              'ERROR: par%save_jlam is not available with dust_emission_method=''bw01'' '// &
              '(the J_lambda tally is written by the lucy method or by a run without dust emission).'
           call MPI_FINALIZE(ierr);  stop 1
        endif
     case default
        if (mpar%p_rank == 0) write(*,'(3a)') &
           'ERROR: par%dust_emission_method = ''', trim(par%dust_emission_method), &
           ''' (use ''lucy'' or ''bw01'').'
        call MPI_FINALIZE(ierr);  stop 1
     end select
     if (par%luminosity <= 1.0_wp .and. mpar%p_rank == 0) write(*,'(a)') &
        'WARNING: par%luminosity <= 1; set it to the physical stellar luminosity [erg/s] for absolute dust temperatures.'
     !--- The emission table has one field shape, that of the starlight.  The
     !--- cells that the iteration heats by infrared alone still get PAH bands
     !--- from it.
     if (trim(par%dust_emission_method) == 'lucy' .and. par%dust_fast_table .and. &
         par%dust_niter > 1 .and. mpar%p_rank == 0) then
        write(*,'(a)') 'WARNING: par%dust_fast_table = .true. with par%dust_niter > 1: the table keeps the'
        write(*,'(a)') '         spectral shape of the starlight, so an optically thick medium comes out too'
        write(*,'(a)') '         bright in the mid-infrared (3-20 um, up to ~10 times at tau_V = 100).'
        write(*,'(a)') '         Set par%dust_fast_table = .false. for such a medium.'
     endif
  endif
  !--- The modified random walk acts in the Lucy energy passes (monochromatic
  !--- scattering walk) and in the B&W transport (thermal walk) only.
  if (par%use_mrw .and. .not. par%use_dustemis) then
     if (mpar%p_rank == 0) write(*,'(a)') &
        'ERROR: par%use_mrw requires par%use_dustemis = .true. (dust_emission_method ''lucy'' or ''bw01'').'
     call MPI_FINALIZE(ierr);  stop 1
  endif
  !--- The thermal walk counts events since the packet entered its cell; a
  !--- periodic wrap can return it to the same cell index unnoticed.
  if (trim(par%grid_type) == 'clump' .and. par%clump_sed_points < 1) then
     if (mpar%p_rank == 0) write(*,'(a,i0)') 'ERROR: par%clump_sed_points must be >= 1; it is ', &
        par%clump_sed_points
     call MPI_FINALIZE(ierr);  stop 1
  endif
  if (par%use_mrw .and. par%xy_periodic) then
     if (mpar%p_rank == 0) write(*,'(a)') 'ERROR: par%use_mrw does not support par%xy_periodic.'
     call MPI_FINALIZE(ierr);  stop 1
  endif

  !--- The named grain model.  It is built whenever the transport takes its
  !--- cross sections from it (par%kext_file blank) or the Lucy iteration needs
  !--- its emission, so both cases are checked here.  Only the name is checked:
  !--- everything the build reads is resolved from par%sed_datadir by SEDust,
  !--- which reports what it cannot read as a build status.
  if (par%use_sed .and. (len_trim(par%kext_file) == 0 .or. &
      (par%use_dustemis .and. trim(par%dust_emission_method) == 'lucy'))) then
     select case (trim(par%dust_model))
     case ('astrodust', 'dl07', 'mrn', 'zubko', 'themis', 'g18d')
     case default
        if (mpar%p_rank == 0) write(*,'(3a)') &
           'ERROR: par%dust_model = ''', trim(par%dust_model), &
           ''' unknown (use ''astrodust'', ''dl07'', ''mrn'', ''zubko'', ''themis'', or ''g18d'').'
        call MPI_FINALIZE(ierr);  stop 1
     end select
  endif

  !--- Scan modes: (a,g) -- Seon 2010, PKAS, 25, 177; tau (polychromatic) -- Jonsson
  !--- 2006, MNRAS, 372, 2.  The two compose into scatt(x,y,a,g,tau).
  if (par%use_ag_list .or. par%use_tau_list) then
     if (par%use_stokes) then
        if (mpar%p_rank == 0) write(*,'(a)') &
           'ERROR: scan (use_ag_list / use_tau_list) is incompatible with par%use_stokes (Henyey-Greenstein path only).'
        call MPI_FINALIZE(ierr)
        stop 1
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

  !--- Output names: a given par%out_file is checked with the other quoted
  !--- values of &parameters above; a composed name must fit its key.
  if (len_trim(par%out_file) == 0) then
     call check_name_capacity('par%base_name', get_base_input_name(model_infile), len(par%base_name))
     par%base_name = get_base_input_name(model_infile)
     call check_name_capacity('par%out_file', trim(par%base_name)//'_obs'//trim(io_file_extension(par%file_format)), &
        len(par%out_file))
     par%out_file  = trim(par%base_name)//'_obs'//trim(io_file_extension(par%file_format))
  else
     par%base_name = get_base_name(trim(par%out_file))
     if (len_trim(par%base_name)==0) error stop 'par%out_file must name a file'
     islash=index(par%base_name,'/',back=.true.)
     if (islash>0) then
        output_directory_exists = path_exists(par%base_name(:islash)//'.')
        if (.not.output_directory_exists) error stop 'Output directory does not exist: '//par%base_name(:islash)
     endif
     !--- par%file_format is authoritative. If par%out_file carries a different
     !    extension than par%file_format implies, rewrite the extension
     !    (preserving the directory prefix) and warn the user; a name without
     !    an extension takes it silently. This avoids the
     !    silent mismatch where the main file would land in one format and
     !    derived files (peeloff, sightline, ...) in another, since the
     !    derived names always use par%file_format.
     block
       character(len=:), allocatable :: expected_ext, current_ext, new_out_file
       integer :: lo
       expected_ext = io_file_extension(par%file_format)
       lo           = len_trim(par%out_file)
       current_ext  = ''
       if (lo >= 8) then
          if (par%out_file(lo-7:lo) == '.fits.gz') current_ext = '.fits.gz'
       endif
       if (trim(current_ext) == '' .and. lo >= 5) then
          if (par%out_file(lo-4:lo) == '.hdf5') current_ext = '.hdf5'
          if (par%out_file(lo-4:lo) == '.fits') current_ext = '.fits'
       endif
       if (trim(current_ext) == '' .and. lo >= 3) then
          if (par%out_file(lo-2:lo) == '.h5') current_ext = '.h5'
       endif
       if (trim(current_ext) /= trim(expected_ext)) then
          new_out_file = trim(par%base_name)//trim(expected_ext)
          call check_name_capacity('par%out_file', new_out_file, len(par%out_file))
          !--- a name without an extension takes it silently
          if (mpar%p_rank == 0 .and. trim(current_ext) /= '') then
             write(*,'(a)')  '---'
             write(*,'(4a)') 'WARNING: par%out_file (', trim(par%out_file), &
                  ') does not match par%file_format = ', trim(par%file_format)
             write(*,'(2a)') '         Overriding par%out_file to: ', trim(new_out_file)
             write(*,'(a)')  '---'
          endif
          par%out_file = new_out_file
       endif
     end block
  endif

  if (par%mochii_emis_file /= '') then
     call prepare_mochii_optics()
  end if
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

  subroutine check_source_scales()
    use define, only: par, wp, MAX_SRC, listed_sources, is_point_source
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    integer :: i
    real(wp) :: height
    character(len=32) :: geometry
    if (par%nsource > MAX_SRC) error stop 'nsource exceeds the source array capacity'
    do i=1,par%nsource
       geometry=par%source_geometry
       height=par%source_zscale
       if (listed_sources()) then
          geometry=par%src_geometry(i)
          height=par%src_zscale(i)
       endif
       if (listed_sources()) then
          select case(geometry)
          case('sersic','boxy','bar','xbar')
             if (.not.all(ieee_is_finite([par%src_reff(i),par%src_axial_ratio(i),par%rmax]))) &
                 error stop 'Bulge scale, flattening and outer radius must be finite'
             if (min(par%src_reff(i),par%src_axial_ratio(i),par%rmax)<=0) &
                 error stop 'Bulge scale, flattening and outer radius must be positive'
             if (geometry/='sersic'.and..not.(par%src_boxiness(i)>0)) error stop 'Bulge boxiness must be positive'
             if ((geometry=='sersic'.or.geometry=='boxy').and..not.(par%src_sersic_index(i)>0)) &
                 error stop 'Bulge index must be positive'
          end select
       endif
       select case(geometry)
       case('gaussian','exponential','sech','exp_spiral')
          if (.not.ieee_is_finite(height)) error stop 'Stellar vertical scale height must be finite and positive'
          if (height<=0) error stop 'Stellar vertical scale height must be finite and positive'
       end select
    enddo
  end subroutine check_source_scales

  subroutine check_fundamental_sources()
    use define, only: par, wp, MAX_SRC, listed_sources, is_point_source
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    integer :: i
    real(wp) :: lower(3), upper(3), position(3)
    upper = [par%xmax, par%ymax, par%zmax]
    lower = -upper
    lower(3) = 0
    if (par%xyz_symmetry) lower(1:2) = 0
    if (par%nsource > MAX_SRC) error stop 'nsource exceeds the source array capacity'
    do i = 1, par%nsource
       if (.not.listed_sources()) then
          if (par%xyz_symmetry.and.par%source_geometry=='exp_spiral'.and.par%spiral_m>0.and.par%spiral_amp/=0) then
             if (par%source_rscale>0) error stop 'xyz_symmetry is incompatible with modulated exp_spiral sources; use the full x,y grid'
          endif
          if (.not.is_point_source(par%source_geometry,.false.)) cycle
          position = [par%xs_point, par%ys_point, par%zs_point]
       else
          if (par%xyz_symmetry.and.par%src_geometry(i)=='exp_spiral'.and.par%spiral_m>0.and.par%spiral_amp/=0) then
             if (par%src_rscale(i)>0) error stop 'xyz_symmetry is incompatible with modulated exp_spiral sources; use the full x,y grid'
          endif
          if (.not.is_point_source(par%src_geometry(i),.true.)) cycle
          position = [par%src_x(i), par%src_y(i), par%src_z(i)]
       endif
       if (.not.all(ieee_is_finite(position)) .or. any(position < lower) .or. any(position > upper)) &
          error stop 'The source list must hold fundamental-domain sources only'
    enddo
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
  if (par%use_sed) then
     !--- SED (multi-wavelength) mode: H-G no-Stokes path with
     !--- wavelength-dependent albedo/g and s_ext-rescaled optical depths.
     scattering               => scatter_dust_nostokes_sed
     peeling_scattered_photon => peeling_scattered_photon_nostokes_sed
     !--- external sources keep the (now SED-aware) external direct peel bound
     !--- above; only an internal source uses the SED point-source direct peel.
     if (trim(par%source_geometry(1:8)) /= 'external') &
        peeling_direct_photon => peeling_direct_photon_nostokes_sed
  else if (par%use_tau_list) then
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

  !--- all MoCHII lines: line weights in the scattering and both peel-offs
  if (mochii_all_lines) then
     scattering               => scatter_dust_lines
     peeling_scattered_photon => peeling_scattered_photon_lines
     peeling_direct_photon    => peeling_direct_photon_lines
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
  !--- compose (task C2): decide whether an internal source composes with an
  !--- isotropic external field, and if so build the luminosity split.  Leaves
  !--- compose_ext = .false. (no-op) for every legacy path.
  subroutine setup_compose
  use define
  use compose_mod
  use sed_mod, only : setup_sed_external, ext_surface_area, sed_lum, sed_ext_lum
  use mpi
  implicit none
  real(kind=wp) :: L_int, L_ext, L_tot, J_ext, A_surf
  logical :: ext_on
  integer :: ierr

  compose_ext  = .false.
  int_lum_frac = 0.0_wp
  Lpacket_tot  = par%luminosity/dble(par%nphotons)

  !--- the 'external_*' shorthand is the external-only path: never composed.
  if (trim(par%source_geometry(1:8)) == 'external') return
  if (par%nsource < 1) return

  !--- is an external field switched on?
  if (par%use_sed) then
     ext_on = (par%ext_intensity > -900.0_wp) .or. (len_trim(par%ext_spectrum) > 0) &
              .or. (par%ext_tstar > 0.0_wp)
  else
     ext_on = (par%ext_intensity > 0.0_wp)
  endif
  if (.not. ext_on) return

  !--- restrictions outside the scope of this task.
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
     !--- ok
  case default
     if (mpar%p_rank == 0) write(*,'(3a)') &
        'ERROR: par%ext_geometry = ''', trim(par%ext_geometry), ''' (use ''sph'', ''cyl'', or ''rec'').'
     call MPI_FINALIZE(ierr);  stop 1
  end select

  !--- internal luminosity (already fixed by setup_sed / setup_sources).
  L_int = par%luminosity

  !--- external luminosity L_ext = pi * J * A_surface.
  if (par%use_sed) then
     !--- also builds the external-field spectrum alias (sample_ext_lambda).
     call setup_sed_external(compose_mode=.true., lum_out=L_ext)
  else
     J_ext  = par%ext_intensity
     A_surf = ext_surface_area(par%ext_geometry)
     L_ext  = pi * J_ext * A_surf
  endif

  if (.not. (L_ext > 0.0_wp)) then
     if (mpar%p_rank == 0) write(*,'(a)') &
        'ERROR: composed external luminosity L_ext = pi*J*A is not positive (check par%ext_intensity / ext_spectrum).'
     call MPI_FINALIZE(ierr);  stop 1
  endif

  L_tot          = L_int + L_ext
  int_lum_frac   = L_int/L_tot
  Lpacket_tot    = L_tot/dble(par%nphotons)
  par%luminosity = L_tot
  compose_ext    = .true.
  if (par%use_sed) sed_lum = int_lum_frac*sed_lum + (L_ext/L_tot)*sed_ext_lum

  if (mpar%p_rank == 0) then
     write(*,'(a)')        '--- Compose: internal source + external field (task C2) ---'
     write(*,'(2a)')       'external boundary geometry: ', trim(par%ext_geometry)
     write(*,'(a,es12.4)') 'L_internal (erg/s)        : ', L_int
     write(*,'(a,es12.4)') 'L_external (erg/s)        : ', L_ext
     write(*,'(a,es12.4)') 'L_total    (erg/s)        : ', L_tot
     write(*,'(a,f9.5)')   'internal photon fraction  : ', int_lum_frac
  endif
  end subroutine setup_compose
  !=================================================
  !+++++++++++++++++++++++++++++++++++++++++++
  !--- whether a file or directory exists (POSIX access).  Fortran INQUIRE
  !--- on a directory is compiler dependent: Intel ifx returns .false.
  logical function path_exists(path)
  use, intrinsic :: iso_c_binding, only: c_char, c_int, c_null_char
  character(*), intent(in) :: path
  interface
     integer(c_int) function c_access(name, mode) bind(C, name='access')
     import :: c_char, c_int
     character(kind=c_char), intent(in) :: name(*)
     integer(c_int), value :: mode
     end function c_access
  end interface
  integer(c_int), parameter :: F_OK = 0_c_int
  path_exists = c_access(trim(path)//c_null_char, F_OK) == 0_c_int
  end function path_exists
end module setup_mod
