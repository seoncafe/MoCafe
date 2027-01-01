module jtally_mod
!--- Mean-intensity tally J_lambda(cell) for MoCafe v2.00 (Stage 2).
!--- Lucy (1999) pathlength estimator: every actual photon path segment
!--- contributes Lpacket*wgt*dl to its (wavelength-bin, cell) slot, Lpacket
!--- the luminosity of the packet; the mean intensity follows as
!--- J_lambda = Sum(Lpacket*wgt*dl) / (4 pi V dlam).
!---
!--- The forced first scattering biases the free-path distribution of the
!--- nscatt = 0 flight, so that flight is tallied ANALYTICALLY instead:
!--- the raytrace_to_edge routine of the grid (Cartesian, AMR, clumps) already
!--- walks the full ray to the grid edge, and (with jt_first = .true.)
!--- accumulates the exact expectation
!---    Lpacket * wgt * Int exp(-tau_lambda(l)) dl
!---      = Lpacket * wgt * (exp(-s*tau_in) - exp(-s*tau_out)) / (rhokap*s)
!--- per cell (zero-variance direct component).  Flights with nscatt >= 1
!--- sample the standard exponential free path and are tallied along the
!--- actual walked segments in the raytrace_to_tau routine (unbiased).
!---
!--- The tally array is private to each MPI rank; jtally_reduce sums it over
!--- the ranks after each pass (MPI_ALLREDUCE).  SED mode only (par%use_sed).
  use define
  use reflection_mod, only: stored_cell,positive_cell,cell_images,input_shape,reflected_axis,stored_ijk
  use mathlib,        only: one_minus_exp
  implicit none
  public

  logical :: jt_on    = .false.  ! master switch (par%save_jlam, set in jtally_setup)
  logical :: jt_first = .false.  ! analytic first-flight tally inside the raytrace_to_edge routines
  !--- (nlambda, ncell): Sum(Lpacket*wgt*dl).  ncell = nx*ny*nz ('car') or
  !--- nleaf ('amr'); the linear cell id is defined in cellinfo_mod.
  real(kind=wp), pointer :: jt_sum(:,:) => null()
  !--- (ncell): Sum(Lpacket*wgt*dl * C_abs/C_ext_ref) with the cross sections
  !--- taken at each photon's own wavelength.  The absorbed power of a cell is
  !--- rhokap*jt_abs, exactly; forming it from jt_sum instead would have to use
  !--- one cross section for a whole wavelength bin, which biases the dust
  !--- luminosity and therefore the dust temperature.
  real(kind=wp), pointer :: jt_abs(:) => null()
  integer :: jt_ncell = 0
  real(kind=wp) :: jt_eabs = 0.0_wp  ! independent absorbed-energy counter: Sum Lpacket*wgt*(1-albedo)

contains

  !---------------------------------------------------------------
  !--- analytic J tally in each cell of the (forced) first flight: contribution
  !--- wgt * Int exp(-tau_lambda) dl over the cell (exact expectation of the
  !--- unscattered pathlength).  Updates the running cell-entry attenuation
  !--- expo = exp(-s_ext*tau).
  subroutine jt_edge_cell(photon0, cid, seg, rhokap, expo)
  implicit none
  type(photon_type), intent(in)    :: photon0
  integer,           intent(in)    :: cid            ! linear cell id
  real(kind=wp),     intent(in)    :: seg, rhokap
  real(kind=wp),     intent(inout) :: expo
  real(kind=wp) :: alpha, dep

  integer :: ic

  alpha = rhokap * photon0%s_ext
  if (alpha*seg > 0.0_wp) then
     !--- the attenuated share expo (1 - exp(-alpha seg)), formed without the
     !--- cancellation of a thin segment (alpha seg ~ 1e-6 for infrared
     !--- packets in small cells or clumps).
     dep      = photon0%wgt*photon0%Lpacket*expo*one_minus_exp(alpha*seg)/alpha
     expo     = expo * exp(-alpha*seg)
  else
     dep      = photon0%wgt*photon0%Lpacket*expo*seg
  endif
  ic=stored_cell(cid)
  jt_sum(photon0%il,ic) = jt_sum(photon0%il,ic) + dep
  jt_abs(ic) = jt_abs(ic) + dep*photon0%s_ext*(1.0_wp - photon0%albedo)
  end subroutine jt_edge_cell

  !---------------------------------------------------------------
  !--- pathlength J tally of one walked segment: the energy carried through the
  !--- cell, and the share of it the dust absorbs at this photon's wavelength.
  subroutine jt_step_cell(photon, cid, seg)
  implicit none
  type(photon_type), intent(in) :: photon
  integer,           intent(in) :: cid            ! linear cell id
  real(kind=wp),     intent(in) :: seg            ! path length in the cell
  real(kind=wp) :: dep
  integer :: ic
  dep = photon%wgt*photon%Lpacket*seg
  ic=stored_cell(cid)
  jt_sum(photon%il,ic) = jt_sum(photon%il,ic) + dep
  jt_abs(ic)           = jt_abs(ic)           + dep*photon%s_ext*(1.0_wp - photon%albedo)
  end subroutine jt_step_cell

  !---------------------------------------------------------------

  subroutine jtally_setup(grid)
  use sed_mod,      only : sed_nlam
  use memory_mod,   only : create_mem
  use cellinfo_mod, only : ncell_total
  implicit none
  type(grid_type), intent(in) :: grid
  real(kind=wp) :: mem_gb

  jt_ncell = ncell_total(grid)
  if(any(reflected_axis)) jt_ncell=product(input_shape)
  mem_gb = real(sed_nlam,wp)*jt_ncell*8.0_wp/1024.0_wp**3
  if (mpar%p_rank == 0) then
     write(*,'(a,i0,a,f8.3,a)') 'J_lambda tally: ', jt_ncell, ' cells, ', mem_gb, ' GB per MPI rank'
     if (mem_gb > 4.0_wp) write(*,'(a)') &
        'WARNING: J_lambda tally is large; consider fewer wavelength bins or cells.'
  endif
  call create_mem(jt_sum, [sed_nlam, jt_ncell])
  call create_mem(jt_abs, [jt_ncell])
  jt_sum(:,:) = 0.0_wp
  jt_abs(:)   = 0.0_wp
  jt_eabs = 0.0_wp
  jt_on   = .true.
  end subroutine jtally_setup

  !---------------------------------------------------------------
  subroutine jtally_reduce()
  use mpi
  implicit none
  integer :: ierr, ic, nchunk, i0, n
  !--- ALLREDUCE (not reduce-to-0) so every rank holds the full tally: the
  !--- dust-emission stage distributes cells across ranks and reads jt_sum
  !--- locally.  Reduce in chunks of cells to keep each MPI count within int32.
  if (.not. jt_on) return
  nchunk = max(1, 100000000/max(size(jt_sum,1),1))   ! ~1e8 elements per call
  i0 = 1
  do while (i0 <= jt_ncell)
     n = min(nchunk, jt_ncell-i0+1)
     call MPI_ALLREDUCE(MPI_IN_PLACE, jt_sum(:,i0:i0+n-1), int(size(jt_sum,1)*n), &
                        MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
     i0 = i0 + n
  enddo
  call MPI_ALLREDUCE(MPI_IN_PLACE, jt_abs, jt_ncell, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
  call MPI_ALLREDUCE(MPI_IN_PLACE, jt_eabs, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
  end subroutine jtally_reduce

  !---------------------------------------------------------------
  !--- convert the tally to J_lambda and write '<base>_jlam.<ext>'.
  !--- J_lambda units: [luminosity unit] / dist_cm^2 / um / sr, where
  !--- dist_cm = par%distance2cm (1 when no physical unit is given).
  !--- Also writes the wavelength-integrated J_bol(x,y,z) and, for the
  !--- energy-conservation check, prints the absorbed luminosity from the
  !--- tally (A) against the independent event counter (B).
  subroutine jtally_write(grid)
  use sed_mod,      only : sed_nlam, sed_wave, sed_dwave, sed_cext_ref
  use cellinfo_mod, only : cell_rhokap, cell_volume, cell_center, car_ijk, write_leaf_sizes, &
                           cell_of_row, nrow_leaf_output
  use iofile_mod
  use utility,      only : get_base_name
  implicit none
  type(grid_type), intent(in) :: grid
  type(io_file_type) :: file
  character(len=:), allocatable :: filename
  real(kind=wp), allocatable :: jbol(:), jcube(:,:,:,:), jbolc(:,:,:), leafxyz(:,:)
  real(kind=wp), allocatable :: jrow(:,:), jbolrow(:)     ! J of the leaves in the order of the file
  real(kind=wp) :: fac, eabs_A, eabs_B, rhk, cx, cy, cz
  integer :: status, il, ic, jc, i, j, k, q(3), nrow
  logical :: is_leaf

  if (mpar%p_rank /= 0 .or. .not. associated(jt_sum)) return
  is_leaf = par%grid_type == 'amr' .or. par%grid_type == 'clump'

  !--- energy-conservation check (jt_sum carries Lpacket; A = tally, B = counter).
  eabs_A = 0.0_wp
  do ic = 1, jt_ncell
     rhk = cell_rhokap(grid, positive_cell(ic))
     if (rhk > 0.0_wp) eabs_A = eabs_A + rhk*jt_abs(ic)
  enddo
  eabs_B = jt_eabs
  write(*,'(a)')        '--- J_lambda tally: energy conservation check ---'
  write(*,'(a,es14.6)') 'absorbed L (pathlength tally, A): ', eabs_A
  write(*,'(a,es14.6)') 'absorbed L (event counter,    B): ', eabs_B
  if (eabs_B > 0.0_wp) write(*,'(a,f12.8)') 'ratio A/B                       : ', eabs_A/eabs_B

  !--- convert Sum(Lpacket*wgt*dl) -> J_lambda [erg/s/cm^2/sr/um] per cell.
  do ic = 1, jt_ncell
     fac = 1.0_wp/(fourpi*cell_volume(grid,positive_cell(ic))*cell_images(ic)*par%distance2cm**2)
     do il = 1, sed_nlam
        jt_sum(il,ic) = jt_sum(il,ic)*(fac/sed_dwave(il))
     enddo
  enddo
  allocate(jbol(jt_ncell))
  do ic = 1, jt_ncell
     jbol(ic) = sum(jt_sum(:,ic)*sed_dwave(:))
  enddo

  status = 0
  filename = trim(get_base_name(par%out_file))//'_jlam'//trim(io_file_extension(par%file_format))
  status = 0
  call io_open_new(file, trim(filename), status)
  if (status /= 0) error stop 'Cannot create output file '//trim(filename)

  if (is_leaf) then
     !--- AMR or clumps: write the J_lambda(nlam,nrow), J_bol, and x,y,z of the
     !--- leaves in the order of the leaf file (cellinfo_mod::cell_of_row), or
     !--- of the clumps.  The leaves that fill the holes of the file are not written.
     nrow = nrow_leaf_output()
     allocate(jrow(sed_nlam,nrow), jbolrow(nrow), leafxyz(nrow,3))
     do ic = 1, nrow
        jc = cell_of_row(ic)
        jrow(:,ic)  = jt_sum(:,jc)
        jbolrow(ic) = jbol(jc)
        call cell_center(grid, jc, cx, cy, cz)
        leafxyz(ic,:) = [cx, cy, cz]
     enddo
     call io_append_image(file, jrow, status, bitpix=-64)
     call io_put_keyword(file,'EXTNAME','J_lambda','J(lambda,leaf) mean intensity',status)
     call io_put_keyword(file,'J_UNIT','luminosity/dist_cm^2/um/sr','J_lambda unit',status)
     call write_jlam_keys(file, sed_cext_ref, eabs_A, eabs_B)
     call io_append_image(file, jbolrow, status, bitpix=-64)
     call io_put_keyword(file,'EXTNAME','J_bol','wavelength-integrated J per leaf',status)
     call io_append_image(file, leafxyz, status, bitpix=-64)
     call io_put_keyword(file,'EXTNAME','LeafXYZ','leaf center x,y,z (code units)',status)
     call write_leaf_sizes(file,status)
     deallocate(jrow, jbolrow, leafxyz)
  else
     !--- Cartesian: reshape to the (nlam,nx,ny,nz) cube for backward-compatible output.
     allocate(jcube(sed_nlam,input_shape(1),input_shape(2),input_shape(3)), jbolc(input_shape(1),input_shape(2),input_shape(3)))
     jcube=0; jbolc=0
     do ic = 1, jt_ncell
        q=stored_ijk(ic)
        jcube(:,q(1),q(2),q(3))=jt_sum(:,ic)
        jbolc(q(1),q(2),q(3))=jbol(ic)
     enddo
     call io_append_image(file, jcube, status, bitpix=-64)
     call io_put_keyword(file,'EXTNAME','J_lambda','J(lambda,x,y,z) mean intensity',status)
     call io_put_keyword(file,'J_UNIT','luminosity/dist_cm^2/um/sr','J_lambda unit',status)
     call write_jlam_keys(file, sed_cext_ref, eabs_A, eabs_B)
     call io_append_image(file, jbolc, status, bitpix=-64)
     call io_put_keyword(file,'EXTNAME','J_bol','wavelength-integrated J(x,y,z)',status)
     call io_put_keyword(file,'J_UNIT','luminosity/dist_cm^2/sr','J_bol unit',status)
     deallocate(jcube, jbolc)
  endif
  call io_append_image(file, sed_wave, status, bitpix=-64)
  call io_put_keyword(file,'EXTNAME','Wavelength','bin centers [um]',status)
  call io_append_image(file, sed_dwave, status, bitpix=-64)
  call io_put_keyword(file,'EXTNAME','Dwavelength','bin widths [um]',status)
  call io_close(file, status)
  write(*,'(2a)') 'J_lambda written to: ', trim(filename)
  deallocate(jbol)
  end subroutine jtally_write

  !---------------------------------------------------------------
  subroutine write_jlam_keys(file, cext_ref, eabs_A, eabs_B)
  use sed_mod,   only : sed_nlam
  use cellinfo_mod, only: write_grid_units
  use iofile_mod
  implicit none
  type(io_file_type), intent(inout) :: file
  real(kind=wp),      intent(in)    :: cext_ref, eabs_A, eabs_B
  integer :: status
  status = 0
  call io_put_keyword(file,'SED_NLAM', sed_nlam,       'number of wavelength bins',     status)
  call io_put_keyword(file,'SED_LREF', par%lambda_ref, 'reference wavelength [um]',     status)
  call io_put_keyword(file,'SED_CREF', cext_ref,       'C_ext/H at lambda_ref [cm^2/H]',status)
  call io_put_keyword(file,'TOT_LUM',  par%luminosity, 'total luminosity',              status)
  call write_grid_units(file,status)
  call io_put_keyword(file,'nphotons', par%no_photons, 'number of photons',             status)
  if (trim(par%grid_type) == 'clump') then
     call io_put_keyword(file,'taumax', par%taumax, 'tau_max: direction mean of radial tau (clump)', status)
  else
     call io_put_keyword(file,'taumax', par%taumax, 'tau_max at lambda_ref (+z ray from center)', status)
  endif
  call io_put_keyword(file,'EABS_A',   eabs_A, 'absorbed L (pathlength tally)',         status)
  call io_put_keyword(file,'EABS_B',   eabs_B, 'absorbed L (event counter)',            status)
  end subroutine write_jlam_keys

end module jtally_mod
