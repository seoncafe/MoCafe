module dustemis_mod
!--- Dust thermal emission via the SEDust library (MoCafe v2.00, Stage 3).
!--- Mode 1 (Lucy 1999): from the mean intensity J_lambda of each cell tallied by
!--- jtally_mod, compute each cell's dust emission spectrum with SEDust
!--- (equilibrium + stochastically heated grains + PAHs), then produce the
!--- emergent dust thermal SED.
!---
!--- With par%dust_niter = 1 a single stellar pass sets J_lambda and the dust
!--- emission is computed once, which is exact in the limit that the dust is
!--- optically thin to its own (re-emitted) radiation.  With par%dust_niter > 1
!--- lucy_mod iterates: the dust photons are transported and tallied too, and
!--- compute_dustemis is called with the total (stellar + dust) J_lambda.
!---
!--- Units.  MoCafe J_lambda is assembled in CGS [erg s^-1 cm^-2 sr^-1 um^-1]
!--- from the pathlength tally jt_sum = Sum(Lpacket*wgt*dl), Lpacket the
!--- luminosity [erg/s] of each photon packet:
!---   J_cgs(il) = jt_sum(il,cell) / (4 pi V dlam) / dist_cm^2 .
!--- SEDust's Planck (bbody) is SI [W m^-2 sr^-1 m^-1], so
!--- J_SI = 1.0e3 * J_cgs.  dust_emission returns
!--- lamI_total(lambda) = lambda * (emission per H) whose SHAPE gives the
!--- spectral PDF; the absolute luminosity of each cell is set to the locally
!--- absorbed power (radiative equilibrium), which is exact by construction and
!--- sidesteps the SEDust absolute-normalization convention.
  use define
  use qmc_mod,      only : qmc_uniforms_keyed
  use reflection_mod, only: stored_cell, stored_ijk, positive_cell, image_cell, cell_images, input_shape, reflected_axis
  use cellinfo_mod, only : ncell_total, cell_rhokap, cell_volume, cell_center, &
                           cell_random_position, cell_random_position_u, &
                           cell_center_photon, car_ijk
  use dust_lib, only : dust_emis_table_t, &
                       dust_emission, dust_emission_single_teq, &
                       dust_build_table, dust_emission_interp, &
                       dust_nlam, dust_lambda, radiation_absorption, &
                       isolated_radiation_support_count
  use grain_model_mod, only : dmodel, build_grain_model
  implicit none
  private
  public :: setup_dustemis, compute_dustemis, write_dustemis, gen_dust_photon
  public :: gen_dust_photon_qmc
  public :: Labs_total, dustemis_ready

  integer                    :: nl_sed = 0            ! SEDust wavelength grid length
  real(kind=wp), allocatable :: lam_sed(:)           ! SEDust lambda grid [um]
  !--- fast-path emission table (par%dust_fast_table): emission spectrum vs the
  !--- intensity scaling U for a fixed reference field shape J_ref.  Built once
  !--- from the stellar radiation field; per cell an O(us) log-log interpolation
  !--- replaces the O(0.1 s) exact SEDust solve.  The U of a cell is the power its
  !--- field deposits in the grains over that of J_ref,
  !---    U = Int C_abs J dlam / Int C_abs J_ref dlam ,
  !--- so the grains near equilibrium, whose emission follows the power they
  !--- absorb, are close to right in a field of any shape.  The stochastically
  !--- heated grains and PAHs also depend on the photon energies, and there the
  !--- table is approximate where the local spectral SHAPE departs from J_ref
  !--- (e.g. hardened fields near a star, or cells heated by infrared alone).
  type(dust_emis_table_t)    :: emtab
  logical                    :: table_built = .false.
  real(kind=wp)              :: absorbed_ref = 0.0_wp ! Int C_abs J_ref dlam (the U = 1 field)
  real(kind=wp), allocatable :: cabs_sed(:)          ! (nl_sed) C_abs of the whole grain model [cm^2/H]
  real(kind=wp), allocatable :: cell_Lemit(:)        ! emitted (=absorbed) L summed over cell images [erg/s]
  !--- (nl_mc+1, ncell) lambda*j_lambda at the wavelength-bin EDGES, normalized
  !--- so the spectrum integrates to 1 over the grid.  Holding the edges rather
  !--- than the bin centers makes each cell's emission spectrum a power law
  !--- across every bin -- the reading tabulated spectra already get, and the
  !--- one a dust spectrum actually follows over a bin spanning a decade of
  !--- emissivity.  The energy of a bin is then an exact integral, and a photon
  !--- draws a continuous wavelength inside the bin instead of sitting at its
  !--- center.
  real(kind=wp), allocatable :: cell_lamj_edge(:,:)
  real(kind=wp), allocatable :: cell_cdfw(:,:)       ! (nl_mc, ncell) cumulative bin energy (wavelength sampling)
  real(kind=wp), allocatable :: cell_Teq(:)          ! luminosity-weighted equilibrium-ish T of each cell [K] (diagnostic)
  real(kind=wp), allocatable :: cell_Lcdf(:)         ! (ncell) cumulative of cell_Lemit (cell sampling), normalized
  real(kind=wp) :: Labs_total = 0.0_wp               ! total absorbed L over the grid [erg/s]
  logical       :: dustemis_ready = .false.          ! .true. once a nonzero emission field exists
  integer :: ncell_tot = 0

contains
  !---------------------------------------------------------------
  subroutine setup_dustemis(grid)
  use mpi
  use sed_mod, only : sed_nlam
  implicit none
  type(grid_type), intent(in) :: grid

  !--- the same model object that supplied the transport cross sections in
  !--- sed_mod; already built there, so this returns at once.
  call build_grain_model()

  nl_sed = dust_nlam(dmodel)
  lam_sed = dust_lambda(dmodel)          ! allocatable assignment
  ncell_tot = ncell_total(grid)
  if (any(reflected_axis)) ncell_tot = product(input_shape)

  if (mpar%p_rank == 0) then
     write(*,'(a)')      '--- Dust thermal emission (SEDust, Mode 1 Lucy, non-iterative) ---'
     write(*,'(2a)')     'dust model                : ', trim(dmodel%name)
     write(*,'(a,i6)')   'SEDust wavelength grid    : ', nl_sed
     write(*,'(a,2es11.3)') 'SEDust lambda range (um)  : ', lam_sed(1), lam_sed(nl_sed)
     !--- the cell arrays of each rank: J tally and its stellar copy (Lucy),
     !--- the emission edges and the wavelength CDF of every cell
     write(*,'(a,i0,a,f10.3,a)') 'dust-emission arrays      : ', ncell_tot, ' cells, ', &
        8.0_wp*real(ncell_tot, wp)*real(4*sed_nlam + 1, wp) &
        /1024.0_wp**3, ' GB on each MPI rank'
  endif
  end subroutine setup_dustemis

  !---------------------------------------------------------------
  !--- MPI_SUM over all ranks of a (m, n) array in column pieces, so that no
  !--- single call counts more than huge(0) elements (a medium with many cells
  !--- times many bins exceeds the 32-bit count).
  subroutine allreduce_sum_columns(a)
  use mpi
  real(kind=wp), intent(inout) :: a(:,:)
  integer :: ncol, j0, n, ierr
  ncol = max(1, int(min(int(huge(0), int64)/max(int(size(a,1), int64), 1_int64), &
                         int(size(a,2), int64))))
  j0 = 1
  do while (j0 <= size(a,2))
     n = min(ncol, size(a,2) - j0 + 1)
     call MPI_ALLREDUCE(MPI_IN_PLACE, a(:,j0:j0+n-1), size(a,1)*n, MPI_DOUBLE_PRECISION, MPI_SUM, &
                        MPI_COMM_WORLD, ierr)
     j0 = j0 + n
  enddo
  end subroutine allreduce_sum_columns

  !---------------------------------------------------------------
  !--- compute each cell's emission from the reduced J tally.
  subroutine compute_dustemis(grid)
  use mpi
  use sed_mod,    only : sed_nlam, sed_wave, sed_dwave, sed_edge, sed_sext, sed_albedo
  use jtally_mod, only : jt_sum, jt_abs
  use mathlib,    only : bin_integrals
  implicit none
  type(grid_type), intent(in) :: grid
  real(kind=wp), allocatable :: Jcgs(:), Jsi(:), Jsed(:), lamI_sed(:), lamI_edge(:), lamj(:), jem_sed(:), emis(:)
  real(kind=wp) :: vol, dist2, jnorm, Labs, esum, lam_mean, csum, cell_Teq_true, rhk
  integer :: nl_mc, ic, ipc, il, ierr, ndone, nmine, est, emis_err
  integer(kind=int64) :: n_isolated

  nl_mc = sed_nlam
  ndone = 0
  emis_err = 0
  nmine = (ncell_tot - mpar%p_rank + mpar%nproc - 1)/mpar%nproc
  dist2 = par%distance2cm**2

  if (.not. allocated(cell_Lemit)) allocate(cell_Lemit(ncell_tot))
  if (.not. allocated(cell_lamj_edge)) allocate(cell_lamj_edge(nl_mc+1, ncell_tot))
  if (.not. allocated(cell_cdfw))  allocate(cell_cdfw(nl_mc, ncell_tot))
  if (.not. allocated(cell_Teq))   allocate(cell_Teq(ncell_tot))
  if (.not. allocated(cell_Lcdf))  allocate(cell_Lcdf(ncell_tot))
  cell_Lemit(:)  = 0.0_wp
  cell_lamj_edge(:,:) = 0.0_wp
  cell_cdfw(:,:) = 0.0_wp
  cell_Teq(:)    = 0.0_wp

  allocate(Jcgs(nl_mc), Jsi(nl_mc), Jsed(nl_sed), lamI_sed(nl_sed), &
           lamI_edge(nl_mc+1), lamj(nl_mc+1), jem_sed(nl_sed), emis(nl_mc))

  !--- SEDust integrates a field over its significant continuum, which needs two
  !--- distinct SEDust wavelengths.  A field it sees at one wavelength only is
  !--- absorbed as zero and only counted, so that cell would drop the power it
  !--- absorbed.  Count the cases from here on, the table build included.
  n_isolated = isolated_radiation_support_count

  !--- fast path: build the emission table once from the current (stellar)
  !--- field, then interpolate per cell instead of solving exactly.
  if (par%dust_fast_table .and. .not. table_built) call build_dust_table(grid)

  if (mpar%p_rank == 0) write(*,'(a,i0,a,a)') 'computing dust emission for ~', nmine, ' cells/rank ', &
     merge('(table interp)', '(exact solve) ', par%dust_fast_table)

  !--- distribute cells across MPI ranks (round-robin on the linear index).
  do ic = mpar%p_rank+1, ncell_tot, mpar%nproc
     ndone = ndone + 1
     if (mpar%p_rank == 0 .and. nmine >= 500 .and. mod(ndone, nmine/5) == 0) &
        write(*,'(a,i0,a,i0,a)') '   dust emission: rank0 ', ndone, '/', nmine, ' cells'
     ipc = positive_cell(ic)
     rhk = cell_rhokap(grid, ipc)
     if (rhk <= 0.0_wp) cycle
     if (all(jt_sum(:,ic) <= 0.0_wp)) cycle
     vol = cell_volume(grid, ipc)*cell_images(ic)

     !--- The tally is the orbit total; divide by the orbit volume to recover
     !--- the physical mean intensity in one image (SI units for SEDust).
     !--- jt_sum already carries Lpacket [erg/s], so no E_p factor.
     jnorm = 1.0_wp/(fourpi*vol*dist2)
     do il = 1, nl_mc
        Jcgs(il) = jt_sum(il,ic)*jnorm/sed_dwave(il)        ! erg/s/cm^2/sr/um
     enddo
     Jsi(:) = Jcgs(:)*1.0e3_wp                              ! -> W/m^2/sr/m

     !--- Absorbed power summed over all images [erg/s], which is also their
     !--- total emitted power in radiative equilibrium.
     !--- jt_abs already carries the cross sections at each photon's own
     !--- wavelength, so no bin-averaged cross section enters here.
     Labs = rhk * jt_abs(ic)
     if (Labs <= 0.0_wp) cycle

     !--- SEDust emission spectrum (shape): resample J onto the SEDust grid,
     !--- then either interpolate the table at this cell's intensity scaling U
     !--- (fast) or solve exactly.  Resample lamI back onto the MoCafe grid.
     call mean_intensity_on_sed_grid(Jsi, Jsed)

     !--- the table branch has no true Teq; -1 selects the colour-temperature
     !--- diagnostic below (previously left uninitialized in that branch).
     cell_Teq_true = -1.0_wp
     if (par%dust_fast_table .and. table_built) then
        block
          real(kind=wp) :: Ucell
          Ucell = radiation_absorption(lam_sed, cabs_sed, Jsed)/max(absorbed_ref, tinest)
          call dust_emission_interp(emtab, max(Ucell, tinest), lamI_sed, status=est)
          if (est /= 0) emis_err = est
        end block
     else if (par%dust_single_teq) then
        !--- fast equilibrium-only path (SEDust single mixture Teq): more
        !--- accurate than the B&W mixture-mean and gives the true Teq, but no
        !--- stochastic-heating / PAH features.
        block
          real(kind=wp) :: Teq
          call dust_emission_single_teq(dmodel, Jsed, lamI_sed, Teq)
          cell_Teq_true = Teq
        end block
     else
        call dust_emission(dmodel, Jsed, lamI_sed, status=est)
        if (est /= 0) emis_err = est
        cell_Teq_true = -1.0_wp
     endif
     !--- the emissivity is read at the bin EDGES, so the spectrum stays a
     !--- piecewise-linear function of wavelength (see cell_lamj_edge).
     !--- energy of each bin: integrate the SEDust-resolution spectrum over it.
     !--- Reading the spectrum once at the bin center and multiplying by the bin
     !--- width is a midpoint rule; integrating the resolved spectrum instead
     !--- carries whatever structure (PAH features, the Wien flank) lies inside.
     do il = 1, nl_sed
        jem_sed(il) = max(lamI_sed(il), 0.0_wp)/lam_sed(il)     ! j_lambda
     enddo
     call bin_integrals(lam_sed, jem_sed, sed_edge, emis)

     !--- shape inside each bin, for placing the photon wavelength: lambda*j at
     !--- the bin edges, read as a power law across the bin.  Only the ratio of
     !--- the two ends enters the draw, so this never disturbs the bin energies.
     call resample_from_sed(lam_sed, lamI_sed, sed_edge, lamI_edge)
     do il = 1, nl_mc+1
        lamj(il) = max(lamI_edge(il), 0.0_wp)                   ! lambda*j_lambda
     enddo
     esum = sum(emis)
     if (esum <= 0.0_wp) cycle


     cell_Lemit(ic)       = Labs
     cell_cdfw(:,ic)      = emis(:)/esum
     cell_lamj_edge(:,ic) = lamj(:)
     if (cell_Teq_true > 0.0_wp) then
        !--- true equilibrium temperature from the single-Teq solver.
        cell_Teq(ic) = cell_Teq_true
     else
        !--- diagnostic "colour temperature": energy-weighted mean wavelength -> Wien.
        lam_mean     = sum(sed_wave(:)*emis(:))/esum
        cell_Teq(ic) = 2897.77_wp/max(lam_mean, 1.0e-30_wp)   ! Wien [K], lam in um
     endif
  enddo

  !--- a per-cell SEDust solve reports a misconfigured model through status
  !--- instead of stopping itself; the failure is the same on every rank, so
  !--- reduce it and stop together (this collective is reached by all ranks).
  call MPI_ALLREDUCE(MPI_IN_PLACE, emis_err, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, ierr)
  if (emis_err /= 0) then
     if (mpar%p_rank == 0) write(*,'(a,i0,a)') &
        'ERROR: SEDust dust_emission failed (status=', emis_err, ').'
     call MPI_FINALIZE(ierr);  stop 1
  endif
  n_isolated = isolated_radiation_support_count - n_isolated
  call MPI_ALLREDUCE(MPI_IN_PLACE, n_isolated, 1, MPI_INTEGER8, MPI_SUM, MPI_COMM_WORLD, ierr)
  if (n_isolated > 0) then
     if (mpar%p_rank == 0) write(*,'(a,i0,a/a)') &
        'ERROR: SEDust saw ', n_isolated, ' radiation field(s) at a single SEDust wavelength and absorbed nothing,', &
        '       so those cells would not reemit their absorbed power.  Widen the wavelength bins (par%nlambda).'
     call MPI_FINALIZE(ierr);  stop 1
  endif

  !--- combine partial results of each cell across ranks.
  call MPI_ALLREDUCE(MPI_IN_PLACE, cell_Lemit, ncell_tot,       MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
  call allreduce_sum_columns(cell_lamj_edge)
  call allreduce_sum_columns(cell_cdfw)
  call MPI_ALLREDUCE(MPI_IN_PLACE, cell_Teq,   ncell_tot,       MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
  Labs_total = sum(cell_Lemit)

  !--- build sampling tables for dust-emission photons (Lucy iteration):
  !--- cell selection CDF (prob. proportional to cell_Lemit) and
  !--- each cell's wavelength CDF (from the bin integrals of cell_lamj_edge).  Identical on every rank (inputs are
  !--- ALLREDUCEd), so all ranks sample from the same distributions.
  csum = 0.0_wp
  do ic = 1, ncell_tot
     csum         = csum + cell_Lemit(ic)
     cell_Lcdf(ic) = csum
  enddo
  if (csum > 0.0_wp) then
     cell_Lcdf(:) = cell_Lcdf(:)/csum
     dustemis_ready = .true.
  else
     dustemis_ready = .false.
  endif
  do ic = 1, ncell_tot
     if (cell_Lemit(ic) > 0.0_wp) then
        esum = 0.0_wp
        do il = 1, nl_mc
           esum = esum + cell_cdfw(il,ic)
           cell_cdfw(il,ic) = esum
        enddo
     endif
  enddo

  if (mpar%p_rank == 0) then
     !--- Labs_total = SUM over cells of absorbed=emitted power.  With dust
     !--- self-absorption it counts each re-absorption, so it can exceed the
     !--- stellar luminosity; the EMERGENT dust luminosity (write_dustemis)
     !--- stays <= stellar (energy conservation).
     write(*,'(a,es14.6)') 'total cell emission (absorbed) L : ', Labs_total
     write(*,'(a,es14.6)') 'input stellar luminosity         : ', par%luminosity
     write(*,'(a,f10.5)')  'L_emit/L_star (>1 w/ self-abs)   : ', Labs_total/par%luminosity
  endif

  deallocate(Jcgs, Jsi, Jsed, lamI_sed, lamI_edge, lamj, jem_sed, emis)
  end subroutine compute_dustemis

  !---------------------------------------------------------------
  !--- build the emission table (fast path): reference field shape J_ref =
  !--- the mean physical J over illuminated cells, and a log-spaced intensity
  !--- grid U bracketing the heating range of each cell.  All ranks build the same
  !--- table (identical inputs) so interpolation of each cell is purely local.
  subroutine build_dust_table(grid)
  use mpi
  use sed_mod,    only : sed_nlam, sed_wave, sed_dwave
  use jtally_mod, only : jt_sum, jt_abs
  implicit none
  type(grid_type), intent(in) :: grid
  real(kind=wp), allocatable :: Jsi(:), Jsed(:), Jref_sed(:), Jsum(:), Ugrid(:)
  real(kind=wp) :: jnorm, dist2, Ucell, Umin, Umax, dlnU
  integer :: nl_mc, ic, ipc, il, ierr, ncnt, iu, st, ip, ia

  nl_mc = sed_nlam
  dist2 = par%distance2cm**2
  allocate(Jsi(nl_mc), Jsed(nl_sed), Jref_sed(nl_sed), Jsum(nl_sed))

  !--- C_abs of the whole grain model: the sum over its populations and sizes.
  allocate(cabs_sed(nl_sed))
  cabs_sed(:) = 0.0_wp
  do ip = 1, size(dmodel%pops)
     do ia = 1, size(dmodel%pops(ip)%dn)
        cabs_sed(:) = cabs_sed(:) + dmodel%pops(ip)%dn(ia)*dmodel%pops(ip)%Cabs(:,ia)
     enddo
  enddo

  !--- pass 1: accumulate the mean physical field shape on the SEDust grid.
  Jsum(:) = 0.0_wp;  ncnt = 0
  do ic = mpar%p_rank+1, ncell_tot, mpar%nproc
     ipc = positive_cell(ic)
     if (cell_rhokap(grid,ipc) <= 0.0_wp) cycle
     if (all(jt_sum(:,ic) <= 0.0_wp)) cycle
     jnorm = 1.0e3_wp/(fourpi*cell_volume(grid,ipc)*cell_images(ic)*dist2)   ! -> SI (incl. cgs->SI 1e3)
     do il = 1, nl_mc
        Jsi(il) = jt_sum(il,ic)*jnorm/sed_dwave(il)
     enddo
     call mean_intensity_on_sed_grid(Jsi, Jsed)
     Jsum(:) = Jsum(:) + Jsed(:)*cell_images(ic)
     ncnt = ncnt + cell_images(ic)
  enddo
  call MPI_ALLREDUCE(MPI_IN_PLACE, Jsum, nl_sed, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
  call MPI_ALLREDUCE(MPI_IN_PLACE, ncnt, 1,      MPI_INTEGER,          MPI_SUM, MPI_COMM_WORLD, ierr)
  if (ncnt == 0) then
     deallocate(Jsi, Jsed, Jref_sed, Jsum);  return
  endif
  Jref_sed(:)  = Jsum(:)/dble(ncnt)
  absorbed_ref = radiation_absorption(lam_sed, cabs_sed, Jref_sed)

  !--- pass 2: intensity scaling U of each cell, the ratio of the absorbed powers.
  Umin = hugest;  Umax = tinest
  do ic = mpar%p_rank+1, ncell_tot, mpar%nproc
     ipc = positive_cell(ic)
     if (cell_rhokap(grid,ipc) <= 0.0_wp) cycle
     if (all(jt_sum(:,ic) <= 0.0_wp)) cycle
     jnorm = 1.0e3_wp/(fourpi*cell_volume(grid,ipc)*cell_images(ic)*dist2)
     do il = 1, nl_mc
        Jsi(il) = jt_sum(il,ic)*jnorm/sed_dwave(il)
     enddo
     call mean_intensity_on_sed_grid(Jsi, Jsed)
     Ucell = radiation_absorption(lam_sed, cabs_sed, Jsed)/max(absorbed_ref, tinest)
     if (Ucell > 0.0_wp) then
        Umin = min(Umin, Ucell);  Umax = max(Umax, Ucell)
     endif
  enddo
  call MPI_ALLREDUCE(MPI_IN_PLACE, Umin, 1, MPI_DOUBLE_PRECISION, MPI_MIN, MPI_COMM_WORLD, ierr)
  call MPI_ALLREDUCE(MPI_IN_PLACE, Umax, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, ierr)
  if (.not. (Umax > Umin)) then
     Umin = 0.5_wp;  Umax = 2.0_wp
  endif

  !--- log-spaced U grid, padded 1.5x each side so all cells interpolate.
  allocate(Ugrid(par%dust_nU))
  Umin = Umin/1.5_wp;  Umax = Umax*1.5_wp
  dlnU = log(Umax/Umin)/dble(par%dust_nU-1)
  do iu = 1, par%dust_nU
     Ugrid(iu) = Umin*exp(dble(iu-1)*dlnU)
  enddo

  call dust_build_table(dmodel, Jref_sed, Ugrid, emtab, status=st)
  if (st /= 0) then
     if (mpar%p_rank == 0) write(*,'(a,i0,a)') &
        'ERROR: SEDust dust_build_table failed (status=', st, ').'
     call MPI_FINALIZE(ierr);  stop 1
  endif
  table_built = .true.
  if (mpar%p_rank == 0) then
     write(*,'(a,i0,a,2es11.3)') 'dust emission table built: NU=', par%dust_nU, '  U range ', Umin, Umax
  endif
  deallocate(Jsi, Jsed, Jref_sed, Jsum, Ugrid)
  end subroutine build_dust_table

  !---------------------------------------------------------------
  !--- generate a dust-emission photon (Lucy iteration): pick an emitting cell
  !--- with probability proportional to its luminosity, a uniform position in
  !--- the cell, an isotropic direction, and a wavelength from the cell's
  !--- emission spectrum.  Sets photon%Lpacket so the pass injects L_dust_total.
  subroutine gen_dust_photon(grid, photon, Lpacket)
  use random,  only : rand_number
  use sed_mod, only : sed_edge, sed_sext_at, sed_albedo_at, sed_hgg_at
  use spectrum_sampler_mod, only : sample_power_law_bin
  implicit none
  type(grid_type),   intent(in)  :: grid
  type(photon_type), intent(out) :: photon
  real(kind=wp),     intent(in)  :: Lpacket
  real(kind=wp) :: u, ulo, ubin, cost, sint, phi
  integer :: ic, lo, hi, mid, il

  !--- select cell by binary search on the (normalized) cumulative luminosity.
  u = rand_number()
  lo = 1;  hi = ncell_tot
  do while (lo < hi)
     mid = (lo+hi)/2
     if (u <= cell_Lcdf(mid)) then
        hi = mid
     else
        lo = mid+1
     endif
  enddo
  ic = lo

  !--- uniform position within the cell (sets photon cell/leaf index).
  call cell_random_position(grid, image_cell(ic), photon)

  !--- wavelength from the cell emission CDF (binary search).
  u = rand_number()
  lo = 1;  hi = size(cell_cdfw,1)
  do while (lo < hi)
     mid = (lo+hi)/2
     if (u <= cell_cdfw(mid,ic)) then
        hi = mid
     else
        lo = mid+1
     endif
  enddo
  il = lo
  !--- continuous wavelength inside the bin: the leftover of the uniform that
  !--- selected the bin is itself uniform there, so no extra draw is needed and
  !--- a stratified quasi-random coordinate stays stratified.
  ulo = 0.0_wp
  if (il > 1) ulo = cell_cdfw(il-1,ic)
  ubin = 0.0_wp
  if (cell_cdfw(il,ic) > ulo) ubin = (u - ulo)/(cell_cdfw(il,ic) - ulo)
  photon%lambda = sample_power_law_bin(sed_edge(il), sed_edge(il+1), &
                                       cell_lamj_edge(il,ic), cell_lamj_edge(il+1,ic), ubin)
  photon%il     = il
  photon%s_ext  = sed_sext_at(photon%lambda)
  photon%albedo = sed_albedo_at(photon%lambda)
  photon%hgg    = sed_hgg_at(photon%lambda)

  !--- isotropic emission direction.
  cost = 2.0_wp*rand_number() - 1.0_wp
  sint = sqrt(1.0_wp - cost*cost)
  phi  = twopi*rand_number()
  photon%kx = sint*cos(phi)
  photon%ky = sint*sin(phi)
  photon%kz = cost

  photon%nscatt  = 0
  photon%inside  = .true.
  photon%wgt     = 1.0_wp
  photon%Lpacket = Lpacket
  end subroutine gen_dust_photon

  !---------------------------------------------------------------
  !--- quasi-random variant of gen_dust_photon.  Every rand_number() of the
  !--- original is replaced, one for one, by a supplied uniform taken from the
  !--- dust-emission scramble stream (QMC_STREAM_DUSTEMIS) of the Sobol net;
  !--- the sampled distributions are unchanged.  The launch uses only monotone
  !--- CDFs with a binary search (no alias table), so a low-discrepancy point
  !--- maps monotonically onto the cell and wavelength axes.
  !---
  !--- Dimension layout (independent of the stellar layout):
  !---   ud(1)     emitting cell        (cell_Lcdf)
  !---   ud(2:4)   position inside the cell
  !---   ud(5)     wavelength           (cell_cdfw)
  !---   ud(6)     direction cosine,  ud(7) direction azimuth
  !---
  !--- The scramble keys are fixed once at setup, so every Lucy iteration reuses
  !--- the same Sobol point for a given packet index: common random numbers
  !--- across the Lucy iterations, which suppresses the iteration-to-iteration
  !--- sampling jitter in the convergence history.
  subroutine gen_dust_photon_qmc(grid, photon, Lpacket, ud)
  use sed_mod, only : sed_edge, sed_sext_at, sed_albedo_at, sed_hgg_at
  use spectrum_sampler_mod, only : sample_power_law_bin
  implicit none
  type(grid_type),   intent(in)  :: grid
  type(photon_type), intent(out) :: photon
  real(kind=wp),     intent(in)  :: Lpacket
  real(kind=wp),     intent(in)  :: ud(:)
  real(kind=wp) :: u, ulo, ubin, cost, sint, phi
  integer :: ic, lo, hi, mid, il

  !--- select cell by binary search on the (normalized) cumulative luminosity.
  u = ud(1)
  lo = 1;  hi = ncell_tot
  do while (lo < hi)
     mid = (lo+hi)/2
     if (u <= cell_Lcdf(mid)) then
        hi = mid
     else
        lo = mid+1
     endif
  enddo
  ic = lo

  !--- uniform position within the cell (sets photon cell/leaf index).
  call cell_random_position_u(grid, image_cell(ic), photon, ud(2), ud(3), ud(4))

  !--- wavelength from the cell emission CDF (binary search).
  u = ud(5)
  lo = 1;  hi = size(cell_cdfw,1)
  do while (lo < hi)
     mid = (lo+hi)/2
     if (u <= cell_cdfw(mid,ic)) then
        hi = mid
     else
        lo = mid+1
     endif
  enddo
  il = lo
  !--- continuous wavelength inside the bin: the leftover of the uniform that
  !--- selected the bin is itself uniform there, so no extra draw is needed and
  !--- a stratified quasi-random coordinate stays stratified.
  ulo = 0.0_wp
  if (il > 1) ulo = cell_cdfw(il-1,ic)
  ubin = 0.0_wp
  if (cell_cdfw(il,ic) > ulo) ubin = (u - ulo)/(cell_cdfw(il,ic) - ulo)
  photon%lambda = sample_power_law_bin(sed_edge(il), sed_edge(il+1), &
                                       cell_lamj_edge(il,ic), cell_lamj_edge(il+1,ic), ubin)
  photon%il     = il
  photon%s_ext  = sed_sext_at(photon%lambda)
  photon%albedo = sed_albedo_at(photon%lambda)
  photon%hgg    = sed_hgg_at(photon%lambda)

  !--- isotropic emission direction.
  cost = 2.0_wp*ud(6) - 1.0_wp
  sint = sqrt(1.0_wp - cost*cost)
  phi  = twopi*ud(7)
  photon%kx = sint*cos(phi)
  photon%ky = sint*sin(phi)
  photon%kz = cost

  photon%nscatt  = 0
  photon%inside  = .true.
  photon%wgt     = 1.0_wp
  photon%Lpacket = Lpacket
  end subroutine gen_dust_photon_qmc

  !---------------------------------------------------------------
  !--- emergent dust thermal SED: raytrace each emitting cell to each
  !--- observer, attenuate at each wavelength, accumulate a
  !--- 1-D emergent SED and a 3-D (x,y,lambda) image.  Also writes the
  !--- intrinsic (unattenuated) SED and the T/L maps of each cell.
  subroutine write_dustemis(grid)
  use mpi
  use sed_mod,    only : sed_nlam, sed_wave, sed_dwave, sed_sext
  use iofile_mod
  use cellinfo_mod, only: write_grid_units, write_leaf_sizes, cell_of_row, nrow_leaf_output
  use utility,    only : get_base_name
  implicit none
  type(grid_type), intent(in) :: grid
  type(io_file_type) :: file
  character(len=:), allocatable :: filename
  type(photon_type)  :: p
  real(kind=wp), allocatable :: sed_emergent(:,:), sed_intrinsic(:)
  real(kind=wp), allocatable :: dust_image(:,:,:)     ! (nxim,nyim,nl) surface brightness, observer 1
  real(kind=wp), allocatable :: Tcube(:,:,:), Lcube(:,:,:), Tleaf(:), Lleaf(:), leafxyz(:,:)
  real(kind=wp) :: tau, r2, atten, wcell, vdet(3), r, cx, cy, cz, upt(3)
  integer :: nl_mc, ic, ipc, q(3), i, j, k, il, kobs, ierr, status, ix, iy, npt, jp, nrow
  logical :: is_leaf, is_clump

  nl_mc = sed_nlam
  allocate(sed_emergent(nl_mc, par%nobs), sed_intrinsic(nl_mc))
  allocate(dust_image(par%nxim, par%nyim, nl_mc))
  sed_emergent(:,:)   = 0.0_wp
  sed_intrinsic(:)    = 0.0_wp
  dust_image(:,:,:)   = 0.0_wp

  !--- intrinsic (whole-grid) dust SED: sum of cell emission, no attenuation.
  do ic = 1, ncell_tot
     if (cell_Lemit(ic) > 0.0_wp) sed_intrinsic(:) = sed_intrinsic(:) + cell_Lemit(ic)*cell_bin_fraction_all(ic)
  enddo

  !--- emergent SED and a pixel-resolved dust-emission image: attenuate the
  !--- isotropic emission of each cell to each observer (deterministic, no MC
  !--- noise; IR scattering is neglected here).  Cells are distributed across
  !--- ranks; the rays are traced at the reference wavelength and tau is
  !--- scaled in each bin by s_ext.  The image (observer 1) is a physical
  !--- surface brightness [erg/s/cm^2/sr per bin].
  !---   Cartesian and AMR media: one ray from the cell center.
  !---   Clump medium: the emission of clump i is carried by npt =
  !---   par%clump_sed_points points uniform in its volume (the first npt
  !---   points of a 3-D Owen-scrambled Sobol net keyed by the clump index and
  !---   par%iseed, mapped by cell_random_position_u), each with L_i/npt, traced
  !---   from its own position with the full path (its own clump chord, then
  !---   the foreground) and binned into its own pixel at its own distance.  A
  !---   clump is not small against its depth or its projected size, so one
  !---   center ray would misplace both its self-absorption (exp(-tau) against
  !---   the escape factor of the sphere) and a partial occultation.
  is_clump = trim(par%grid_type) == 'clump'
  npt = 1
  if (is_clump) npt = par%clump_sed_points
  do ipc = mpar%p_rank+1, ncell_total(grid), mpar%nproc
     ic = stored_cell(ipc)
     if (cell_Lemit(ic) <= 0.0_wp) cycle
     do jp = 1, npt
        if (is_clump) then
           call qmc_uniforms_keyed(int(jp-1, int64), clump_point_key(ipc), upt)
           call cell_random_position_u(grid, ipc, p, upt(1), upt(2), upt(3))
        else
           call cell_center_photon(grid, ipc, p)
        endif
        do kobs = 1, par%nobs
           p%kx = observer(kobs)%x - p%x
           p%ky = observer(kobs)%y - p%y
           p%kz = observer(kobs)%z - p%z
           r2   = p%kx**2 + p%ky**2 + p%kz**2
           r    = sqrt(r2)
           p%kx = p%kx/r;  p%ky = p%ky/r;  p%kz = p%kz/r
           call raytrace_to_edge(p, grid, tau)
           wcell = cell_Lemit(ic)/(real(npt, wp)*cell_images(ic)*fourpi*r2*par%distance2cm**2)
           do il = 1, nl_mc
              atten = exp(-sed_sext(il)*tau)
              sed_emergent(il,kobs) = sed_emergent(il,kobs) + wcell*cell_bin_fraction(il,ic)*atten
           enddo
           !--- pixel-resolved image for observer 1 only.
           if (kobs == 1) then
              vdet(1) = observer(1)%rmatrix(1,1)*p%kx + observer(1)%rmatrix(1,2)*p%ky + observer(1)%rmatrix(1,3)*p%kz
              vdet(2) = observer(1)%rmatrix(2,1)*p%kx + observer(1)%rmatrix(2,2)*p%ky + observer(1)%rmatrix(2,3)*p%kz
              vdet(3) = observer(1)%rmatrix(3,1)*p%kx + observer(1)%rmatrix(3,2)*p%ky + observer(1)%rmatrix(3,3)*p%kz
              ix = floor(atan2(-vdet(1),vdet(3))*rad2deg/observer(1)%dxim+observer(1)%nxim/2.0_wp) + 1
              iy = floor(atan2(-vdet(2),vdet(3))*rad2deg/observer(1)%dyim+observer(1)%nyim/2.0_wp) + 1
              if (ix >= 1 .and. ix <= observer(1)%nxim .and. iy >= 1 .and. iy <= observer(1)%nyim) then
                 do il = 1, nl_mc
                    dust_image(ix,iy,il) = dust_image(ix,iy,il) + &
                       wcell*cell_bin_fraction(il,ic)*exp(-sed_sext(il)*tau)/observer(1)%steradian_pix
                 enddo
              endif
           endif
        enddo
     enddo
  enddo
  call MPI_ALLREDUCE(MPI_IN_PLACE, sed_emergent, nl_mc*par%nobs, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
  do il = 1, nl_mc
     call MPI_ALLREDUCE(MPI_IN_PLACE, dust_image(:,:,il), par%nxim*par%nyim, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
  enddo

  if (mpar%p_rank /= 0) then
     deallocate(sed_emergent, sed_intrinsic, dust_image)
     return
  endif

  status = 0
  filename = trim(get_base_name(par%out_file))//'_dustsed'//trim(io_file_extension(par%file_format))
  status = 0
  call io_open_new(file, trim(filename), status)
  if (status /= 0) error stop 'Cannot create output file '//trim(filename)
  call io_append_image(file, sed_emergent, status, bitpix=-64)
  call io_put_keyword(file,'EXTNAME','SED_emergent','emergent dust SED L_lam-like (nlam,nobs)',status)
  call io_put_keyword(file,'SED_UNIT','luminosity/(4pi dist_cm^2)/bin','emergent SED unit',status)
  call io_put_keyword(file,'TOT_LUM', par%luminosity, 'input stellar luminosity',status)
  call io_put_keyword(file,'L_ABS',   Labs_total,     'total absorbed = emitted L',status)
  call io_put_keyword(file,'DIST_CM', par%distance2cm,'distance unit (cm)',status)
  call io_put_keyword(file,'SED_PTS', npt, 'rays of each cell (clump: volume points)',status)
  call io_append_image(file, sed_intrinsic, status, bitpix=-64)
  call io_put_keyword(file,'EXTNAME','SED_intrinsic','intrinsic (unattenuated) dust SED [erg/s per bin]',status)
  call io_append_image(file, sed_wave, status, bitpix=-64)
  call io_put_keyword(file,'EXTNAME','Wavelength','bin centers [um]',status)
  call io_append_image(file, sed_dwave, status, bitpix=-64)
  call io_put_keyword(file,'EXTNAME','Dwavelength','bin widths [um]',status)
  !--- T and L maps of each cell: Cartesian cube (nx,ny,nz), or arrays over
  !--- the leaves (AMR, in the order of the leaf file; the leaves that fill
  !--- its holes are not written) or the clumps.
  is_leaf = trim(par%grid_type) == 'amr' .or. is_clump
  if (is_leaf) then
     nrow = nrow_leaf_output()
     allocate(Tleaf(nrow), Lleaf(nrow), leafxyz(nrow,3))
     do ipc = 1, nrow
        ic = cell_of_row(ipc)
        Tleaf(ipc) = cell_Teq(ic)
        Lleaf(ipc) = cell_Lemit(ic)
        call cell_center(grid, ic, cx, cy, cz)
        leafxyz(ipc,:) = [cx, cy, cz]
     enddo
     call io_append_image(file, Tleaf, status, bitpix=-64)
     call io_put_keyword(file,'EXTNAME','Tdust','dust temperature of each leaf or clump [K]',status)
     call write_grid_units(file,status)
     call io_append_image(file, Lleaf, status, bitpix=-64)
     call io_put_keyword(file,'EXTNAME','Ldust','emitted luminosity of each leaf or clump [erg/s]',status)
     call io_append_image(file, leafxyz, status, bitpix=-64)
     call io_put_keyword(file,'EXTNAME','LeafXYZ','leaf or clump center x,y,z (code units)',status)
     call write_leaf_sizes(file,status)
  else
     q = [grid%nx,grid%ny,grid%nz]
     if (any(reflected_axis)) q = input_shape
     allocate(Tcube(q(1),q(2),q(3)), Lcube(q(1),q(2),q(3)))
     do ic = 1, ncell_tot
        if (any(reflected_axis)) then
           q = stored_ijk(ic)
           i=q(1); j=q(2); k=q(3)
        else
           call car_ijk(grid, ic, i, j, k)
        endif
        Tcube(i,j,k) = cell_Teq(ic);  Lcube(i,j,k) = cell_Lemit(ic)/cell_images(ic)
     enddo
     call io_append_image(file, Tcube, status, bitpix=-64)
     call io_put_keyword(file,'EXTNAME','Tdust','dust temperature of each cell [K]',status)
     call write_grid_units(file,status)
     call io_append_image(file, Lcube, status, bitpix=-64)
     call io_put_keyword(file,'EXTNAME','Ldust','emitted luminosity of each cell [erg/s]',status)
  endif
  !--- pixel-resolved emergent dust-emission image (observer 1), surface
  !--- brightness [erg/s/cm^2/sr per bin]: dust emission in the observer image.
  call io_append_image(file, dust_image, status, bitpix=-64)
  call io_put_keyword(file,'EXTNAME','DustEmis_image','emergent dust emission SB (x,y,lambda), observer 1',status)
  call io_put_keyword(file,'SB_UNIT','erg/s/cm^2/sr/bin','surface-brightness unit',status)
  call io_close(file, status)
  write(*,'(2a)') 'dust SED written to: ', trim(filename)

  !--- energy-conservation report: the emergent bolometric dust luminosity
  !--- (4 pi dist_cm^2 * integral of the emergent SED over the sky, estimated
  !--- from observer 1 as isotropic) should approach the stellar energy
  !--- absorbed in the FIRST generation.  Print the intrinsic and emergent
  !--- bolometric sums for a quick check.
  write(*,'(a,es14.6)') 'intrinsic dust L (sum cells)   : ', sum(sed_intrinsic)
  write(*,'(a,es14.6)') 'emergent dust L (4pi d^2 * SED): ', &
     fourpi*(par%distance*par%distance2cm)**2*sum(sed_emergent(:,1))

  deallocate(sed_emergent, sed_intrinsic, dust_image)
  if (allocated(Tcube)) deallocate(Tcube, Lcube)
  if (allocated(Tleaf)) deallocate(Tleaf, Lleaf, leafxyz)
  end subroutine write_dustemis

  !---------------------------------------------------------------
  !--- Owen key of the emergent-SED point set of clump ic: a 32-bit mix of the
  !--- clump index and par%iseed, so the sets differ between clumps and
  !--- between seeds and are reproducible.
  pure integer(kind=int64) function clump_point_key(ic) result(key)
  integer, intent(in) :: ic
  integer(kind=int64), parameter :: MASK32 = int(z'FFFFFFFF', int64)
  key = iand(ieor(int(ic, int64)*2654435761_int64, &
                  int(par%iseed, int64)*40503_int64 + 2246822519_int64), MASK32)
  end function clump_point_key

  !---------------------------------------------------------------
  !--- Mean intensity on the SEDust wavelength grid, carrying the band energies
  !--- the transport actually deposited.
  !---
  !--- The tally knows J only as a bin average: Jmc(il) is the mean over its bin,
  !--- and Jmc(il)*dlam(il) is the energy the photons put there.  Reading that
  !--- average as a point value at the bin center and interpolating -- which is
  !--- what a plain resample does -- leaves each bin carrying a different energy
  !--- than the transport deposited.  So the interpolated shape is kept, and each
  !--- bin is rescaled to its own tallied energy.
  !---
  !--- A bin the photons never reached is left empty rather than filled in from
  !--- its neighbours: interpolating would put radiation at a wavelength the
  !--- transport says carries none.  The two reasons a bin can be empty are not
  !--- distinguishable here -- radiation genuinely absent, or present but never
  !--- sampled -- so a bin left empty by shot noise loses its heating, which
  !--- cools the cell.  This bites where the photon statistics are thin: deep in
  !--- optically thick regions, far from the sources, or at a low photon count,
  !--- and worst in the ultraviolet, which both empties first and drives the
  !--- stochastic heating.  The remedy there is more photons, not interpolation.
  subroutine mean_intensity_on_sed_grid(Jmc, Jout)
  use sed_mod, only : sed_nlam, sed_wave, sed_dwave, sed_edge
  use mathlib, only : bin_integrals
  implicit none
  real(kind=wp), intent(in)  :: Jmc(:)      ! (nl_mc) bin-averaged J on the MoCafe grid
  real(kind=wp), intent(out) :: Jout(:)     ! (nl_sed) J on the SEDust grid
  real(kind=wp) :: jb(sed_nlam), want, scale
  integer :: il, j

  call resample_to_sed(sed_wave, Jmc, lam_sed, Jout)
  call bin_integrals(lam_sed, Jout, sed_edge, jb)

  do il = 1, sed_nlam
     want = Jmc(il)*sed_dwave(il)
     if (want <= 0.0_wp) then
        scale = 0.0_wp
     else if (jb(il) > 0.0_wp) then
        scale = want/jb(il)
     else
        scale = -1.0_wp                     ! interpolant empty: fill the bin flat
     endif
     do j = 1, nl_sed
        if (lam_sed(j) < sed_edge(il))   cycle
        if (lam_sed(j) > sed_edge(il+1)) cycle
        if (scale >= 0.0_wp) then
           Jout(j) = Jout(j)*scale
        else
           Jout(j) = Jmc(il)
        endif
     enddo
  enddo
  !--- outside the transfer grid the tally says nothing, so neither does J.
  do j = 1, nl_sed
     if (lam_sed(j) < sed_edge(1) .or. lam_sed(j) > sed_edge(sed_nlam+1)) Jout(j) = 0.0_wp
  enddo
  end subroutine mean_intensity_on_sed_grid

  !--- log-log resample of y(xin) onto xout (both ascending), clamped.
  subroutine resample_to_sed(xin, yin, xout, yout)
  implicit none
  real(kind=wp), intent(in)  :: xin(:), yin(:), xout(:)
  real(kind=wp), intent(out) :: yout(:)
  call loglog_interp(xin, yin, xout, yout)
  end subroutine resample_to_sed

  subroutine resample_from_sed(xin, yin, xout, yout)
  implicit none
  real(kind=wp), intent(in)  :: xin(:), yin(:), xout(:)
  real(kind=wp), intent(out) :: yout(:)
  call loglog_interp(xin, yin, xout, yout)
  end subroutine resample_from_sed

  subroutine loglog_interp(x, y, xnew, ynew)
  implicit none
  real(kind=wp), intent(in)  :: x(:), y(:), xnew(:)
  real(kind=wp), intent(out) :: ynew(:)
  integer :: n, m, i, iq
  real(kind=wp) :: lx, t, ly
  n = size(x);  m = size(xnew)
  do iq = 1, m
     lx = log(xnew(iq))
     if (xnew(iq) <= x(1)) then
        ynew(iq) = max(y(1), 0.0_wp)
     else if (xnew(iq) >= x(n)) then
        ynew(iq) = max(y(n), 0.0_wp)
     else
        do i = 2, n
           if (xnew(iq) <= x(i)) exit
        enddo
        t = (lx - log(x(i-1)))/(log(x(i)) - log(x(i-1)))
        if (y(i-1) > 0.0_wp .and. y(i) > 0.0_wp) then
           ly = log(y(i-1)) + t*(log(y(i)) - log(y(i-1)))
           ynew(iq) = exp(ly)
        else
           ynew(iq) = max((1.0_wp-t)*y(i-1) + t*y(i), 0.0_wp)
        endif
     endif
  enddo
  end subroutine loglog_interp

  !---------------------------------------------------------------
  !--- energy fraction of wavelength bin il in cell ic: the exact integral of
  !--- the cell's piecewise-linear emissivity over that bin.
  pure function cell_bin_fraction(il, ic) result(f)
  implicit none
  integer, intent(in) :: il, ic
  real(kind=wp) :: f
  f = cell_cdfw(il,ic)
  if (il > 1) f = f - cell_cdfw(il-1,ic)
  end function cell_bin_fraction

  !--- the same for every bin of a cell.
  pure function cell_bin_fraction_all(ic) result(f)
  use sed_mod, only : sed_nlam
  implicit none
  integer, intent(in) :: ic
  real(kind=wp) :: f(sed_nlam)
  f(1) = cell_cdfw(1,ic)
  f(2:sed_nlam) = cell_cdfw(2:sed_nlam,ic) - cell_cdfw(1:sed_nlam-1,ic)
  end function cell_bin_fraction_all

end module dustemis_mod
