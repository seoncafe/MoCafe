module bw_mod
!--- Bjorkman & Wood (2001, ApJ 554, 615) immediate-reemission dust emission
!--- (MoCafe v2.00, Stage 4).  Approximate, equilibrium, large-grain (mixture
!--- mean-opacity) treatment with NO global iteration: a photon packet keeps a
!--- fixed energy and random-walks through scatter and absorb+immediate-reemit
!--- events until it escapes.  Each absorption raises the local dust
!--- temperature (from the running absorbed energy) and the packet is re-emitted
!--- with a wavelength drawn from the temperature-correction spectrum
!--- (proportional to kappa_abs * dB_lambda/dT), so the time-averaged emitted
!--- spectrum equals kappa_abs*B_lambda(T_final) without iterating.
!---
!--- Uses the size-integrated mixture absorption opacity kappa_abs(lambda) =
!--- C_ext*(1-albedo) from the SED extinction table (par%kext_file); PAH /
!--- stochastic-heating features are NOT captured (that is Mode 1, Lucy+SEDust).
!---
!--- Optional thermal modified random walk (par%use_mrw; Min et al. 2009, A&A
!--- 497, 155; Robitaille 2010, A&A 520, A70 and 2015, A&A 576, C1): in a cell
!--- that is optically thick at essentially every wavelength carrying the
!--- temperature-correction spectrum, many absorb/reemit/scatter events are
!--- replaced by one diffusion step to the surface of the inscribed sphere.
!--- A BW packet reemitted with p(nu) ~ kappa_nu dB_nu/dT keeps nu through
!--- coherent scatterings and travels 1/(rho kappa_nu) before the next
!--- absorption, so its spectral path occupancy is w(nu) ~ dB_nu/dT.  The
!--- diffusion coefficient D = 1/(3 rho <1/chi_tr>_w^-1) and the heating rate
!--- rho <kappa_abs>_w both use this one weight, with the transport extinction
!--- chi_tr = kappa + (1-g) sigma (diffusion-limit similarity relation).  The
!--- packet keeps its energy (BW energy conservation) and leaves with a
!--- wavelength drawn from dB_lambda/dT at the updated temperature (Robitaille
!--- 2010, Sect. 3).  The path to the first crossing of the sphere is the
!--- diffusion first-passage path plus R E[mu]: for a packet-preserving walk
!--- with transport extinction chi_tr and isotropic redistribution, the
!--- generator G = Omega.grad + chi(P - I) gives G F = 1 for
!--- F = chi_tr r^2/2 + r.Omega, hence E[S] = chi_tr R^2/2 + R E[mu] exactly
!--- (grey medium; Dynkin's formula).  The first term is the mean of the
!--- absorbing-boundary diffusion law (Fleck & Canfield 1984; Min et al.
!--- 2009); R E[mu] is the boundary term of the identity (F at the exit
!--- point; it is of order R, not the last flight, which is of order a mean
!--- free path).  The code takes E[mu] = 17/24 from the Eddington Milne exit
!--- law of mrw_move_to_sphere, an approximation to the true mean exit
!--- cosine (resolved grey walks: 0.72-0.73 at chi_tr R = 10-30).  In grey
!--- 3D tests the deposit agreed with the run without MRW to 0.03%.
!--- The mean, not the sampled mu, is used so that the deposit, the new
!--- temperature, and the exit wavelength are independent of the exit
!--- direction; the exit peel-off then uses the correct joint density.  The
!--- peel-off of the event that starts the step is not made (the exit
!--- peel-off covers every escape through the sphere, including ballistic
!--- ones), and a sphere never contains the all-sky observer.  For a
!--- non-grey occupancy the same closure is applied with the occupancy-mean
!--- chi_tr, and the path and the deposit come out short.  A likely cause is
!--- that w is the occupancy of an infinite medium: in a finite sphere the
!--- wavelengths at which the sphere is thin escape early, leaving the
!--- packets inside at the opaque ones.  Resolved walks in an astrodust sphere at
!--- frozen T give a deposit error of -36%/-23% at 144 K, -18%/-13% at
!--- 309 K, and -7%/-5.5% at 480 K for tau_R = 10/30, decreasing slowly with
!--- tau_R; at 50-309 K their exit spectrum is also redder than the
!--- dB_lambda/dT exit drawn here (median 35 against 22 um at 144 K).  The
!--- step is therefore biased for non-grey dust; for non-grey dust use
!--- mrw_gamma >= 30.  bw_finalize reports the fraction of the absorbed
!--- power deposited by MRW steps; the change of the heating itself is
!--- measured only against a run without MRW.  Validity: the sphere is thick in chi_tr over all but a
!--- fraction MRW_EPS of w, the packet has been redistributed by at least
!--- MRW_NMIN events (including a reemission) in the cell, the step is
!--- expected to contain at least MRW_NABS absorptions, and the step raises
!--- the cell temperature by more than MRW_DTMAX with probability at most
!--- 1% under the sampled path law.  All conditions, and the sphere radius, are fixed from the
!--- state before the path length is drawn, and every drawn path is used, so
!--- the first-exit law is not conditioned on its outcome.
  use define
  use reflection_mod, only: stored_cell, stored_ijk, positive_cell, cell_images, input_shape, reflected_axis
  use utility,      only : time_stamp
  use cellinfo_mod, only : ncell_total, cell_rhokap, cell_volume, cell_center, &
                           cell_id_of_photon, car_ijk
  use sed_mod, only : sed_nlam, sed_edge, sed_cext_ref, &
                      sed_cext_at, sed_albedo_at, sed_sext_at, sed_hgg_at
  use mathlib, only : gauleg, rotate_direction
  use spectrum_sampler_mod, only : sample_power_law_bin
  use mrw_mod, only : mrw_on, mrw_wall_distance, mrw_first_passage_y, mrw_move_to_sphere, report_mrw_deposits
  use peelingoff_mod, only : peeling_reemit_sed
  use allsky_mod, only : allsky_observer_distance
  implicit none
  private
  public :: setup_bw, bw_reemit, bw_finalize, bw_Tmap, bw_write, run_bw

  integer :: nl = 0, NT = 0
  real(kind=wp), allocatable :: Tgrid(:)       ! (NT) temperature grid [K]
  real(kind=wp), allocatable :: kappB(:)       ! (NT) integral C_abs*B_lam(T) dlam [erg/s/sr/H]
  real(kind=wp), allocatable :: cdf_emit(:,:)  ! (nl, NT) cumulative emission spectrum vs T
  !--- (nl+1, NT) lambda*C_abs*dB/dT at the bin EDGES: the shape a reemitted
  !--- photon's wavelength is drawn from inside its bin, read as a power law.
  real(kind=wp), allocatable :: emit_lamf_edge(:,:)
  real(kind=wp), allocatable :: cell_A(:)      ! (ncell) orbit absorbed power (rank-local) [erg/s]
  real(kind=wp), allocatable :: cell_T(:)      ! (ncell) current dust temperature [K]
  integer :: nx=0, ny=0, nz=0, ncell_tot=0
  real(kind=wp) :: bw_d2c = 0.0_wp             ! distance2cm^2/Cext_ref (N_H = rhokap*Vcode*bw_d2c)

  !--- thermal MRW tables on Tgrid (allocated only with par%use_mrw); the
  !--- opacity ratios are relative to the reference extinction carried by rhokap.
  real(kind=wp), allocatable :: mrw_sR(:)          ! (NT) <1/s_tr>_w^-1  (diffusion)
  real(kind=wp), allocatable :: mrw_sA(:)          ! (NT) <s_ext (1-a)>_w (heating)
  real(kind=wp), allocatable :: mrw_seps(:)        ! (NT) MRW_EPS quantile of s_tr under w
  real(kind=wp), allocatable :: cdf_exit(:,:)      ! (nl, NT) cumulative dB_lambda/dT
  real(kind=wp), allocatable :: exit_lamf_edge(:,:)! (nl+1, NT) lambda*dB_lambda/dT at bin edges
  !--- Validity constants of the thermal MRW (starting values; Min et al. 2009,
  !--- Sect. 2.2.2 requires "several tens of interactions in a single cell").
  !--- MRW_NMIN : events (scatter + reemission) in the current cell since entry,
  !---            at least one of them a reemission, before the walk may start.
  !--- MRW_EPS  : largest fraction of the w-weighted spectrum allowed to be
  !---            optically thin (R0 rho chi_tr,lambda < 1) across the sphere.
  !--- MRW_NABS : smallest expected number of absorptions in one step,
  !---            (rho kappa R)^2 <1/s_tr>^-1 <s_abs> / 2 from the mean path
  !---            R^2/(6D), so the exit wavelength is a redistributed one.
  !--- MRW_DTMAX: largest relative rise of the cell temperature in one step.
  !---            The sphere radius is reduced before the draw so that the
  !---            path of the 99th percentile (-ln y = MRW_LNY_Q, from
  !---            P(y < 0.005) = 0.01) plus the largest boundary term R
  !---            stays within it.
  integer,       parameter :: MRW_NMIN  = 30
  real(kind=wp), parameter :: MRW_EPS   = 1.0e-2_wp
  real(kind=wp), parameter :: MRW_NABS  = 10.0_wp
  real(kind=wp), parameter :: MRW_DTMAX = 2.0e-2_wp
  real(kind=wp), parameter :: MRW_LNY_Q = 5.298317366548036_wp
  !--- mean exit cosine of p(mu) = mu (1 + 3 mu/2): (1/3 + 3/8) = 17/24.
  real(kind=wp), parameter :: MRW_MU_MEAN = 17.0_wp/24.0_wp
  !--- rank-local counts (reported in bw_finalize): 1 steps taken; attempts
  !--- declined because 2 the temperature lies outside Tgrid, 3 the sphere is
  !--- not thick (gamma), 4 a transparent window exceeds MRW_EPS, 5 too few
  !--- expected absorptions; 6 steps whose drawn path exceeded MRW_DTMAX.
  integer(kind=int64) :: mrw_count(6) = 0
  integer(int64) :: bw_first_abs=0  ! Count of packets absorbed at least once.
  integer(int64) :: bw_abs_events=0 ! Count of explicit absorption events, including reabsorptions.
  integer(int64) :: bw_launched=0   ! Count of launched packets.
  integer(int64) :: total_mrw_steps=0       ! Global count of accepted diffusion steps.
  integer(int64) :: total_mrw_corrections=0 ! Global count of corrected clump exits.
  real(wp) :: total_mrw_abs=0.0_wp          ! Global absorbed power from diffusion steps [erg/s].
  real(kind=wp) :: mrw_dA_sum = 0.0_wp      ! Absorbed power from diffusion steps on this rank [erg/s].

  real(kind=wp), parameter :: hc2_cgs = 1.1910429723971884e-5_wp  ! 2 h c^2 [erg cm^2 / s]
  real(kind=wp), parameter :: hck_cgs = 1.4387768775039337_wp     ! h c / k_B [cm K]
  integer,       parameter :: NGAUSS  = 8      ! nodes per bin for the emission integrals

contains
  !---------------------------------------------------------------
  !---------------------------------------------------------------
  !--- Absorption-weighted Planck terms at one wavelength [um] and temperature:
  !---   bterm = C_abs(lambda) * B_lambda(T)          [erg/s/cm^2/sr/cm per H]
  !---   dterm = C_abs(lambda) * dB_lambda/dT         (shape only; the factor
  !---           1/T common to every wavelength is dropped)
  !--- The cross section is read at this wavelength, not at a bin center.
  subroutine planck_absorption(lam_um, T, bterm, dterm)
  implicit none
  real(kind=wp), intent(in)  :: lam_um, T
  real(kind=wp), intent(out) :: bterm, dterm
  real(kind=wp) :: lam_cm, x, emx, cabs, blam

  bterm = 0.0_wp;  dterm = 0.0_wp
  if (.not. (lam_um > 0.0_wp) .or. .not. (T > 0.0_wp)) return
  lam_cm = lam_um*1.0e-4_wp
  x      = hck_cgs/(lam_cm*T)
  if (x >= 700.0_wp) return
  !--- exp(-x), not exp(x): a product of two factors exp(x) overflows from
  !--- x ~ 355, and the optimizer may form it.
  emx   = exp(-x)
  cabs  = sed_cext_at(lam_um)*(1.0_wp - sed_albedo_at(lam_um))
  blam  = hc2_cgs/lam_cm**5*emx/(1.0_wp - emx)
  bterm = cabs*blam
  dterm = bterm*(x/(1.0_wp - emx))
  end subroutine planck_absorption

  !---------------------------------------------------------------
  !--- T dB_lambda/dT at one wavelength [um] (the factor 1/T common to every
  !--- wavelength is dropped; only ratios and shapes use it).
  real(kind=wp) function planck_derivative(lam_um, T) result(dterm)
  implicit none
  real(kind=wp), intent(in) :: lam_um, T
  real(kind=wp) :: lam_cm, x, emx
  dterm = 0.0_wp
  if (.not. (lam_um > 0.0_wp) .or. .not. (T > 0.0_wp)) return
  lam_cm = lam_um*1.0e-4_wp
  x      = hck_cgs/(lam_cm*T)
  if (x >= 700.0_wp) return
  emx   = exp(-x)      ! exp(-x), not exp(x): see planck_absorption
  dterm = hc2_cgs/lam_cm**5*x*emx/(1.0_wp - emx)**2
  end function planck_derivative

  !---------------------------------------------------------------
  !--- Index into Tgrid of the cell temperature for a given running value of
  !--- int C_abs B_lambda dlam (the upper bracketing node, as the reemission
  !--- spectrum has always used).
  integer function bw_temperature_index(target_kappB) result(it)
  implicit none
  real(kind=wp), intent(in) :: target_kappB
  integer :: lo, hi, mid
  if (target_kappB <= kappB(1)) then
     it = 1
  else if (target_kappB >= kappB(NT)) then
     it = NT
  else
     lo = 1;  hi = NT
     do while (hi - lo > 1)
        mid = (lo+hi)/2
        if (kappB(mid) < target_kappB) then;  lo = mid;  else;  hi = mid;  endif
     enddo
     it = hi
  endif
  end function bw_temperature_index

  !---------------------------------------------------------------
  !--- Continuous temperature from kappB(T) by log-log interpolation; used to
  !--- bound the temperature change of one MRW step, which is finer than the
  !--- Tgrid spacing.
  !--- The caller guarantees kappB(1) < target_kappB < kappB(NT).
  real(kind=wp) function bw_temperature(target_kappB) result(T)
  implicit none
  real(kind=wp), intent(in) :: target_kappB
  integer :: it
  real(kind=wp) :: f
  it = max(2, bw_temperature_index(target_kappB))
  if (kappB(it-1) <= 0.0_wp) then
     T = Tgrid(it-1)
  else
     f = log(target_kappB/kappB(it-1))/log(kappB(it)/kappB(it-1))
     T = Tgrid(it-1)*(Tgrid(it)/Tgrid(it-1))**f
  endif
  end function bw_temperature

  !---------------------------------------------------------------
  !--- kappB at a temperature, the log-log inverse of bw_temperature.  The
  !--- caller guarantees Tgrid(1) < T < Tgrid(NT).
  real(kind=wp) function bw_kappB_at(T) result(kb)
  implicit none
  real(kind=wp), intent(in) :: T
  integer :: j
  real(kind=wp) :: f
  j = min(NT-1, max(1, int(log(T/Tgrid(1))/log(Tgrid(2)/Tgrid(1))) + 1))
  f = log(T/Tgrid(j))/log(Tgrid(j+1)/Tgrid(j))
  if (kappB(j) <= 0.0_wp) then
     kb = kappB(j+1)*f
  else
     kb = kappB(j)*(kappB(j+1)/kappB(j))**f
  endif
  end function bw_kappB_at

  !---------------------------------------------------------------
  !--- Draw a continuous wavelength from a cumulative bin distribution at
  !--- temperature index it, with a power-law shape inside the chosen bin, and
  !--- set the packet's optical properties at that wavelength.
  subroutine bw_draw_wavelength(photon, cdf, lamf_edge, it)
  use random, only : rand_number
  implicit none
  type(photon_type), intent(inout) :: photon
  real(kind=wp),     intent(in)    :: cdf(:,:), lamf_edge(:,:)
  integer,           intent(in)    :: it
  integer :: lo, hi, mid, il
  real(kind=wp) :: u, ulo, ubin
  u = rand_number()
  lo = 1;  hi = nl
  do while (lo < hi)
     mid = (lo+hi)/2
     if (u <= cdf(mid,it)) then
        hi = mid
     else
        lo = mid+1
     endif
  enddo
  il = lo
  !--- continuous wavelength inside the bin: the leftover of the uniform that
  !--- picked the bin is itself uniform there, so no extra draw is needed.
  ulo = 0.0_wp
  if (il > 1) ulo = cdf(il-1,it)
  ubin = 0.0_wp
  if (cdf(il,it) > ulo) ubin = (u - ulo)/(cdf(il,it) - ulo)
  photon%lambda = sample_power_law_bin(sed_edge(il), sed_edge(il+1), &
                                       lamf_edge(il,it), lamf_edge(il+1,it), ubin)
  photon%il     = il
  photon%s_ext  = sed_sext_at(photon%lambda)
  photon%albedo = sed_albedo_at(photon%lambda)
  photon%hgg    = sed_hgg_at(photon%lambda)
  end subroutine bw_draw_wavelength

  subroutine setup_bw(grid)
  use mpi
  implicit none
  type(grid_type), intent(in) :: grid
  real(kind=wp) :: Tlo, Thi, dlnT, T, psum
  real(kind=wp) :: gx(NGAUSS), gw(NGAUSS), u0, u1, uu, lam_um, kb, ke, bterm, dterm
  integer :: il, it, ig

  nl = sed_nlam
  NT = par%sed_NT
  Tlo = par%sed_Tlo;  Thi = par%sed_Thi
  nx = grid%nx;  ny = grid%ny;  nz = grid%nz
  ncell_tot = ncell_total(grid)
  if (any(reflected_axis)) then
     ncell_tot = product(input_shape)
     nx=input_shape(1); ny=input_shape(2); nz=input_shape(3)
  endif
  bw_d2c = par%distance2cm**2 / sed_cext_ref

  allocate(Tgrid(NT), kappB(NT), cdf_emit(nl, NT), emit_lamf_edge(nl+1, NT))
  allocate(cell_A(ncell_tot), cell_T(ncell_tot))
  cell_A(:) = 0.0_wp;  cell_T(:) = Tlo

  !--- temperature grid and the kappB(T) = int C_abs B_lam dlam table, plus the
  !--- temperature-correction emission CDF (proportional to C_abs*dB/dT).
  !--- Both C_abs*B and C_abs*dB/dT are known functions of wavelength, so each
  !--- bin gets its integral rather than one reading at the bin center times the
  !--- bin width: kappB(T) sets the temperature a cell settles at, and cdf_emit
  !--- sets which wavelength a reemitted photon leaves with.  The integration
  !--- runs in ln(lambda), where the grid is uniform and the integrand smooth.
  dlnT = log(Thi/Tlo)/dble(NT-1)
  call gauleg(-1.0_wp, 1.0_wp, gx, gw)
  do it = 1, NT
     T = Tlo*exp(dble(it-1)*dlnT)
     Tgrid(it) = T
     kappB(it) = 0.0_wp
     psum = 0.0_wp
     do il = 1, nl
        u0 = log(sed_edge(il));  u1 = log(sed_edge(il+1))
        kb = 0.0_wp;  ke = 0.0_wp
        do ig = 1, NGAUSS
           !--- Gauss-Legendre node mapped onto [u0, u1]; the extra lambda comes
           !--- from dlam = lambda dln(lambda).
           uu     = 0.5_wp*(u1 - u0)*gx(ig) + 0.5_wp*(u1 + u0)
           lam_um = exp(uu)
           call planck_absorption(lam_um, T, bterm, dterm)
           kb = kb + gw(ig)*bterm*lam_um*1.0e-4_wp
           ke = ke + gw(ig)*dterm*lam_um*1.0e-4_wp
        enddo
        kappB(it)       = kappB(it) + 0.5_wp*(u1 - u0)*kb
        cdf_emit(il,it) = 0.5_wp*(u1 - u0)*ke
        psum            = psum + cdf_emit(il,it)
     enddo
     !--- bin-edge values of lambda*C_abs*dB/dT, the within-bin draw's shape.
     do il = 1, nl+1
        call planck_absorption(sed_edge(il), T, bterm, dterm)
        emit_lamf_edge(il,it) = dterm*sed_edge(il)
     enddo
     !--- cumulative (normalized) emission distribution at this T.
     if (psum > 0.0_wp) then
        cdf_emit(1,it) = cdf_emit(1,it)/psum
        do il = 2, nl
           cdf_emit(il,it) = cdf_emit(il-1,it) + cdf_emit(il,it)/psum
        enddo
     endif
  enddo

  if (par%use_mrw) call setup_bw_mrw(gx, gw)

  if (mpar%p_rank == 0) then
     write(*,'(a)')      '--- Dust thermal emission (Bjorkman & Wood 2001, immediate reemission) ---'
     write(*,'(a,i0,a,2f8.1,a)') 'temperature grid: NT=', NT, ', T=[', Tlo, Thi, '] K'
     write(*,'(a)')      'mixture mean opacity (no PAH/stochastic features)'
  endif
  end subroutine setup_bw

  !---------------------------------------------------------------
  !--- Thermal MRW tables on Tgrid, with w = T dB_lambda/dT integrated per bin
  !--- by the same Gauss-Legendre nodes in ln(lambda) as kappB:
  !---   mrw_sR   = int w dlam / int (w/s_tr) dlam,  s_tr = s_ext (1 - a g)
  !---   mrw_sA   = int s_ext (1-a) w dlam / int w dlam
  !---   mrw_seps = s such that the w-weighted fraction with s_tr < s is MRW_EPS
  !---   cdf_exit, exit_lamf_edge: the dB_lambda/dT exit spectrum.
  subroutine setup_bw_mrw(gx, gw)
  implicit none
  real(kind=wp), intent(in) :: gx(NGAUSS), gw(NGAUSS)
  real(kind=wp), allocatable :: snode(:), wnode(:)
  real(kind=wp) :: T, u0, u1, uu, lam_um, wl, str, sw, swinv, swabs, psum, slo, shi, smid, frac
  integer :: il, it, ig, k, iter

  allocate(mrw_sR(NT), mrw_sA(NT), mrw_seps(NT), cdf_exit(nl,NT), exit_lamf_edge(nl+1,NT))
  allocate(snode(nl*NGAUSS), wnode(nl*NGAUSS))
  do it = 1, NT
     T = Tgrid(it)
     sw = 0.0_wp;  swinv = 0.0_wp;  swabs = 0.0_wp;  psum = 0.0_wp
     k = 0
     do il = 1, nl
        u0 = log(sed_edge(il));  u1 = log(sed_edge(il+1))
        cdf_exit(il,it) = 0.0_wp
        do ig = 1, NGAUSS
           uu     = 0.5_wp*(u1 - u0)*gx(ig) + 0.5_wp*(u1 + u0)
           lam_um = exp(uu)
           wl  = 0.5_wp*(u1 - u0)*gw(ig)*planck_derivative(lam_um, T)*lam_um*1.0e-4_wp
           str = sed_sext_at(lam_um)*(1.0_wp - sed_albedo_at(lam_um)*sed_hgg_at(lam_um))
           cdf_exit(il,it) = cdf_exit(il,it) + wl
           if (wl <= 0.0_wp) cycle          ! no occupancy: no constraint
           k = k + 1;  snode(k) = str;  wnode(k) = wl
           sw    = sw + wl
           if (str > 0.0_wp) then
              swinv = swinv + wl/str
           else
              swinv = huge(1.0_wp)
           endif
           swabs = swabs + wl*sed_sext_at(lam_um)*(1.0_wp - sed_albedo_at(lam_um))
        enddo
        psum = psum + cdf_exit(il,it)
     enddo
     do il = 1, nl+1
        exit_lamf_edge(il,it) = planck_derivative(sed_edge(il), T)*sed_edge(il)
     enddo
     if (sw > 0.0_wp .and. swinv < huge(1.0_wp)) then
        mrw_sR(it) = sw/swinv
        mrw_sA(it) = swabs/sw
     else
        mrw_sR(it) = 0.0_wp;  mrw_sA(it) = 0.0_wp
     endif
     if (psum > 0.0_wp) then
        cdf_exit(1,it) = cdf_exit(1,it)/psum
        do il = 2, nl
           cdf_exit(il,it) = cdf_exit(il-1,it) + cdf_exit(il,it)/psum
        enddo
     endif
     !--- MRW_EPS quantile of s_tr under w, by bisection in ln(s).
     mrw_seps(it) = 0.0_wp
     if (k > 0 .and. sw > 0.0_wp .and. minval(snode(1:max(k,1))) > 0.0_wp) then
        slo = log(minval(snode(1:k)));  shi = log(maxval(snode(1:k)))
        do iter = 1, 60
           smid = 0.5_wp*(slo + shi)
           frac = sum(wnode(1:k), mask = snode(1:k) < exp(smid))/sw
           if (frac < MRW_EPS) then;  slo = smid;  else;  shi = smid;  endif
        enddo
        mrw_seps(it) = exp(slo)
     endif
  enddo
  deallocate(snode, wnode)
  if (mpar%p_rank == 0) then
     write(*,'(a)') '--- Thermal modified random walk in the B&W transport ---'
     write(*,'(a,f6.2,a,i0,a,es9.2,a,es9.2)') 'gamma = ', par%mrw_gamma, ', N_min = ', MRW_NMIN, &
        ', eps = ', MRW_EPS, ', dT_max/T = ', MRW_DTMAX
     write(*,'(a,es9.2)') 'smallest expected absorptions in one step = ', MRW_NABS
  endif
  end subroutine setup_bw_mrw

  !---------------------------------------------------------------
  !--- absorption + immediate reemission: deposit the packet energy into the
  !--- cell, update the dust temperature from the running absorbed power, and
  !--- resample the packet wavelength from the temperature-correction spectrum.
  !--- The MPI ranks each transport 1/nproc of the photons, so the rank-local
  !--- absorbed power is scaled by nproc to estimate the cell total (standard
  !--- MPI B&W approximation).
  subroutine bw_reemit(photon, grid)
  use mpi, only: MPI_ABORT, MPI_COMM_WORLD
  use random, only : rand_number
  implicit none
  type(photon_type), intent(inout) :: photon
  type(grid_type),   intent(in)    :: grid
  integer :: ic, ipc, it, ierr
  real(kind=wp) :: N_H, cost, sint, phi

  ipc = cell_id_of_photon(photon, grid)
  if (ipc <= 0) then
     write(*,'(a,i0,a)') 'bw_reemit: absorption event with holder ', ipc, ' outside a dust zone'
     flush(6)
     call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     return
  endif
  ic = stored_cell(ipc)
  cell_A(ic) = cell_A(ic) + photon%Lpacket

  !--- Equilibrium uses the absorbed power and hydrogen count summed over
  !--- the same orbit: 4 pi N_H kappB(T) = absorbed power.
  N_H = cell_rhokap(grid,ipc)*cell_volume(grid,ipc)*cell_images(ic)*bw_d2c
  if (N_H <= 0.0_wp) then
     it = 1
  else
     it = bw_temperature_index(cell_A(ic)*dble(mpar%nproc)/(fourpi*N_H))
  endif
  cell_T(ic) = Tgrid(it)

  !--- reemission wavelength from the temperature-correction spectrum.
  call bw_draw_wavelength(photon, cdf_emit, emit_lamf_edge, it)

  !--- isotropic reemission direction.
  cost = 2.0_wp*rand_number() - 1.0_wp
  sint = sqrt(1.0_wp - cost*cost)
  phi  = twopi*rand_number()
  photon%kx = sint*cos(phi)
  photon%ky = sint*sin(phi)
  photon%kz = cost
  end subroutine bw_reemit

  !---------------------------------------------------------------
  !--- One thermal MRW step (see the module header).  Every condition and the
  !--- sphere radius are fixed before the path length is drawn; once drawn,
  !--- the step is always taken.  Returns .false. (nothing changed) when the
  !--- packet must continue the normal walk.
  logical function bw_mrw_try_step(photon, grid) result(stepped)
  implicit none
  type(photon_type), intent(inout) :: photon
  type(grid_type),   intent(in)    :: grid
  integer :: ipc, ic, it
  real(kind=wp) :: rhk, R0, R1, N_H, target_old, target_new, T_old, T_cap, dA_cap
  real(kind=wp) :: cpath, lny, ct, dA, mu, qa, qb, normal(3)

  stepped = .false.
  if (.not. mrw_on) return
  ipc = cell_id_of_photon(photon, grid)
  if (ipc <= 0) return
  ic  = stored_cell(ipc)
  rhk = cell_rhokap(grid, ipc)
  if (rhk <= 0.0_wp .or. cell_A(ic) <= 0.0_wp) return
  R0 = mrw_wall_distance(photon, grid, ipc)
  if (R0 <= 0.0_wp) return
  N_H = rhk*cell_volume(grid,ipc)*cell_images(ic)*bw_d2c
  target_old = cell_A(ic)*dble(mpar%nproc)/(fourpi*N_H)
  !--- the temperature bound must be computable inside the table.
  if (target_old <= kappB(1) .or. target_old >= kappB(NT)) then
     mrw_count(2) = mrw_count(2) + 1;  return
  endif
  T_old = bw_temperature(target_old)
  T_cap = (1.0_wp + MRW_DTMAX)*T_old
  if (T_cap >= Tgrid(NT)) then
     mrw_count(2) = mrw_count(2) + 1;  return
  endif
  it = bw_temperature_index(target_old)
  !--- largest rank-local deposit that keeps T below T_cap.
  dA_cap = (bw_kappB_at(T_cap) - target_old)*fourpi*N_H/dble(mpar%nproc)

  !--- ct = -ln(y) cpath R^2 + R E[mu] with D = 1/(3 rho chi) and
  !--- rho chi = rhk*mrw_sR (code length units); the deposit is
  !--- dA = Lpacket rhk sA ct.  The cap uses -ln y = MRW_LNY_Q:
  !--- qa R^2 + qb R <= dA_cap.
  cpath = 3.0_wp*rhk*mrw_sR(it)/pi**2
  qb    = photon%Lpacket*rhk*mrw_sA(it)*MRW_MU_MEAN
  qa    = photon%Lpacket*rhk*mrw_sA(it)*cpath*MRW_LNY_Q
  !--- the sphere must not contain the all-sky observer, whose view of the
  !--- skipped interior events an outward exit cannot reproduce.
  R1 = min(R0, 0.999_wp*allsky_observer_distance(photon%x, photon%y, photon%z))
  if (qa*R1**2 + qb*R1 > dA_cap) R1 = 2.0_wp*dA_cap/(qb + sqrt(qb*qb + 4.0_wp*qa*dA_cap))

  if (rhk*R1*mrw_sR(it) <= par%mrw_gamma) then
     mrw_count(3) = mrw_count(3) + 1;  return
  endif
  if (rhk*R1*mrw_seps(it) < 1.0_wp) then
     mrw_count(4) = mrw_count(4) + 1;  return
  endif
  if (0.5_wp*(rhk*R1)**2*mrw_sR(it)*mrw_sA(it) < MRW_NABS) then
     mrw_count(5) = mrw_count(5) + 1;  return
  endif

  !--- draw the path and take the step whatever its length.
  lny = -log(max(mrw_first_passage_y(), tinest))
  ct  = lny*cpath*R1**2 + R1*MRW_MU_MEAN
  dA  = photon%Lpacket*rhk*mrw_sA(it)*ct
  cell_A(ic) = cell_A(ic) + dA
  mrw_dA_sum = mrw_dA_sum + dA
  target_new = cell_A(ic)*dble(mpar%nproc)/(fourpi*N_H)
  if (target_new >= kappB(NT)) then
     mrw_count(6) = mrw_count(6) + 1
  else if (bw_temperature(target_new) > T_cap) then
     mrw_count(6) = mrw_count(6) + 1
  endif
  mrw_count(1) = mrw_count(1) + 1
  it = bw_temperature_index(target_new)
  cell_T(ic) = Tgrid(it)
  call mrw_move_to_sphere(photon, grid, R1, .true., mu, normal)
  stepped = .true.
  if (.not. photon%inside) return
  call bw_draw_wavelength(photon, cdf_exit, exit_lamf_edge, it)
  !--- the exit is an emission event of the sphere surface: peel it with the
  !--- density of the sampled exit direction, so that packets leaving the
  !--- medium straight from the sphere reach the images.
  call peeling_reemit_sed(photon, grid, normal)
  photon%nscatt = photon%nscatt + 1
  end function bw_mrw_try_step

  !---------------------------------------------------------------
  !--- combine the absorbed power of each rank and finalize cell temperatures.
  subroutine bw_finalize()
  use mpi
  implicit none
  integer :: ierr
  integer(kind=int64) :: counts(6)
  real(kind=wp) :: dA_mrw, A_tot
  !--- (kept for a global temperature map; transport used the nproc-scaled
  !--- rank-local estimate.)  Here we ALLREDUCE the true total absorbed power.
  call MPI_ALLREDUCE(MPI_IN_PLACE, cell_A, ncell_tot, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
  counts(1:3)=[bw_first_abs,bw_abs_events,bw_launched]
  call MPI_ALLREDUCE(MPI_IN_PLACE,counts,3,MPI_INTEGER8,MPI_SUM,MPI_COMM_WORLD,ierr)
  bw_first_abs=counts(1)
  bw_abs_events=counts(2)
  bw_launched=counts(3)
  if (mpar%p_rank==0) then
     write(*,'(a,i0)') 'BW_FIRST_ABS = ',counts(1)
     write(*,'(a,i0)') 'BW_ABS_EVENTS = ',counts(2)
  endif
  call report_mrw_deposits(mrw_count(1), mrw_dA_sum, total_mrw_corrections)
  if (mrw_on) then
     counts = mrw_count
     call MPI_ALLREDUCE(MPI_IN_PLACE, counts, 6, MPI_INTEGER8, MPI_SUM, MPI_COMM_WORLD, ierr)
     call MPI_ALLREDUCE(mrw_dA_sum, dA_mrw, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
     total_mrw_steps=counts(1)
     total_mrw_abs=dA_mrw
     A_tot = sum(cell_A)
     if (mpar%p_rank == 0) then
        write(*,'(a,i0)') 'thermal MRW steps taken: ', counts(1)
        write(*,'(a,i0,a,i0,a,i0,a,i0)') ' declined: T outside table ', counts(2), &
           ', not thick (gamma) ', counts(3), ', transparent window ', counts(4), &
           ', too few absorptions ', counts(5)
        write(*,'(a,i0)') ' steps whose drawn path exceeded dT_max: ', counts(6)
        if (A_tot > 0.0_wp) write(*,'(a,f8.4)') &
           ' share of the absorbed power deposited by MRW steps: ', dA_mrw/A_tot
     endif
  endif
  end subroutine bw_finalize

  !---------------------------------------------------------------
  !--- dust temperature map for each cell from the final total absorbed power.
  subroutine bw_Tmap(grid)
  implicit none
  type(grid_type), intent(in) :: grid
  integer :: ic, ipc
  real(kind=wp) :: N_H
  do ic = 1, ncell_tot
     ipc = positive_cell(ic)
     N_H = cell_rhokap(grid,ipc)*cell_volume(grid,ipc)*cell_images(ic)*bw_d2c
     if (N_H <= 0.0_wp .or. cell_A(ic) <= 0.0_wp) then
        cell_T(ic) = Tgrid(1);  cycle
     endif
     cell_T(ic) = Tgrid(bw_temperature_index(cell_A(ic)/(fourpi*N_H)))
  enddo
  end subroutine bw_Tmap

  !---------------------------------------------------------------
  !--- Bjorkman & Wood transport: fixed-energy packets random-walk through
  !--- scatter and absorb+immediate-reemit events until they escape, peeling
  !--- to the observers at birth (direct), each scattering (HG), and each
  !--- reemission (isotropic).  No forced first scattering / reduced weight
  !--- (B&W needs discrete interactions).  Stellar packets are split across
  !--- ranks (equal share).
  subroutine run_bw(grid)
  use photon_mod,   only : gen_photon
  use peelingoff_mod, only : peeling_scattered_photon_nostokes_sed
  use random,       only : rand_number, rand_henyey_greenstein
  use mpi
  implicit none
  type(grid_type), intent(inout) :: grid
  type(photon_type) :: photon
  integer(kind=int64) :: ip
  integer :: ierr, cell_last, cid, n_events, n_reemit
  logical :: reemitted, walked, primary
  type(photon_type) :: pin
  real(kind=wp) :: tau, xi, cost, sint, phi, cosp, sinp
  real(kind=wp) :: dtime

  do ip = mpar%p_rank+1, par%nphotons, mpar%nproc
     photon%id = ip
     call gen_photon(grid, photon)  ! sets position/dir/wavelength, Lpacket, direct peel
     !--- events in the current cell since the packet entered it (MRW validity).
     bw_launched=bw_launched+1_int64
     primary = .true.
     cell_last = -1;  n_events = 0;  n_reemit = 0
     do while (photon%inside)
        tau = -log(rand_number())
        !--- tau = hugest means the packet does not interact.  Rescaling it to the
        !--- reference wavelength would overflow, since s_ext falls to ~1e-5 at the
        !--- long-wavelength end, so pass it through unscaled.
        if (tau < hugest) then
           call raytrace_to_tau(photon, grid, tau/photon%s_ext)
        else
           call raytrace_to_tau(photon, grid, hugest)
        endif
        if (.not. photon%inside) exit
        xi = rand_number()
        if (xi < photon%albedo) then
           !--- scattering: new direction; the peel (HG at the current
           !--- wavelength, incident direction kept in pin) follows below.
           par%nscatt_tot = par%nscatt_tot + 1
           pin = photon
           cost = rand_henyey_greenstein(photon%hgg)
           sint = sqrt(1.0_wp - cost*cost)
           phi  = twopi*rand_number();  cosp = cos(phi);  sinp = sin(phi)
           call rotate_direction(photon%kx, photon%ky, photon%kz, cost, sint, cosp, sinp)
           reemitted = .false.
        else
           !--- absorption + immediate reemission (new wavelength, isotropic dir);
           !--- the reemission peel follows below.
           if (primary) bw_first_abs=bw_first_abs+1_int64
           primary=.false.
           bw_abs_events=bw_abs_events+1_int64
           call bw_reemit(photon, grid)
           reemitted = .true.
        endif
        photon%nscatt = photon%nscatt + 1
        walked = .false.
        if (mrw_on) then
           cid = cell_id_of_photon(photon, grid)
           if (cid /= cell_last) then
              cell_last = cid;  n_events = 0;  n_reemit = 0
           endif
           n_events = n_events + 1
           if (reemitted) n_reemit = n_reemit + 1
           if (n_events >= MRW_NMIN .and. n_reemit >= 1) walked = bw_mrw_try_step(photon, grid)
        endif
        !--- peel this event unless a thermal MRW step replaced the walk from
        !--- it; that step peels its exit instead.
        if (.not. walked) then
           if (reemitted) then
              call peeling_reemit_sed(photon, grid)
           else
              call peeling_scattered_photon_nostokes_sed(pin, grid)
           endif
        else
           if (.not. photon%inside) exit
           cid = cell_id_of_photon(photon, grid)
           if (cid /= cell_last) then
              cell_last = cid;  n_events = 0;  n_reemit = 0
           endif
        endif
     enddo
     !--- any rank whose packet index reaches a multiple of nprint reports (rank 0
     !--- alone holds indices 1+k*nproc, which may never be such a multiple).
     if (mod(ip, int(par%nprint,int64)) == 0 .or. ip == par%nphotons) then
        call time_stamp(dtime)
        write(6,'(es14.5,a,f8.3,a)') dble(ip),' photons calculated: ',dtime/60.0_wp,' mins'
     endif
  enddo
  call MPI_BARRIER(MPI_COMM_WORLD, ierr)
  end subroutine run_bw

  !---------------------------------------------------------------
  subroutine bw_write(grid)
  use iofile_mod
  use cellinfo_mod, only: write_grid_units, write_leaf_sizes, cell_of_row, nrow_leaf_output
  use utility, only : get_base_name
  implicit none
  type(grid_type), intent(in) :: grid
  type(io_file_type) :: file
  character(len=:), allocatable :: filename
  real(kind=wp), allocatable :: Tmap(:,:,:), Amap(:,:,:), Tleaf(:), Aleaf(:), leafxyz(:,:)
  real(kind=wp) :: cx, cy, cz
  integer :: ic, jc, q(3), i, j, k, status, nrow
  if (mpar%p_rank /= 0) return
  status = 0
  filename = trim(get_base_name(par%out_file))//'_bwdust'//trim(io_file_extension(par%file_format))
  status = 0
  call io_open_new(file, trim(filename), status)
  if (status /= 0) error stop 'Cannot create output file '//trim(filename)
  if (par%grid_type == 'amr' .or. par%grid_type == 'clump') then
     !--- the leaves in the order of the leaf file (not those that fill its
     !--- holes), or the clumps
     nrow = nrow_leaf_output()
     allocate(Tleaf(nrow), Aleaf(nrow), leafxyz(nrow,3))
     do ic = 1, nrow
        jc = cell_of_row(ic)
        Tleaf(ic) = cell_T(jc)
        Aleaf(ic) = cell_A(jc)
        call cell_center(grid, jc, cx, cy, cz)
        leafxyz(ic,:) = [cx, cy, cz]
     enddo
     call io_append_image(file, Tleaf, status, bitpix=-64)
     call io_put_keyword(file,'EXTNAME','Tdust','equilibrium dust temperature [K] per leaf (B&W 2001)',status)
  else
     allocate(Tmap(nx,ny,nz), Amap(nx,ny,nz))
     do ic = 1, ncell_tot
        if (any(reflected_axis)) then
           q = stored_ijk(ic)
           i=q(1); j=q(2); k=q(3)
        else
           call car_ijk(grid, ic, i, j, k)
        endif
        Tmap(i,j,k) = cell_T(ic);  Amap(i,j,k) = cell_A(ic)/cell_images(ic)
     enddo
     call io_append_image(file, Tmap, status, bitpix=-64)
     call io_put_keyword(file,'EXTNAME','Tdust','equilibrium dust temperature [K] (B&W 2001)',status)
  endif
  call write_grid_units(file,status)
  call io_put_keyword(file,'BW_FIRST_ABS',bw_first_abs,'packets absorbed at least once',status)
  call io_put_keyword(file,'BW_ABS_EVENTS',bw_abs_events,'explicit absorption events',status)
  call io_put_keyword(file,'MRW_STEPS',total_mrw_steps,'accepted diffusion steps',status)
  call io_put_keyword(file,'MRW_CORR',total_mrw_corrections,'corrected sphere exits',status)
  call io_put_keyword(file,'MRW_ABS',total_mrw_abs,'diffusion absorption [erg/s]',status)
  call io_put_keyword(file,'BW_LPKT',par%luminosity/real(par%nphotons,wp),'packet luminosity [erg/s]',status)
  call io_put_keyword(file,'BW_NPKT',bw_launched,'launched packets',status)
  if (allocated(Tleaf)) then
     call io_append_image(file, Aleaf, status, bitpix=-64)
     call io_put_keyword(file,'EXTNAME','Labs','absorbed = emitted power of each leaf [erg/s]',status)
     call io_append_image(file, leafxyz, status, bitpix=-64)
     call io_put_keyword(file,'EXTNAME','LeafXYZ','leaf center x,y,z (code units)',status)
  else
     call io_append_image(file, Amap, status, bitpix=-64)
     call io_put_keyword(file,'EXTNAME','Labs','absorbed = emitted power of each cell [erg/s]',status)
  endif
  call io_put_keyword(file,'TOT_LUM', par%luminosity, 'input stellar luminosity',status)
  call io_put_keyword(file,'L_ABS',   sum(cell_A),    'sum of cell absorbed power (reabsorption counted)',status)
  if (allocated(Tleaf)) call write_leaf_sizes(file,status)
  call io_close(file, status)
  write(*,'(2a)') 'B&W dust temperature/absorption written to: ', trim(filename)
  !--- reemitted power that is absorbed again counts again, so the ratio to
  !--- the input luminosity exceeds 1 in optically thick media.
  write(*,'(a,es14.6,a,es12.4,a)') 'total absorbed L = ', sum(cell_A), &
     '  (sum over cells / input L = ', sum(cell_A)/par%luminosity, ')'
  if (allocated(Tmap))  deallocate(Tmap, Amap)
  if (allocated(Tleaf)) deallocate(Tleaf, Aleaf, leafxyz)
  end subroutine bw_write

end module bw_mod
