module p_sub
   ! Equilibrium-temperature solver and Guhathakurta-Draine (1989)
   ! stochastic-heating temperature-distribution solver, with the
   ! finite-bin upward transition rates of Draine & Li (2001).
   !
   ! Absorption and upward transitions use the same sampled field support and
   ! the same interpolant: Cabs * J_lambda * lambda linear in ln(lambda)
   ! between samples, which radiation_absorption integrates exactly (the
   ! logarithmic trapezoid).
   ! The wavelength grid must be positive and strictly increasing. A continuum
   ! field ends at its first and last significant samples; no half interval
   ! toward an exterior zero sample contributes photons beyond those ends.
   !
   ! This copy in MoCafe differs from the SEDust project in calc_P: the upward
   ! rates of all pairs of enthalpy bins follow from one cumulative absorption
   ! integral, not from an integral of each pair.

   use, intrinsic :: iso_fortran_env, only: real64, int64
   use constants, only: wp, hc_ergum
   use radfield, only: radiation_field_support, isolated_radiation_support_count, RADIATION_SUPPORT_ISOLATED
   implicit none
   private
   public :: p_sub_setup, calc_Teq, calc_P, radiation_absorption

   real(wp), parameter :: PI     = 3.141592653589793238462643383279502884197d0
   real(wp), parameter :: FOURPI = PI * 4.0d0
   real(wp), parameter :: hc    = hc_ergum        ! erg um  (lambda is in um)

   ! The absorbed power per unit photon energy on a field's support, built
   ! once for each calc_P call (absorbed_power_spectrum).
   type :: absorbed_power_t
      integer :: m = 0
      real(wp), allocatable :: E(:), y(:), slope(:), F0(:), F1(:)
   end type absorbed_power_t

   ! 1/k, k = 1 .. 15, for the series of exponential_remainders
   real(wp), parameter :: INV_INTEGER(15) = [1.0_wp, 0.5_wp, 1.0_wp/3.0_wp, 0.25_wp, &
      0.2_wp, 1.0_wp/6.0_wp, 1.0_wp/7.0_wp, 0.125_wp, 1.0_wp/9.0_wp, 0.1_wp, &
      1.0_wp/11.0_wp, 1.0_wp/12.0_wp, 1.0_wp/13.0_wp, 1.0_wp/14.0_wp, 1.0_wp/15.0_wp]

   real(wp), allocatable :: cached_lambda(:), log_lambda(:)
   integer :: NLAM = 0

contains

   subroutine p_sub_setup(lambda)
      ! Cache logarithmic wavelengths after the model grid is loaded.
      ! The public absorption integral also accepts other grids and computes
      ! their logarithms locally without changing this shared read-only cache.
      real(wp), intent(in) :: lambda(:)
      integer :: k
      NLAM = size(lambda)
      if (NLAM < 2) error stop 'p_sub_setup: at least two wavelengths required'
      if (any(lambda <= 0.0_wp)) error stop 'p_sub_setup: nonpositive wavelength'
      if (any(lambda(2:) <= lambda(:NLAM-1))) error stop 'p_sub_setup: unordered wavelengths'
      if (allocated(cached_lambda)) deallocate(cached_lambda, log_lambda)
      allocate(cached_lambda(NLAM), log_lambda(NLAM))
      cached_lambda = lambda
      do k = 1, NLAM
         log_lambda(k) = log(lambda(k))
      end do
   end subroutine p_sub_setup


   subroutine radiation_support(lambda, Jfield, first, last)
      ! The continuum definition is shared with hardest_photon_energy.
      ! Logarithmic integration additionally requires this grid ordering.
      real(wp), intent(in) :: lambda(:), Jfield(:)
      integer, intent(out) :: first, last
      integer :: support_status
      if (size(lambda) /= size(Jfield)) error stop 'radiation_support: size mismatch'
      if (any(lambda <= 0.0_wp)) error stop 'radiation_support: nonpositive wavelength'
      if (size(lambda) > 1) then
         if (any(lambda(2:) <= lambda(:size(lambda)-1))) &
            error stop 'radiation_support: unordered wavelengths'
      end if
      call radiation_field_support(lambda, Jfield, first, last, support_status)
      if (support_status == RADIATION_SUPPORT_ISOLATED) then
         !$omp atomic update
         isolated_radiation_support_count = isolated_radiation_support_count + 1_int64
      end if
   end subroutine radiation_support


   function radiation_absorption(lambda, Cabs, Jfield) result(absorption)
      ! Integral of Cabs * J_lambda d(lambda) by the logarithmic trapezoid
      ! rule, restricted to the sampled continuum support. No 4*pi or unit
      ! conversion is included: lambda and J_lambda must use compatible units.
      ! A host can use this same function for its absorbed-power normalization.
      ! No p_sub_setup call is required for this public integral.
      real(wp), intent(in) :: lambda(:), Cabs(:), Jfield(:)
      real(wp) :: absorption, width, left, right, loglam(size(lambda))
      logical :: cache_matches
      integer :: first, last, k
      if (size(Cabs) /= size(lambda)) error stop 'radiation_absorption: size mismatch'
      call radiation_support(lambda, Jfield, first, last)
      absorption = 0.0_wp
      if (first == 0) return
      cache_matches = .false.
      if (allocated(cached_lambda)) then
         if (size(cached_lambda) == size(lambda)) cache_matches = all(cached_lambda == lambda)
      end if
      if (cache_matches) then
         loglam = log_lambda
      else
         loglam = log(lambda)
      end if
      left = Cabs(first) * Jfield(first) * lambda(first)
      do k = first+1, last
         right = Cabs(k) * Jfield(k) * lambda(k)
         width = loglam(k) - loglam(k-1)
         absorption = absorption + 0.5_wp * (left + right) * width
         left = right
      end do
   end function radiation_absorption


   subroutine calc_Teq(lambda, Cabs, Jfield, T, kappB, Teq)
      ! Solve Cabs(lam)*Jfield(lam) integral = kappB(T_eq) for T_eq.
      ! kappB is the precomputed integral of Cabs * B_lam over lambda
      ! at every T grid point (built by sed_init from the same Cabs).
      !
      ! The root is found by log-log interpolation: kappB(T) is a smooth
      ! near-power law (~T^(4+beta)), so interpolating log T against
      ! log kappB is far more accurate than linear interpolation on the
      ! coarse NT grid. Linear interpolation left a ~0.1-0.15% sawtooth
      ! in Teq (a ~0.5% sawtooth in the equilibrium-grain emission)
      ! verified against Draine's single-grain dbdis reference SEDs.
      real(wp), intent(in)  :: lambda(:), Cabs(:), Jfield(:)
      real(wp), intent(in)  :: T(:), kappB(:)
      real(wp), intent(out) :: Teq
      real(wp) :: kappJ, lTeq
      integer  :: nT, j
      kappJ = radiation_absorption(lambda, Cabs, Jfield)
      nT = size(T)
      if (kappJ <= kappB(1)) then
         Teq = T(1)
      else if (kappJ >= kappB(nT)) then
         Teq = T(nT)
      else
         ! local log-log interpolation (kappB is monotonic in T)
         do j = 2, nT
            if (kappB(j) >= kappJ) exit
         end do
         lTeq = log(T(j-1)) + (log(T(j)) - log(T(j-1))) * &
                (log(kappJ) - log(kappB(j-1))) / (log(kappB(j)) - log(kappB(j-1)))
         Teq = exp(lTeq)
      end if
   end subroutine calc_Teq


   subroutine calc_P(lambda, Cabs, Jfield, T, kappB, H, P, lnP, kappCMB)
      ! Guhathakurta & Draine (1989, GD89) matrix solver for the temperature
      ! distribution P(T) of a stochastically heated grain, on the enthalpy
      ! grid H(T) (erg), with the GD89 linear recursion for the steady state.
      !
      ! Downward rates are GD89's continuous cooling. With the complete
      ! illuminating field in Jfield, omit kappCMB:
      !    A(u-1, u) = 4 pi kappB(u) / (H(u) - H(u-1)).
      ! The optional kappCMB is an explicitly separate continuous-heating
      ! integral, in the same units as kappB. Supply it only for heating
      ! excluded from Jfield; otherwise that energy is counted twice.
      ! Its historical name does not add a CMB implicitly. In particular,
      ! J_Mathis already includes CMB photons and requires no such term.
      ! Upward rates are Draine & Li (2001, ApJ 551, 807; DL01) eqs. (15)-(24)
      ! for l -> u < nT, eq. (16) for the top bin nT, and eq. (28) for the
      ! absorptions that stay inside bin l, added to l -> l+1; see
      ! upward_absorbed_power.  A grain is taken to be spread uniformly over
      ! bin l, and a photon of energy E moves it into bin u in proportion to
      ! the overlap of [H_l,min + E, H_l,max + E] with bin u.
      !
      ! In the steady state the grains that rise into bin j or above from below
      ! balance those that cool from j to j-1 (GD89),
      !    P(j) A(j-1, j) = sum_(l<j) P(l) sum_(u>=j) A(u, l).
      ! The sum over l is gathered in gain(j) as each P(l) becomes known, so
      ! only the rates out of one bin are held at a time.
      !
      ! Validity: the rates hold at any bin width.  Summed over u, every bin
      ! l < nT absorbs the power 4 pi radiation_absorption(lambda, Cabs,
      ! Jfield) to rounding; photons that would carry the grain past the
      ! lower edge of the top bin are assigned to the top bin (eq. 16, which
      ! counts their energy, where GD89 eq. (2.6) counted them as photons).
      ! The top bin has no upward transition, so the enthalpy window must
      ! leave P(nT) negligible.  The steady state then emits
      ! 4 pi sum_(u>=2) P(u) [kappB(u) - kappCMB] = (1 - P(nT)) times that
      ! power, an identity of the recursion.  What finite bins still
      ! approximate is the uniform spread within a bin, the cooling
      ! difference quotient and the representative energy H_u of a bin (not
      ! DL01's arithmetic center; see enthalpy_bins), so the
      ! emitted spectrum's shape must be checked by refining the enthalpy
      ! grid.  A field that absorbs nothing leaves
      ! P(1) = 1.
      real(wp), intent(in)    :: lambda(:), Cabs(:), Jfield(:)
      real(wp), intent(in)    :: T(:), kappB(:), H(:)
      real(wp), intent(inout) :: P(:), lnP(:)
      real(wp), optional, intent(in) :: kappCMB

      type(absorbed_power_t) :: g
      real(wp) :: edge(0:size(T)), dH(size(T))   ! edges and widths of the enthalpy bins [erg]
      real(wp) :: power(size(T))                 ! dH_l (H_u - H_l) A(u, l)
      real(wp) :: G_l(size(T)), G_below(size(T)) ! upward_absorbed_power, for l and l-1
      real(wp) :: gain(size(T))                  ! rate into bin j or above from below
      real(wp) :: kappB_low, cooling, rate, scale, sumP
      integer  :: nT, first, last, l, u, utop
      logical  :: absorbs, have_below

      nT  = size(T)
      P   = 0.0_wp
      lnP = -1.0e100_wp

      call radiation_support(lambda, Jfield, first, last)
      absorbs = first > 0 .and. last > first .and. nT >= 2
      if (absorbs) then
         call absorbed_power_spectrum(lambda, Cabs, Jfield, first, last, g)
         absorbs = g%F0(g%m) > 0.0_wp
      end if
      if (.not. absorbs) then
         ! Without absorbed photons the normalized stationary state is the
         ! lowest enthalpy bin, not an identically zero probability vector.
         P(1)   = 1.0_wp
         lnP(1) = 0.0_wp
         return
      end if

      kappB_low = 0.0_wp
      if (present(kappCMB)) kappB_low = kappCMB
      call enthalpy_bins(H, edge, dH)

      gain       = 0.0_wp
      have_below = .false.
      P(1)       = 1.0_wp
      do l = 1, nT
         if (l > 1) then
            cooling = FOURPI * (kappB(l) - kappB_low) / (H(l) - H(l-1))
            if (cooling > 0.0_wp) P(l) = gain(l) / cooling
            if (P(l) > 1.0e50_wp) then
               scale = P(l)
               P(1:l)       = P(1:l) / scale
               gain(l+1:nT) = gain(l+1:nT) / scale
            end if
         end if
         if (l == nT) exit
         if (P(l) == 0.0_wp) then
            have_below = .false.
            cycle
         end if

         call upward_absorbed_power(g, l, nT, edge, dH(l), G_below, G_l, have_below, power, utop)

         rate = 0.0_wp
         do u = utop, l+1, -1
            rate    = rate + max(power(u), 0.0_wp) / (dH(l) * (H(u) - H(l)))
            gain(u) = gain(u) + rate * P(l)
         end do
      end do

      sumP = sum(P)
      if (sumP > 0.0_wp) then
         P = P / sumP
         !--- P is zero at every temperature the grain does not reach, and
         !--- log(0) raises a divide-by-zero (fatal under -fpe0).  lnP is
         !--- only ever compared against lnP_crit, so the finite sentinel
         !--- set above already carries "unreachable"; leave it in place.
         where (P > 0.0_wp) lnP = log(P)
      end if
   end subroutine calc_P


   pure subroutine enthalpy_bins(H, edge, dH)
      ! Bin u is [E_u,min, E_u,max] = [edge(u-1), edge(u)], with each inner
      ! edge at the geometric mean sqrt(H_u H_(u+1)) of adjacent enthalpies and
      ! the two outer edges one half step beyond the end points, so the width
      ! dH_u agrees with GD89's H_u ln(H_(u+1)/H_(u-1))/2 to second order in
      ! the step.
      !
      ! Approximation: the representative energy of bin u is the grid enthalpy
      ! H_u, at which T(u), kappB(u) and the cooling difference quotient are
      ! defined, and H_u - H_l is the energy of a transition.  DL01 Sec. 4.1
      ! instead takes E_u = (E_u,min + E_u,max)/2.  On a grid given in advance
      ! these cannot both hold with contiguous bins unless it is uniform; the
      ! geometric edges center H_u in ln H.  With r- = H_u/H_(u-1) and
      ! r+ = H_(u+1)/H_u, the arithmetic center is
      !    H_u (r-^(-1/2) + r+^(1/2))/2
      !      = H_u [1 + (ln r+ - ln r-)/4 + (ln r)^2/8 + ...],
      ! where the first term vanishes on a uniform ln H grid and is of second
      ! order where the spacing in ln H varies smoothly, as it does on H(T).
      ! The relative offset (ln r)^2/8 is 1.2e-5 at r = 1.01, 1.1e-3 at
      ! r = 1.1, 4.2e-3 at r = 1.2 and 2.1e-2 at r = 1.5.  It leaves the energy
      ! budget exact (absorption and cooling use the same H), shifts each
      ! rate by a relative amount of that order, and falls quadratically when
      ! the enthalpy grid is refined; that refinement check (see calc_P) is
      ! what bounds it for a given window.
      real(wp), intent(in)  :: H(:)
      real(wp), intent(out) :: edge(0:), dH(:)
      integer :: l, nT

      nT = size(H)
      edge(0) = H(1) * sqrt(H(1) / H(2))
      do l = 1, nT-1
         edge(l) = sqrt(H(l) * H(l+1))
      end do
      edge(nT) = H(nT) * sqrt(H(nT) / H(nT-1))

      ! The widths edge(l) - edge(l-1) from the enthalpy differences, which
      ! are exact, rather than from the difference of two edges, which loses
      ! the digits of H/dH on a narrow window.
      dH(1) = sqrt(H(1) / H(2)) * (H(2) - H(1))
      do l = 2, nT-1
         dH(l) = sqrt(H(l)) * (H(l+1) - H(l-1)) / (sqrt(H(l+1)) + sqrt(H(l-1)))
      end do
      dH(nT) = sqrt(H(nT) / H(nT-1)) * (H(nT) - H(nT-1))
   end subroutine enthalpy_bins


   subroutine upward_absorbed_power(g, l, nT, edge, dH_l, G_below, G_l, have_below, power, utop)
      ! Photon absorption out of enthalpy bin l: power(u) = dH_l (H_u - H_l)
      ! A(u, l) for u = l+1 .. utop, with A(u, l) the transition rate [s^-1] of
      ! Draine & Li (2001, ApJ 551, 807) eqs. (15)-(24), (16) and (28); no
      ! photon of the field reaches a bin above utop.
      !
      ! With g(E) dE = 4 pi Cabs J_lambda dlambda, the power absorbed per unit
      ! photon energy, eq. (15) is
      !    power(u) = int Phi(E) g(E) dE,
      ! where Phi is a trapezoid of slopes +-1 (eqs. 17-24): it rises from
      ! W1 = E_u,min - E_l,max to W2 = W1 + min(dH_l, dH_u), is flat to
      ! W3 = W1 + max(dH_l, dH_u) and falls to W4 = E_u,max - E_l,min.  Such a
      ! trapezoid is the second difference of ramps, so with
      !    G(x) = int_0^x (x - E) g(E) dE = x F0(x) - F1(x)
      ! the integral is exactly
      !    power(u) = G(W4) - G(W3) - G(W2) + G(W1).
      ! W1 and {W2, W3} and W4 are edge(k) - edge(l) and edge(k) - edge(l-1)
      ! at k = u-1, u.  G_l(k) = G(edge(k) - edge(l)) serves bin l here and
      ! bin l+1 next (as its G_below), one evaluation for each pair of bins.
      !
      ! Eq. (16): the top bin nT takes every photon that carries the grain past
      ! its lower edge, with weight E - W1 up to Wc = W1 + dH_l and dH_l
      ! beyond: G(W1) - G(Wc) + dH_l F0(infinity).  Eq. (28): photons E < dH_l
      ! leave the part (dH_l - E)/dH_l of bin l inside bin l; that power,
      ! G(dH_l), is added to l -> l+1.  Summed over u these weights are dH_l at
      ! every E > 0, so each bin l < nT absorbs the whole power,
      ! 4 pi radiation_absorption(lambda, Cabs, Jfield).
      !
      ! Rounding: the second difference loses the digits of E^2/(dH_l dH_u).
      ! Where dH_l is below NARROW times the softest photon energy, the
      ! differences G(edge(k) - edge(l-1)) - G(edge(k) - edge(l)) are integrated
      ! over their own interval instead (absorbed_power_step).
      type(absorbed_power_t), intent(in) :: g
      integer,  intent(in)    :: l, nT
      real(wp), intent(in)    :: edge(0:), dH_l
      real(wp), intent(inout) :: G_below(:), G_l(:)
      logical,  intent(inout) :: have_below         ! G_below holds G(edge(k) - edge(l-1))
      real(wp), intent(out)   :: power(:)
      integer,  intent(out)   :: utop

      real(wp), parameter :: NARROW = 1.0e-5_wp
      real(wp) :: x(nT), F0(nT), step(nT)
      integer  :: k, u, kmax

      ! the highest bin some photon reaches: edge(utop-1) - edge(l) < E_max
      utop = l + 1
      do while (utop < nT)
         if (edge(utop) - edge(l) >= g%E(g%m)) exit
         utop = utop + 1
      end do
      kmax = min(utop, nT-1)

      if (dH_l < NARROW * g%E(1)) then
         do k = l, kmax
            x(k) = edge(k) - edge(l)
         end do
         ! step(l) = 0: no photon is softer than dH_l
         call absorbed_power_step(g, kmax-l+1, x(l:kmax), dH_l, step(l:kmax))
         do u = l+1, kmax
            power(u) = step(u) - step(u-1)
         end do
         if (utop == nT) power(nT) = dH_l * g%F0(g%m) - step(nT-1)
         have_below = .false.
         return
      end if

      if (.not. have_below) then
         x(l) = dH_l
         do k = l+1, kmax
            x(k) = edge(k) - edge(l-1)
         end do
         call absorbed_power_below(g, kmax-l+1, x(l:kmax), F0(l:kmax), G_below(l:kmax))
      end if
      G_l(l) = 0.0_wp
      if (kmax > l) then
         ! up to nT-1: bin l+1, whose photons reach farther, uses them as G_below
         do k = l+1, nT-1
            x(k) = edge(k) - edge(l)
         end do
         call absorbed_power_below(g, nT-1-l, x(l+1:nT-1), F0(l+1:nT-1), G_l(l+1:nT-1))
      end if

      do u = l+1, kmax
         power(u) = (G_below(u) - G_below(u-1)) - (G_l(u) - G_l(u-1))
      end do
      if (utop == nT) power(nT) = G_l(nT-1) - G_below(nT-1) + dH_l * g%F0(g%m)
      power(l+1) = power(l+1) + G_below(l)

      do k = l+1, nT-1
         G_below(k) = G_l(k)
      end do
      have_below = .true.
   end subroutine upward_absorbed_power


   subroutine absorbed_power_step(g, n, x, d, step)
      ! step = G(x+d) - G(x) = d F0(x) + int_x^(x+d) (x + d - E) g dE at
      ! x(1) <= x(2) <= ... [erg], for a d far below the photon energies.  The
      ! integral is formed over [x, x+d] itself, in parts that end at the
      ! samples of the spectrum (its two ends among them, outside of which
      ! g = 0).  On a part [p, q] with t = ln(q/p) and y = y_p + k ln(E/p),
      !    int_p^q g dE         = 4 pi (y_p + k t/2) t,
      !    int_p^q (q - E) g dE = 4 pi p {y_p [t (e^t - 1) - phi]
      !                                   + k [t^2 (e^t - 1)/2 - psi]}
      ! with phi and psi of exponential_remainders.
      type(absorbed_power_t), intent(in) :: g
      integer,  intent(in)  :: n
      real(wp), intent(in)  :: x(n), d
      real(wp), intent(out) :: step(n)

      real(wp) :: top, below, upper, t, y, grow, phi, psi
      integer  :: i, j, s

      i = 1
      do j = 1, n
         top = x(j) + d
         if (top <= g%E(1)) then
            step(j) = 0.0_wp
            cycle
         end if
         if (x(j) >= g%E(g%m)) then
            step(j) = d * g%F0(g%m)
            cycle
         end if

         do while (x(j) >= g%E(i+1))
            i = i + 1
         end do
         below   = max(x(j), g%E(i))
         t       = log(below / g%E(i))
         y       = g%y(i) + g%slope(i) * t
         step(j) = d * (g%F0(i) + FOURPI * (g%y(i) + 0.5_wp * g%slope(i) * t) * t)

         s = i
         do
            upper = min(top, g%E(s+1))
            grow  = (upper - below) / below
            t     = log_one_plus(grow)
            call exponential_remainders(t, phi, psi)
            step(j) = step(j) &
                      + FOURPI * below * (y * (t * grow - phi) &
                                          + g%slope(s) * (0.5_wp * t * t * grow - psi)) &
                      + (top - upper) * FOURPI * (y + 0.5_wp * g%slope(s) * t) * t
            if (upper >= top .or. s+1 == g%m) exit
            s     = s + 1
            below = upper
            y     = g%y(s)
         end do
      end do
   end subroutine absorbed_power_step


   subroutine absorbed_power_below(g, n, x, F0, ramp)
      ! F0(x) = int_0^x g dE and, on request, ramp = G(x) = int_0^x (x - E) g dE
      ! = x F0(x) - F1(x), F1(x) = int_0^x E g dE, at the photon energies
      ! x(1) <= x(2) <= ... [erg].  Closed forms inside a segment of the sampled
      ! spectrum (y linear in ln E, with t = ln(x/E_i)):
      !    F0 = F0_i + 4 pi (y_i + k t/2) t,
      !    F1 = F1_i + 4 pi E_i [y_i (e^t - 1) + k (t e^t - (e^t - 1))].
      type(absorbed_power_t), intent(in) :: g
      integer,  intent(in)  :: n
      real(wp), intent(in)  :: x(n)
      real(wp), intent(out) :: F0(n)
      real(wp), intent(out), optional :: ramp(n)

      real(wp) :: ratio(n), t(n), grow
      integer  :: seg(n), i, j, n1, n2

      ! x(n1:n2) lie inside the field support
      n1 = 1
      do while (n1 <= n)
         if (x(n1) >= g%E(1)) exit
         n1 = n1 + 1
      end do
      n2 = n1 - 1
      i  = 1
      do j = n1, n
         if (x(j) >= g%E(g%m)) exit
         do while (x(j) >= g%E(i+1))
            i = i + 1
         end do
         seg(j) = i
         n2     = j
      end do

      do j = n1, n2
         ratio(j) = x(j) / g%E(seg(j))
      end do
      do j = n1, n2
         t(j) = log(ratio(j))
      end do
      do j = n1, n2
         i     = seg(j)
         F0(j) = g%F0(i) + FOURPI * (g%y(i) + 0.5_wp * g%slope(i) * t(j)) * t(j)
      end do
      F0(1:n1-1) = 0.0_wp
      F0(n2+1:n) = g%F0(g%m)

      if (.not. present(ramp)) return
      do j = n1, n2
         i       = seg(j)
         grow    = ratio(j) - 1.0_wp
         ramp(j) = x(j) * F0(j) - (g%F1(i) + FOURPI * g%E(i) * &
                   (g%y(i) * grow + g%slope(i) * (t(j) * ratio(j) - grow)))
      end do
      ramp(1:n1-1) = 0.0_wp
      do j = n2+1, n
         ramp(j) = x(j) * g%F0(g%m) - g%F1(g%m)
      end do
   end subroutine absorbed_power_below


   subroutine absorbed_power_spectrum(lambda, Cabs, Jfield, first, last, g)
      ! The absorbed power per unit photon energy on the field support, in
      ! ascending photon energy E_n = hc/lambda: g(E) dE = 4 pi y d(ln E),
      ! y = Cabs J_lambda lambda, linear in ln(E) between samples -- the
      ! interpolant of radiation_absorption's logarithmic trapezoid.  The
      ! segment widths tau_n in ln(E) are taken from the sample energies
      ! themselves, ln(1 + relative step), the scale on which every
      ! photon energy inside a segment is placed (absorbed_power_below); the total
      ! power then agrees with radiation_absorption to the rounding of its
      ! widths.  Stores the slopes dy/d(ln E) and the cumulants
      ! F0(E_n) = int_0^E_n g dE and F1(E_n) = int_0^E_n E g dE.
      real(wp), intent(in) :: lambda(:), Cabs(:), Jfield(:)
      integer,  intent(in) :: first, last
      type(absorbed_power_t), intent(out) :: g
      real(wp) :: tau, phi, psi
      integer  :: n, k
      g%m = last - first + 1
      allocate(g%E(g%m), g%y(g%m), g%slope(g%m), g%F0(g%m), g%F1(g%m))
      do n = 1, g%m
         k = last - n + 1
         g%E(n) = hc / lambda(k)
         g%y(n) = Cabs(k) * Jfield(k) * lambda(k)
      end do
      g%F0(1) = 0.0_wp
      g%F1(1) = 0.0_wp
      g%slope(g%m) = 0.0_wp
      do n = 1, g%m - 1
         tau = log_one_plus((g%E(n+1) - g%E(n)) / g%E(n))
         g%slope(n) = (g%y(n+1) - g%y(n)) / tau
         call exponential_remainders(tau, phi, psi)
         g%F0(n+1) = g%F0(n) + FOURPI * (g%y(n) + 0.5_wp * g%slope(n) * tau) * tau
         g%F1(n+1) = g%F1(n) + FOURPI * g%E(n) * &
            (g%y(n) * (phi + tau) + g%slope(n) * (psi + 0.5_wp * tau * tau))
      end do
   end subroutine absorbed_power_spectrum


   pure function log_one_plus(x) result(r)
      ! ln(1 + x) for x >= 0, as ln(u) x / (u - 1) with u = 1 + x, which
      ! cancels the rounding of u (accurate to a few ulps at any x).
      real(wp), intent(in) :: x
      real(wp) :: r, u
      u = 1.0_wp + x
      if (u == 1.0_wp) then
         r = x
      else
         r = log(u) * x / (u - 1.0_wp)
      end if
   end function log_one_plus


   pure subroutine exponential_remainders(t, phi, psi)
      ! phi = e^t - 1 - t = sum_(k>=2) t^k/k! and
      ! psi = t e^t - (e^t - 1) - t^2/2 = sum_(k>=3) (k-1) t^k/k!  for t >= 0.
      ! Below t = 0.3 both are summed as series, truncated where the next
      ! term is under 1e-17 of the sum; above it the closed forms lose to
      ! cancellation at most a factor 40 in relative rounding (psi at 0.3).
      real(wp), intent(in)  :: t
      real(wp), intent(out) :: phi, psi
      real(wp) :: term, e
      integer  :: k, n
      if (t < 0.3_wp) then
         ! highest power kept; psi, whose sum starts at t^3, sets it
         if (t < 1.0e-4_wp) then
            n = 6
         else if (t < 1.0e-3_wp) then
            n = 7
         else if (t < 1.0e-2_wp) then
            n = 9
         else if (t < 0.1_wp) then
            n = 12
         else
            n = 15
         end if
         term = 0.5_wp * t * t
         phi = term
         psi = 0.0_wp
         do k = 3, n
            term = term * t * INV_INTEGER(k)
            phi = phi + term
            psi = psi + real(k - 1, wp) * term
         end do
      else
         e = exp(t)
         phi = e - 1.0_wp - t
         psi = t * e - (e - 1.0_wp) - 0.5_wp * t * t
      end if
   end subroutine exponential_remainders

end module p_sub
