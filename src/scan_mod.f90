module scan_mod
!------------------------------------------------------------------------------
! Single-run (albedo, asymmetry-factor) scan.
!
! Implements the reweighting algorithm of Seon 2010, PKAS, 25, 177:
! photons are tracked with one simulated asymmetry factor g0 (= par%hgg) and an
! immortal/continuous-absorption forward pass, while per-(a,g) weights are
! accumulated so that one simulation yields the scattered image for a whole grid
! of albedos and asymmetry factors at once:
!
!     scatt(x, y, a, g)     a = scan_alist(1:scan_na)   (default 0.1..1.0)
!                           g = scan_glist(1:scan_ng)   (default 0.0..0.9)
!
! Per scattering event k:
!   albedo:  Aalb(ia) <- a_ia    * Aalb(ia)        => Aalb(ia) = a_ia^k
!   g     :  Wg(ig)   <- [Phi(mu|g_ig)/Phi(mu|g0)] * Wg(ig)   (paper eq. 2)
! The Aalb update happens before the peel-off (so the peel at scattering k sees
! a^k); the Wg update happens after the actual scattering cosine mu is sampled
! (so the peel at scattering k sees the previous k-1 actual scatters).
!
! MoCafe is pure MPI with a single photon in flight per rank, so the
! photon accumulators below are safe as module-level state (no OpenMP-within-photon).
!------------------------------------------------------------------------------
  use define
  use utility, only : is_finite
  implicit none
  public

  !--- .true. while a tau scan waits for the realized reference depth;
  !--- scan_tau_use_homo: the reference measure is tauhomo (else taumax)
  logical :: scan_tau_pending = .false.
  logical :: scan_tau_use_homo = .false.
  !--- scan grids (filled by scan_setup)
  integer       :: scan_na = 0
  integer       :: scan_ng = 0
  real(kind=wp) :: scan_g0 = 0.0_wp
  real(kind=wp) :: scan_alist(MAX_SCAN) = 0.0_wp
  real(kind=wp) :: scan_glist(MAX_SCAN) = 0.0_wp

  !--- polychromatic optical-depth (tau) scan grids (Jonsson 2006, eqs. 29-32)
  integer       :: scan_nt = 0
  real(kind=wp) :: scan_taumax_ref = 0.0_wp        ! simulated reference taumax (s = 1)
  !--- tau axis: the MAX_SCAN input depths plus one slot for the inserted
  !--- reference slice
  real(kind=wp) :: scan_tlist(MAX_SCAN+1) = 0.0_wp   ! target taumax values
  real(kind=wp) :: scan_s(MAX_SCAN+1)     = 1.0_wp   ! s_t = tlist / taumax_ref

  !--- accumulators for each photon (reset at each photon birth)
  real(kind=wp) :: scan_Aalb(MAX_SCAN) = 1.0_wp
  real(kind=wp) :: scan_Wg(MAX_SCAN)   = 1.0_wp
  real(kind=wp) :: scan_Wtau(MAX_SCAN+1) = 1.0_wp

  !--- carrier for each segment: the free-path optical depth tau_k just drawn for the
  !--- segment leading to the current scattering (set by run_simulation, read by
  !--- the scan scatter routine and by scatter_dust_lines).  Only meaningful when
  !--- par%use_tau_list or mochii_all_lines is .true.
  real(kind=wp) :: scan_tau_step = 0.0_wp

contains
  !---------------------------------------------------------------------------
  !--- 4*pi * Phi(mu|g) for the Henyey-Greenstein phase function.
  !--- The 4*pi factor cancels in the Wg ratio; for peel-off divide by fourpi.
  pure function hg_kernel(mu, g) result(p)
    implicit none
    real(kind=wp), intent(in) :: mu, g
    real(kind=wp) :: p
    p = (1.0_wp - g*g) / (1.0_wp + g*g - 2.0_wp*g*mu)**1.5_wp
  end function hg_kernel

  !---------------------------------------------------------------------------
  subroutine scan_setup()
    implicit none
    integer :: i
    real(kind=wp) :: tau_ref

    scan_g0 = par%hgg

    !--- scan reference optical depth: follow the grid-normalization choice
    !--- (taumax takes precedence, else tauhomo), so tau_list is expressed in
    !--- the same measure that normalizes the medium (cf. grid_create).
    if (par%taumax > 0.0_wp) then
       tau_ref = par%taumax
    else if (par%tauhomo > 0.0_wp) then
       tau_ref = par%tauhomo
    else
       tau_ref = 0.0_wp
    endif

    !--- albedo / asymmetry-factor lists
    if (par%use_ag_list) then
       !--- albedo list: use finite entries verbatim, else default 0.1..1.0
       scan_na = count(is_finite(par%albedo_list))
       if (scan_na > 0) then
          scan_alist(1:scan_na) = pack(par%albedo_list, is_finite(par%albedo_list))
       else
          scan_na = 10
          do i = 1, scan_na
             scan_alist(i) = 0.1_wp * real(i, wp)        ! 0.1, 0.2, ..., 1.0
          enddo
       endif

       !--- asymmetry list: use finite entries verbatim, else default 0.0..0.9
       scan_ng = count(is_finite(par%hgg_list))
       if (scan_ng > 0) then
          scan_glist(1:scan_ng) = pack(par%hgg_list, is_finite(par%hgg_list))
       else
          scan_ng = 10
          do i = 1, scan_ng
             scan_glist(i) = 0.1_wp * real(i-1, wp)      ! 0.0, 0.1, ..., 0.9
          enddo
       endif
    else
       !--- (a,g) axes collapse to the single simulated (albedo, g0).
       !--- This lets the tau scan run on its own as scatt(x,y,1,1,tau).
       scan_na = 1; scan_alist(1) = par%albedo
       scan_ng = 1; scan_glist(1) = par%hgg
    endif

    !--- polychromatic optical-depth (tau) list.  The measure follows the
    !--- normalization choice of the input (taumax, else tauhomo, else the
    !--- realized taumax); its value is the realized depth of the medium
    !--- actually transported (a direct clump opacity overrides a target),
    !--- known only after the medium is built: scan_tau_reference_realized
    !--- (called by main after the grid) fills the list and the scalings.
    if (par%use_tau_list) then
       scan_tau_pending = .true.
       scan_tau_use_homo = .not. (par%taumax > 0.0_wp) .and. par%tauhomo > 0.0_wp
    else
       scan_nt         = 1
       scan_taumax_ref = tau_ref
       scan_tlist(1)   = tau_ref
       scan_s(1)       = 1.0_wp
    endif
  end subroutine scan_setup

  !---------------------------------------------------------------------------
  !--- the tau list, the reference slice and the scalings s = tau/tau_ref
  !--- for the reference depth tau_ref > 0
  subroutine scan_tau_lists(tau_ref)
    implicit none
    real(kind=wp), intent(in) :: tau_ref
    logical :: have_ref
    scan_taumax_ref = tau_ref
    scan_nt = count(is_finite(par%tau_list))
    if (scan_nt > 0) then
       scan_tlist(1:scan_nt) = pack(par%tau_list, is_finite(par%tau_list))
    else
       !--- default: sqrt(2)-spaced tau/taumax in [0.5, 2] about the reference
       scan_nt = 5
       scan_tlist(1) = 0.5_wp       * scan_taumax_ref
       scan_tlist(2) = sqrt(0.5_wp) * scan_taumax_ref
       scan_tlist(3) = 1.0_wp       * scan_taumax_ref
       scan_tlist(4) = sqrt(2.0_wp) * scan_taumax_ref
       scan_tlist(5) = 2.0_wp       * scan_taumax_ref
    endif
    !--- every requested depth keeps its own label and scaling; an entry equal
    !--- to the reference (in binary64) is the reference slice (scaling 1 by
    !--- construction), else the reference is appended in the slot reserved
    !--- beyond the input capacity (bit-identical to a single run; physically
    !--- the simulated medium).
    scan_s(1:scan_nt) = scan_tlist(1:scan_nt) / scan_taumax_ref
    have_ref = any(scan_tlist(1:scan_nt) == scan_taumax_ref)
    if (.not. have_ref) then
       scan_nt = scan_nt + 1
       scan_tlist(scan_nt) = scan_taumax_ref
       scan_s(scan_nt)     = 1.0_wp
    endif
  end subroutine scan_tau_lists

  !---------------------------------------------------------------------------
  !--- after the grid is built: the tau scan takes the realized depth of the
  !--- medium in the measure of the input (par%taumax or par%tauhomo, which
  !--- every grid builder sets to the realized values) as its reference.  A
  !--- medium with no depth stops.
  subroutine scan_tau_reference_realized()
    use mpi
    implicit none
    integer :: ierr
    real(kind=wp) :: tau_ref
    if (.not. (par%use_tau_list .and. scan_tau_pending)) return
    if (scan_tau_use_homo) then
       tau_ref = par%tauhomo
    else
       tau_ref = par%taumax
    endif
    if (.not. (tau_ref > 0.0_wp)) then
       if (mpar%p_rank == 0) write(*,'(a)') &
          'ERROR: par%use_tau_list needs a medium with a positive optical depth (realized reference is 0).'
       flush(6)
       call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
    endif
    call scan_tau_lists(tau_ref)
    scan_tau_pending = .false.
    if (mpar%p_rank == 0) then
       write(*,'(a,i0,a)')   'Scan: tau = ', scan_nt, ' optical-depth values (Jonsson 2006)'
       write(*,'(3a,es12.5,a)') 'Scan: reference ', merge('tauhomo', 'taumax ', scan_tau_use_homo), &
          ' = ', scan_taumax_ref, ' (realized depth of the medium)'
       write(*,'(a,10f8.3)') 'Scan: tau_list = ', scan_tlist(1:min(scan_nt,10))
       write(*,'(a,10f8.3)') 'Scan: tau/tau0 = ', scan_s(1:min(scan_nt,10))
       if (any(scan_s(1:scan_nt) < 0.5_wp) .or. any(scan_s(1:scan_nt) > 3.0_wp)) write(*,'(a)') &
          'Scan: WARNING - some tau/taumax outside [0.5,3]; variance grows away from the reference (Jonsson Fig.1).'
    endif
  end subroutine scan_tau_reference_realized

  !---------------------------------------------------------------------------
  subroutine scan_reset_photon()
    implicit none
    scan_Aalb(1:scan_na) = 1.0_wp
    scan_Wg(1:scan_ng)   = 1.0_wp
    scan_Wtau(1:scan_nt) = 1.0_wp
  end subroutine scan_reset_photon

  !---------------------------------------------------------------------------
  !--- Advance the weight for each tau by one free-path segment of optical depth tau
  !--- (drawn at the reference): Wtau(it) <- s_it * exp((1-s_it)*tau) * Wtau(it).
  !--- Jonsson 2006, eq. 31; the forced first segment uses the same factor because
  !--- the (1-e^{-tau^e}) normalization cancels (see POLYCHROMATIC_TAU_SCAN_PLAN.md).
  subroutine scan_step_tau(tau)
    implicit none
    real(kind=wp), intent(in) :: tau
    integer :: it
    do it = 1, scan_nt
       scan_Wtau(it) = scan_Wtau(it) * scan_s(it) * exp((1.0_wp - scan_s(it)) * tau)
    enddo
  end subroutine scan_step_tau
  !---------------------------------------------------------------------------
end module scan_mod
