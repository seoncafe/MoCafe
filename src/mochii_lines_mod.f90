module mochii_lines_mod
!------------------------------------------------------------------------------
! All transitions of a MoCHII emission file in one run (mochii_all_lines).
!
! Lines of similar dust cross section share one transport (a group).  The
! photon is launched from the mixture of the member emission maps,
! p_g(c) = (1/N_g) sum_l q_l(c), q_l the normalized leaf luminosity of line l,
! and travels with the smallest cross section C_0 of the group and the mean
! asymmetry factor g0 of the members.  The photon is not absorbed; each member
! line l carries its own weight w_l:
!
!   source     w_l  = (L_l/L_norm) q_l(c)/p_g(c) * nphotons/M_g
!   segment    w_l <- s e^{(1-s)tau} w_l,   s = C_l/C_0   (Jonsson 2006, eq. 31)
!   scattering w_l <- a_l w_l                              (before the peel)
!   direction  w_l <- Phi(mu|g_l)/Phi(mu|g0) w_l           (Seon 2010, eq. 2)
!
! tau is the free-path optical depth of the segment at C_0, the forced first
! flight included.  The peel-off of line l attenuates with exp(-(C_l/C_grid) tau),
! tau the grid optical depth to the observer; the grid carries the smallest
! cross section C_grid of all lines.  M_g, the photons of group g, is
! proportional to N_g, so that every line receives the photons of a run of its
! own; L_norm is the total luminosity of all lines.
!
! Grouping (group_lines).  Lines are taken in ascending cross section; a line
! joins the open group when all of the following hold, else it opens a group:
!   (1) ln(C_l/C_0) taumax_l <= par%line_group_tau   (default 1)
!       taumax_l = par%taumax C_l/C_grid, the realized center-to-edge depth.
!       The weight variance grows as exp(k (s-1)^2) over k scatterings, and
!       k ~ tau^2 in a thick medium, so (s-1) tau must stay of order one.
!   (2) C_l/C_0 <= par%line_group_smax               (default 2)
!       After a scattering the next interaction at C_0 is about s times less
!       likely than at C_l in a thin medium: multiply scattered light, which
!       dominates the faint outskirts, is sampled s times less often with s
!       times the weight.  (1) does not bound s when tau is small.
!   (3) eta_m N_g/s_m >= par%line_group_emin for every member m (default 1)
!       eta_m = 1/sum_c q_m^2/p_g is the effective sample fraction of the
!       mixture source; eta_m N_g >= 1 always holds, and eta_m N_g/s_m is the
!       efficiency of the multiply scattered light of line m against a run of
!       the line alone.
! The defaults come from tests on a 48^3 MoCHII cube (32 lines, 1640-21661 A,
! center-to-edge depths 0.01-16): images agreed with runs of each line alone,
! and no brightness range of any tested line was noisier than those runs at
! equal photons per line.  On the clump model of examples/mochii_all_lines
! (clumps two optical depths across at H-alpha) seven lines agreed with runs
! of each line alone within 1 percent in total flux and 4 percent in ring
! profiles, with smaller typical pixel errors at equal photons per line.
!------------------------------------------------------------------------------
  use define
  use, intrinsic :: iso_fortran_env, only: int64
  implicit none
  public

  integer :: nline  = 0
  integer :: ngroup = 0

  !--- lines, in the order of the emission file (blocks, then transitions)
  character(len=32), allocatable :: line_block(:)
  real(wp), allocatable :: line_wave(:)      ! vacuum wavelength [Angstrom]
  real(wp), allocatable :: line_lum(:)       ! line luminosity [erg/s]
  real(wp), allocatable :: line_cext(:)      ! dust C_ext/H at the line [cm^2]
  real(wp), allocatable :: line_albedo(:)
  real(wp), allocatable :: line_hgg(:)
  real(wp), allocatable :: line_s(:)         ! C_ext/C_grid
  integer,  allocatable :: line_group(:)     ! group of each line

  !--- groups: the lines of group g are group_line(group_first(g):group_last(g))
  integer,  allocatable :: group_line(:)
  integer,  allocatable :: group_first(:)
  integer,  allocatable :: group_last(:)
  real(wp), allocatable :: group_s0(:)       ! C_0/C_grid
  real(wp), allocatable :: group_g0(:)       ! simulated asymmetry factor
  integer(int64), allocatable :: group_id_last(:)   ! last photon id of the group

  !--- leaf luminosity of each line [erg/s] (nleaf, nline) and the cumulative
  !--- mixture distribution of each group (nleaf, ngroup); node shared
  real(wp), pointer :: line_leaf_lum(:,:) => null()
  real(wp), pointer :: group_cdf(:,:)     => null()

  !--- photon in flight (one per MPI rank)
  integer :: photon_group = 0
  real(wp), allocatable :: line_w(:)

contains
  !---------------------------------------------------------------------------
  !--- effective sample fractions eta_m = 1/sum_c q_m^2/p of the members m of
  !--- a trial group when the source is drawn from p = (1/N) sum_m q_m
  subroutine mixture_eta(members, eta)
    integer,  intent(in)  :: members(:)
    real(wp), intent(out) :: eta(:)
    real(wp), allocatable :: p(:)
    real(wp) :: q
    integer  :: m, c, nleaf

    !--- mixture distribution
    nleaf = size(line_leaf_lum, 1)
    allocate(p(nleaf))
    p = 0.0_wp
    do m = 1, size(members)
       p = p + line_leaf_lum(:,members(m))/line_lum(members(m))
    enddo
    p = p/size(members)

    !--- effective sample fraction of each member
    do m = 1, size(members)
       eta(m) = 0.0_wp
       do c = 1, nleaf
          if (p(c) <= 0.0_wp) cycle
          q      = line_leaf_lum(c,members(m))/line_lum(members(m))
          eta(m) = eta(m) + q*q/p(c)
       enddo
       eta(m) = 1.0_wp/eta(m)
    enddo
  end subroutine mixture_eta

  !---------------------------------------------------------------------------
  !--- Group the lines by the criteria (1)-(3) of the module header.
  !--- taumax_grid: realized center-to-edge depth at C_grid.  Rank 0 only.
  subroutine group_lines(taumax_grid)
    real(wp), intent(in) :: taumax_grid
    integer,  allocatable :: order(:), members(:)
    real(wp), allocatable :: eta(:)
    integer  :: i, j, l, n, key
    real(wp) :: s, tau_crit
    logical  :: accept

    !--- lines in ascending cross section (insertion sort; nline is small)
    allocate(order(nline), members(nline), eta(nline))
    order = [(i, i = 1, nline)]
    do i = 2, nline
       key = order(i)
       j   = i - 1
       do while (j >= 1)
          if (line_cext(order(j)) <= line_cext(key)) exit
          order(j+1) = order(j)
          j          = j - 1
       enddo
       order(j+1) = key
    enddo

    !--- greedy grouping.  Without dust (no grains or zero dust abundance) every
    !--- line escapes unscattered and only the source mixture matters:
    !--- criterion (3) with s = 1.
    allocate(group_first(nline), group_last(nline))
    ngroup         = 1
    group_first(1) = 1
    n              = 1
    members(1)     = order(1)
    do i = 2, nline
       l = order(i)

       !--- criteria (1) and (2)
       s        = 1.0_wp
       tau_crit = 0.0_wp
       if (.not. mochii_dust_free) then
          s        = line_cext(l)/line_cext(members(1))
          tau_crit = log(s)*taumax_grid*line_s(l)
       endif
       accept = tau_crit <= par%line_group_tau .and. s <= par%line_group_smax

       !--- criterion (3) for every member of the trial group
       if (accept) then
          members(n+1) = l
          call mixture_eta(members(1:n+1), eta(1:n+1))
          do j = 1, n + 1
             s = 1.0_wp
             if (.not. mochii_dust_free) s = line_cext(members(j))/line_cext(members(1))
             accept = accept .and. eta(j)*(n+1)/s >= par%line_group_emin
          enddo
       endif

       if (accept) then
          n = n + 1
       else
          group_last(ngroup)  = i - 1
          ngroup              = ngroup + 1
          group_first(ngroup) = i
          n                   = 1
          members(1)          = l
       endif
    enddo
    group_last(ngroup) = nline

    allocate(group_line(nline))
    group_line = order
  end subroutine group_lines
  !---------------------------------------------------------------------------
end module mochii_lines_mod
