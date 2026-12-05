module raytrace_clump_mod
!---------------------------------------------------------------------------
! Walks through the clumpy dust medium (par%grid_type = 'clump').
!
! The medium is a sphere of radius sphere_R (= par%rmax) centered on the
! origin that holds non-overlapping spherical clumps (radii cl_radius(:));
! between the clumps is vacuum.  Each clump has a grey dust opacity
! cl_rhokap(icl) (extinction per code length at the reference wavelength;
! the callers convert with photon%s_ext).
!
! Holder of a packet (photon%icell_clump):
!   > 0  the packet is inside that clump (a point on its closed surface
!        counts as inside);
!   = 0  the packet is between clumps.
! Membership of the domain is a separate test: a packet is in the domain
! while the forward distance to the sphere surface, sphere_exit_dist, is
! positive, that is for r < rmax and for r = rmax with r.k < 0.
!
! A ray is followed from its start point p0 along the unit direction k with
! the distance t from p0: every point of the walk is p0 + t k, so the chord
! of a clump comes from its two roots on one ray and does not carry the
! rounding of earlier steps.  A clump the ray has just left is skipped in
! the next search, and a containing clump or an inward start on a clump
! surface enters at distance zero.  Every chord is clipped at the sphere
! surface, so a clump that crosses rmax (clump_fully_inside = .false.) adds
! only its part inside the domain.
!
! Step limit.  A ray crosses each clump at most once, so a legitimate walk
! has at most 2 N_clumps + 1 segments; rounding at a point where two clumps
! touch can re-enter the clump just left along a vanishing chord, at most
! once for each contact.  The limit 4 N_clumps + 64 is a failure detector
! above both, not a truncation of a physical path: a walk that reaches it
! has met a geometry defect, and the run stops with the start point, the
! direction, the distance reached and the holder (clump_step_limit_stop).
!
! Geometry after MoCHII_v1.20/src/raytrace_clump.f90 (clump_ray_segment,
! 2026-12-04).
!---------------------------------------------------------------------------
  use define, only: wp, int64
  use clump_mod
  use jtally_mod, only: jt_first, jt_on, jt_edge_cell, jt_step_cell
  implicit none
  private

  public :: raytrace_to_tau_clump
  public :: raytrace_to_edge_clump
  public :: clump_depth_on_ray
  public :: clump_ray_segment
  public :: clump_walk_report

  integer(int64), parameter :: STEP_SLACK = 64_int64

contains

  !===========================================================================
  ! photon%icell/jcell/kcell from the position (the Cartesian indices serve
  ! the observer frame and the output only).
  !===========================================================================
  pure subroutine update_cell_idx(photon, grid)
  use define
  type(photon_type), intent(inout) :: photon
  type(grid_type),   intent(in)    :: grid
  photon%icell = max(1, min(grid%nx, floor((photon%x - grid%xmin)/grid%dx) + 1))
  photon%jcell = max(1, min(grid%ny, floor((photon%y - grid%ymin)/grid%dy) + 1))
  photon%kcell = max(1, min(grid%nz, floor((photon%z - grid%zmin)/grid%dz) + 1))
  end subroutine update_cell_idx

  integer(int64) function clump_step_limit() result(nmax)
  nmax = 4_int64*N_clumps + STEP_SLACK
  end function clump_step_limit

  !===========================================================================
  ! A walk that reached the step limit: report what reproduces it and stop
  ! the run (no legitimate ray reaches the limit; see the module header).
  !===========================================================================
  subroutine clump_step_limit_stop(kind, x0, y0, z0, kx, ky, kz, t, icl, nmax)
  use define, only: mpar
  use mpi
  character(len=*), intent(in) :: kind
  real(kind=wp),    intent(in) :: x0, y0, z0, kx, ky, kz, t
  integer(int64),   intent(in) :: icl, nmax
  integer :: ierr
  write(*,'(a,i0,3a,i0,a)') 'ERROR (rank ', mpar%p_rank, '): the clump ', kind, &
     ' walk reached its step limit (', nmax, ' segments)'
  write(*,'(a,3es24.16)')  '  start point : ', x0, y0, z0
  write(*,'(a,3es24.16)')  '  direction   : ', kx, ky, kz
  write(*,'(a,es24.16,a,i0)') '  distance    : ', t, '   holder clump: ', icl
  flush(6)
  call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
  end subroutine clump_step_limit_stop

  !===========================================================================
  ! Next segment of a ray.  The ray starts at (x0,y0,z0) with the unit
  ! direction (kx,ky,kz) [code length]; the walk has reached the distance t:
  !   icl      holder there (> 0 inside that clump, 0 between clumps);
  !   skip_icl the clump the ray has just left (0: none);
  !   t_left   forward distance still allowed (to the domain surface or to
  !            the cap of the walk);
  !   cap      the distance cap of the walk from (x0,y0,z0) (< 0: none).
  ! Returns icl_seg, the clump of the next segment (0 when the ray meets no
  ! clump within t_left), t_gap, the vacuum distance up to it (t_left when
  ! icl_seg = 0), and t_chord, the path inside it and inside the domain,
  ! clipped to t_left - t_gap.  A chord that ends within a relative 1e-6 of
  ! the allowed length, or that begins at the search point after t > 0
  ! (entry through the domain surface, or contact with the clump just
  ! left), is taken from real128 roots (clump_clipped_chord), so that no
  ! cut chord is the difference of two rounded distances.
  !===========================================================================
  subroutine clump_ray_segment(x0, y0, z0, t, kx, ky, kz, icl, skip_icl, t_left, &
                               cap, icl_seg, t_gap, t_chord)
  real(kind=wp),  intent(in)  :: x0, y0, z0, t, kx, ky, kz, t_left, cap
  integer(int64), intent(in)  :: icl, skip_icl
  integer(int64), intent(out) :: icl_seg
  real(kind=wp),  intent(out) :: t_gap, t_chord
  real(kind=wp) :: te, tx, ch, room
  logical       :: found, hit
  room = max(t_left, 0.0_wp)
  if (icl > 0_int64) then
     icl_seg = icl
     t_gap   = 0.0_wp
     call clump_roots(x0, y0, z0, kx, ky, kz, icl, te, tx, ch, hit)
     if (.not. hit) then
        t_chord = 0.0_wp                    ! outward start on the surface
     else if (te - t > 0.0_wp) then
        t_chord = ch                        ! entry still ahead: the whole chord
     else
        t_chord = max(tx - t, 0.0_wp)
     end if
  else
     call next_clump_on_ray(x0, y0, z0, t, kx, ky, kz, skip_icl, room, &
                            te, tx, t_chord, icl_seg, found)
     if (.not. found) then
        icl_seg = 0_int64
        t_gap   = room
        t_chord = 0.0_wp
        return
     end if
     t_gap = te
  end if
  if (t_gap + t_chord >= room*(1.0_wp - 1.0e-6_wp) .or. (t > 0.0_wp .and. t_gap <= 0.0_wp)) then
     !--- already cut at the domain surface and at the cap
     t_chord = clump_clipped_chord(x0, y0, z0, kx, ky, kz, icl_seg, cap)
  else
     t_chord = min(t_chord, max(room - t_gap, 0.0_wp))
  end if
  end subroutine clump_ray_segment

  !===========================================================================
  ! Walk to the optical depth tau_in (reference wavelength).  At the event
  ! the packet is inside the clump of the last segment: photon%x,y,z is the
  ! event point and photon%icell_clump that clump.  A flight that reaches
  ! the sphere surface leaves the packet on the surface, outside
  ! (photon%inside = .false.), with holder 0.
  !===========================================================================
  subroutine raytrace_to_tau_clump(photon, grid, tau_in)
  use define
  implicit none
  type(photon_type), intent(inout) :: photon
  type(grid_type),   intent(inout) :: grid
  real(kind=wp),     intent(in)    :: tau_in

  real(kind=wp)  :: x0, y0, z0, kx, ky, kz, t, t_in, t_sph, t_gap, t_chord, kap, tau, d_step
  integer(int64) :: icl, skip, icl_seg, nstep, nmax

  x0 = photon%x;   y0 = photon%y;   z0 = photon%z
  kx = photon%kx;  ky = photon%ky;  kz = photon%kz
  call domain_interval(x0, y0, z0, kx, ky, kz, t_in, t_sph)
  if (t_sph <= t_in) then
     photon%inside = .false.
     photon%icell_clump = 0
     return
  end if

  icl   = int(max(photon%icell_clump, 0), int64)
  if (t_in > 0.0_wp) icl = 0_int64      ! a start outside the domain: holder found at entry
  skip  = 0_int64
  tau   = 0.0_wp
  t     = t_in
  nstep = 0_int64
  nmax  = clump_step_limit()
  do
     nstep = nstep + 1_int64
     if (nstep > nmax) call clump_step_limit_stop('stopping', x0, y0, z0, kx, ky, kz, t, icl, nmax)
     if (t >= t_sph) then
        t = t_sph
        photon%inside = .false.
        photon%icell_clump = 0
        exit
     end if
     call clump_ray_segment(x0, y0, z0, t, kx, ky, kz, icl, skip, t_sph - t, &
                            -1.0_wp, icl_seg, t_gap, t_chord)
     if (icl_seg == 0_int64) then
        !--- no clump before the sphere surface: the flight leaves
        t = t_sph
        photon%inside = .false.
        photon%icell_clump = 0
        exit
     end if
     t   = t + t_gap
     kap = cl_rhokap(icl_seg)
     !--- an event needs dust on the segment: a transparent clump or a
     !--- zero-length chord passes even when tau_in = 0
     if (kap > 0.0_wp .and. t_chord > 0.0_wp .and. tau + t_chord*kap >= tau_in) then
        d_step = min(max((tau_in - tau)/kap, 0.0_wp), t_chord)
        if (jt_on .and. photon%nscatt >= 1) call jt_step_cell(photon, int(icl_seg), d_step)
        t = t + d_step
        photon%icell_clump = int(icl_seg)
        exit
     end if
     if (jt_on .and. photon%nscatt >= 1 .and. t_chord > 0.0_wp) call jt_step_cell(photon, int(icl_seg), t_chord)
     tau  = tau + t_chord*kap
     t    = t + t_chord
     skip = icl_seg
     icl  = 0_int64
  end do
  photon%x = x0 + t*kx
  photon%y = y0 + t*ky
  photon%z = z0 + t*kz
  call update_cell_idx(photon, grid)
  end subroutine raytrace_to_tau_clump

  !===========================================================================
  ! Optical depth (reference wavelength) from (x0,y0,z0) along the unit
  ! direction (kx,ky,kz), starting with the holder icl0, up to the sphere
  ! surface or up to the distance cap (cap < 0: no cap).
  !===========================================================================
  subroutine clump_depth_on_ray(x0, y0, z0, kx, ky, kz, icl0, cap, tau, emitter)
  real(kind=wp),  intent(in)  :: x0, y0, z0, kx, ky, kz, cap
  integer(int64), intent(in)  :: icl0
  real(kind=wp),  intent(out) :: tau
  type(photon_type), optional, intent(in) :: emitter
  real(wp) :: expo
  real(kind=wp)  :: t, t_in, t_end, t_gap, t_chord
  integer(int64) :: icl, skip, icl_seg, nstep, nmax

  expo = 1.0_wp
  tau   = 0.0_wp
  !--- the part of the ray inside the domain (a start outside it, e.g. on
  !--- the Cartesian box of a sightline map, enters at t_in) and before the cap
  call domain_interval(x0, y0, z0, kx, ky, kz, t_in, t_end)
  if (cap >= 0.0_wp) t_end = min(t_end, cap)
  if (t_end <= t_in) return
  icl   = max(icl0, 0_int64)
  if (t_in > 0.0_wp) icl = 0_int64      ! holder found at the domain entry
  skip  = 0_int64
  t     = t_in
  nstep = 0_int64
  nmax  = clump_step_limit()
  do
     nstep = nstep + 1_int64
     if (nstep > nmax) call clump_step_limit_stop('depth', x0, y0, z0, kx, ky, kz, t, icl, nmax)
     if (t >= t_end) exit
     call clump_ray_segment(x0, y0, z0, t, kx, ky, kz, icl, skip, t_end - t, &
                            cap, icl_seg, t_gap, t_chord)
     if (icl_seg == 0_int64) exit
     if (present(emitter) .and. t_chord > 0.0_wp) then
        call jt_edge_cell(emitter, int(icl_seg), t_chord, cl_rhokap(icl_seg), expo)
     endif
     tau  = tau + cl_rhokap(icl_seg)*t_chord
     t    = t + t_gap + t_chord
     skip = icl_seg
     icl  = 0_int64
  end do
  end subroutine clump_depth_on_ray

  !===========================================================================
  ! Optical depth from photon0 to the sphere surface along its direction
  ! (reference wavelength).  Bound to the raytrace_to_edge procedure pointer
  ! in clump mode (forced first flight and the shared peeling-off routines).
  !===========================================================================
  subroutine raytrace_to_edge_clump(photon0, grid, tau)
  use define
  implicit none
  type(photon_type), intent(in)  :: photon0
  type(grid_type),   intent(in)  :: grid
  real(kind=wp),     intent(out) :: tau
  if (jt_first) then
     call clump_depth_on_ray(photon0%x, photon0%y, photon0%z, photon0%kx, photon0%ky, photon0%kz, &
                            int(photon0%icell_clump, int64), -1.0_wp, tau, photon0)
  else
     call clump_depth_on_ray(photon0%x, photon0%y, photon0%z, photon0%kx, photon0%ky, photon0%kz, &
                            int(photon0%icell_clump, int64), -1.0_wp, tau)
  endif
  ! grid is intent(in) for the interface of the procedure pointer; the clump
  ! walk needs no grid lookups (the opacity lives in the clump arrays).
  if (.false.) tau = tau + grid%dx*0.0_wp
  end subroutine raytrace_to_edge_clump

  !===========================================================================
  ! Share of the sphere intersections evaluated in real128 (whole run).
  ! Collective.
  !===========================================================================
  subroutine clump_walk_report()
  use define, only: mpar
  use mpi
  implicit none
  integer        :: ierr
  integer(int64) :: counts(3), sums(3)
  call clump_root_counts(counts(1), counts(2), counts(3))
  call MPI_ALLREDUCE(counts, sums, 3, MPI_INTEGER8, MPI_SUM, MPI_COMM_WORLD, ierr)
  if (mpar%p_rank == 0) write(*,'(a,i0,a,i0,a,es10.3,a,i0,a,es10.3,a)') &
     ' CLUMP: sphere intersections ', sums(1), ', real128 residual ', sums(3), &
     ' (', real(sums(3), wp)/max(real(sums(1), wp), 1.0_wp), '), full real128 ', sums(2), &
     ' (', real(sums(2), wp)/max(real(sums(1), wp), 1.0_wp), ')'
  end subroutine clump_walk_report


end module raytrace_clump_mod
