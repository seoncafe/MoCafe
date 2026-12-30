module raytrace_amr_mod
!---------------------------------------------------------------------------
! AMR octree raytrace for MoCafe (dust-only), ported from
! LaRT_v2.00/raytrace_amr.f90 with all Lyman-alpha handling stripped.
!
!   Positions and path lengths are in CODE UNITS; amr_grid%rhokap(il) is the
!   grey dust opacity per code unit, so tau = rhokap*ds is dimensionless.
!   A ray goes from leaf to leaf with ray_walk_start, ray_walk_segment and
!   ray_walk_cross of octree_mod.
!
! Bound to the raytrace_to_tau / raytrace_to_edge procedure pointers for
! grid_type='amr'; scattering and peeling-off are SHARED with the Cartesian
! dust path (dust scattering is leaf-independent).  See
! docs/MoCafe_amr.tex. The octree has open boundaries; the holes of the leaf
! file are filled with leaves of an empty medium (zero opacity).
!---------------------------------------------------------------------------
  use octree_mod
  use jtally_mod, only : jt_on, jt_first, jt_edge_cell, jt_step_cell
  implicit none
  private

  public :: raytrace_to_tau_amr
  public :: raytrace_to_edge_amr

  real(wp), parameter :: tau_huge = 745.2_wp  ! exp(-tau_huge) ~ 0 in double

contains

  !=========================================================================
  subroutine raytrace_to_tau_amr(photon, grid, tau_in)
    use define
    implicit none
    type(photon_type), intent(inout) :: photon
    type(grid_type),   intent(inout) :: grid   ! unused for AMR; interface conformance
    real(wp),          intent(in)    :: tau_in

    type(ray_walk_type) :: ray
    integer  :: il
    real(wp) :: tau, seg, rhokap
    !--- Lucy pathlength J tally for unforced flights (nscatt > 0); the forced
    !--- first flight is tallied analytically in raytrace_to_edge_amr.
    logical  :: do_tally

    do_tally = jt_on .and. photon%nscatt > 0

    il = photon%icell_amr
    if (il <= 0) then
      il = amr_find_leaf(photon%x, photon%y, photon%z)
      if (il <= 0) then
        photon%inside = .false.
        return
      end if
    end if

    call ray_walk_start(ray, il, photon%x, photon%y, photon%z, &
                        photon%kx, photon%ky, photon%kz)
    tau = 0.0_wp
    do while (photon%inside)
      call ray_walk_segment(ray, seg)
      rhokap = amr_grid%rhokap(ray%il)

      !--- the interaction point lies in this leaf
      if (tau + seg*rhokap >= tau_in) then
        if (rhokap > 0.0_wp) seg = (tau_in - tau)/rhokap
        if (do_tally) call jt_step_cell(photon, ray%il, seg)
        ray%t = ray%t + seg
        exit
      end if

      if (do_tally) call jt_step_cell(photon, ray%il, seg)
      tau = tau + seg*rhokap
      call ray_walk_cross(ray)
      if (ray%il <= 0) then
        photon%inside = .false.
        exit
      end if
      il = ray%il
    end do

    !--- the point where the flight stopped or left the box
    photon%x = ray%x0(1) + ray%t*ray%k(1)
    photon%y = ray%x0(2) + ray%t*ray%k(2)
    photon%z = ray%x0(3) + ray%t*ray%k(3)
    photon%icell_amr = il
  end subroutine raytrace_to_tau_amr

  !=========================================================================
  ! Integrate the dust optical depth from photon0 to the box edge.  photon0
  ! is read-only.  Bound to raytrace_to_edge for the peeling-off estimator.
  !=========================================================================
  subroutine raytrace_to_edge_amr(photon0, grid, tau)
    use define
    implicit none
    type(photon_type), intent(in)  :: photon0
    type(grid_type),   intent(in)  :: grid
    real(wp),          intent(out) :: tau

    type(ray_walk_type) :: ray
    integer  :: il
    real(wp) :: seg, rhokap
    !--- analytic first-flight J tally (jt_first): running exp(-s*tau).
    real(wp) :: jt_expo

    jt_expo = 1.0_wp
    tau     = 0.0_wp
    il      = photon0%icell_amr
    if (il <= 0) then
      il = amr_find_leaf(photon0%x, photon0%y, photon0%z)
      if (il <= 0) return
    end if

    call ray_walk_start(ray, il, photon0%x, photon0%y, photon0%z, &
                        photon0%kx, photon0%ky, photon0%kz)
    do
      call ray_walk_segment(ray, seg)
      rhokap = amr_grid%rhokap(ray%il)
      if (jt_first) call jt_edge_cell(photon0, ray%il, seg, rhokap, jt_expo)
      tau = tau + seg*rhokap
      if (tau >= tau_huge) return

      call ray_walk_cross(ray)
      if (ray%il <= 0) return
    end do
  end subroutine raytrace_to_edge_amr

end module raytrace_amr_mod
