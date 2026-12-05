module mrw_mod
!--- Modified Random Walk (MoCafe v2.00, Stage 8) for very optically thick
!--- cells (Min et al. 2009, A&A 497, 155; Robitaille 2010, A&A 520, A70).
!--- When a photon sits deep inside an optically thick cell, a normal walk
!--- takes O(tau^2) tiny scatter/absorb steps.  MRW replaces them with a single
!--- diffusion step to the surface of the largest sphere inscribed at the
!--- photon position: it samples the total path length travelled inside the
!--- sphere from the diffusion first-passage distribution, deposits that path
!--- into the J tally (Lucy energy estimator), and moves the photon to a random
!--- point on the sphere with a fresh isotropic direction.
!---
!--- Lucy energy passes support Cartesian grids, AMR leaves and spherical clumps. The
!--- opacity is taken at the photon wavelength (rho*kappa*s_ext).  Anisotropic
!--- scattering enters through the transport cross section (1-g)*sigma, the
!--- diffusion-limit similarity relation (Ishimaru 1978; Min et al. 2009, eq. 16).
  use define
  use random,       only : rand_number
  use jtally_mod,   only : jt_on, jt_step_cell, jt_eabs
  use cellinfo_mod, only : cell_id_of_photon, cell_rhokap
  use clump_mod, only: cl_x, cl_y, cl_z, cl_radius
  use mathlib, only: one_minus_exp
  use octree_mod,   only : amr_grid, amr_find_leaf
  implicit none
  private
  public :: setup_mrw, mrw_try_step, mrw_on
  public :: mrw_wall_distance, mrw_first_passage_y, mrw_move_to_sphere, mrw_exit_density

  public :: mrw_clump_surface, report_mrw_deposits
  integer(int64) :: surface_corrections = 0 ! Count of clump exit positions corrected on this rank.
  integer(int64) :: lucy_steps = 0          ! Count of accepted Lucy diffusion steps on this rank.
  real(wp) :: lucy_mrw_abs = 0.0_wp        ! Absorbed power from those steps [erg/s].
  logical :: mrw_on = .false.
  real(kind=wp) :: mrw_gamma = 2.0_wp        ! trigger: R0*rho*kappa > gamma
  integer, parameter :: NCDF = 2000
  real(kind=wp) :: cdf_xi(NCDF), cdf_y(NCDF) ! inverse first-passage CDF: xi -> y

contains
  !---------------------------------------------------------------
  subroutine setup_mrw()
  implicit none
  integer :: i
  real(kind=wp) :: y
  mrw_gamma = par%mrw_gamma
  !--- tabulate the diffusion first-passage CDF P(y) = 2 Sum (-1)^(n+1) y^(n^2)
  !--- on a y grid, then store it as (xi=P) -> y for inversion by search.
  do i = 1, NCDF
     y = dble(i)/dble(NCDF+1)          ! y in (0,1)
     cdf_y(i)  = y
     cdf_xi(i) = max(0.0_wp, min(1.0_wp, first_passage_cdf(y)))
  enddo
  mrw_on = .true.
  if (mpar%p_rank == 0) write(*,'(a,f5.2,a)') &
     '--- Modified Random Walk enabled (gamma = ', mrw_gamma, ') ---'
  end subroutine setup_mrw

  !---------------------------------------------------------------
  !--- P(y) = 2 Sum_{n>=1} (-1)^(n+1) y^(n^2), y = exp(-s) (Min et al. 2009,
  !--- eq. 7; Robitaille 2010, eq. 24).  For s < 1 the series converges slowly,
  !--- so the Jacobi theta transformation is used instead:
  !---   P = 1 - 2 sqrt(pi/s) Sum_{k>=0} exp(-(k+1/2)^2 pi^2/s),
  !--- which converges in a few terms there.
  real(kind=wp) function first_passage_cdf(y) result(p)
  implicit none
  real(kind=wp), intent(in) :: y
  real(kind=wp) :: s, term
  integer :: n
  s = -log(y)
  p = 0.0_wp
  if (s >= 1.0_wp) then
     do n = 1, 100
        term = ((-1.0_wp)**(n+1)) * exp(-dble(n*n)*s)
        p = p + term
        if (abs(term) < 1.0e-16_wp) exit
     enddo
     p = 2.0_wp*p
  else
     do n = 0, 100
        term = exp(-((dble(n)+0.5_wp)*pi)**2/s)
        p = p + term
        if (term < 1.0e-16_wp) exit
     enddo
     p = 1.0_wp - 2.0_wp*sqrt(pi/s)*p
  endif
  end function first_passage_cdf

  !---------------------------------------------------------------
  !--- Radius R0 of the largest sphere centered on the photon that lies inside
  !--- its current cell (distance to the nearest face or clump surface).
  real(kind=wp) function mrw_wall_distance(photon, grid, cid) result(R0)
  implicit none
  type(photon_type), intent(in) :: photon
  type(grid_type),   intent(in) :: grid
  integer,           intent(in) :: cid
  real(kind=wp) :: h
  integer :: icell
  if (par%grid_type == 'clump') then
     R0 = cl_radius(cid) - norm2([photon%x-cl_x(cid), photon%y-cl_y(cid), photon%z-cl_z(cid)])
     return
  endif
  if (trim(par%grid_type) == 'amr') then
     icell = amr_grid%icell_of_leaf(cid)
     h  = amr_grid%ch(icell)
     R0 = h - max(abs(photon%x-amr_grid%cx(icell)), abs(photon%y-amr_grid%cy(icell)), &
                  abs(photon%z-amr_grid%cz(icell)))
  else
     R0 = min(photon%x - grid%xface(photon%icell), grid%xface(photon%icell+1) - photon%x, &
              photon%y - grid%yface(photon%jcell), grid%yface(photon%jcell+1) - photon%y, &
              photon%z - grid%zface(photon%kcell), grid%zface(photon%kcell+1) - photon%z)
  endif
  end function mrw_wall_distance

  !---------------------------------------------------------------
  !--- Draw the first-passage variable y of the diffusion sphere from the
  !--- tabulated CDF zeta = 2 sum (-1)^(n+1) y^(n^2) (Robitaille 2010, eq. 24).
  !--- The path length to the sphere surface is then ct = -ln(y) (R0/pi)^2 / D.
  real(kind=wp) function mrw_first_passage_y() result(y)
  implicit none
  real(kind=wp) :: xi
  integer :: lo2, hi2, mid2
  xi = rand_number()
  if (xi <= cdf_xi(1)) then
     !--- small y (the longest paths): P(y) = 2 (y - y^4 + ...), so y = xi/2
     !--- to relative accuracy y^3 < 1e-9 below the first table node.
     y = 0.5_wp*xi
  else if (xi >= cdf_xi(NCDF)) then
     y = cdf_y(NCDF)
  else
     lo2 = 1;  hi2 = NCDF
     do while (hi2 - lo2 > 1)
        mid2 = (lo2+hi2)/2
        if (cdf_xi(mid2) < xi) then;  lo2 = mid2;  else;  hi2 = mid2;  endif
     enddo
     y = cdf_y(lo2) + (cdf_y(hi2)-cdf_y(lo2))*(xi-cdf_xi(lo2))/(cdf_xi(hi2)-cdf_xi(lo2))
  endif
  end function mrw_first_passage_y

  !---------------------------------------------------------------
  !--- Move the photon to a uniform random point on the sphere of radius R0
  !--- around its position, locate its cell, and give it a new direction.
  !--- outward = .false.: isotropic direction (the Lucy walk).
  !--- outward = .true. : p(mu) = mu (1 + 3 mu/2) about the outward normal,
  !---   the flux-weighted emergent distribution of the conservative Milne
  !---   problem in the Eddington approximation (mean 0.708, mean square
  !---   0.550), which a thick sphere approaches.  Resolved grey sphere walks
  !---   from the center give mean 0.716 and 0.559 at tau = 30 (0.730 and
  !---   0.577 at tau = 10); the cosine law 2 mu (Fleck & Canfield 1984)
  !---   gives 0.667 and 0.500.
  !--- Sets photon%inside = .false. if the point lies outside an AMR domain.
  !--- mu (optional) returns the cosine between the new direction and the
  !--- outward normal, and normal_out (optional) that normal.
  subroutine mrw_move_to_sphere(photon, grid, R0, outward, mu_out, normal_out)
  implicit none
  type(photon_type), intent(inout) :: photon
  type(grid_type),   intent(in)    :: grid
  real(kind=wp),     intent(in)    :: R0
  logical,           intent(in)    :: outward
  real(kind=wp),     intent(out), optional :: mu_out, normal_out(3)
  real(kind=wp) :: ux, uy, uz, cost, sint, phi, mu, smu, e1(3), e2(3), nrm, u
  integer :: iter
  if (present(mu_out)) mu_out = 0.0_wp
  cost = 2.0_wp*rand_number()-1.0_wp;  sint = sqrt(1.0_wp-cost*cost);  phi = twopi*rand_number()
  ux = sint*cos(phi);  uy = sint*sin(phi);  uz = cost
  photon%x = photon%x + R0*ux
  photon%y = photon%y + R0*uy
  photon%z = photon%z + R0*uz
  if (present(normal_out)) normal_out = [ux, uy, uz]
  if (par%grid_type == 'clump') call mrw_clump_surface(photon)
  if (trim(par%grid_type) == 'amr') then
     photon%icell_amr = amr_find_leaf(photon%x, photon%y, photon%z)
     if (photon%icell_amr <= 0) then;  photon%inside = .false.;  return;  endif
  else
     photon%icell = min(max(floor((photon%x-grid%xmin)/grid%dx)+1, 1), grid%nx)
     photon%jcell = min(max(floor((photon%y-grid%ymin)/grid%dy)+1, 1), grid%ny)
     photon%kcell = min(max(floor((photon%z-grid%zmin)/grid%dz)+1, 1), grid%nz)
  endif
  if (outward) then
     !--- mu = cos(angle to the outward normal (ux,uy,uz)); invert the CDF
     !--- (mu^2 + mu^3)/2 = u by Newton iteration (monotone on [0,1]).
     u  = rand_number()
     mu = sqrt(u)
     do iter = 1, 30
        mu = mu - (0.5_wp*(mu*mu + mu**3) - u)/(mu + 1.5_wp*mu*mu)
        mu = min(1.0_wp, max(1.0e-12_wp, mu))
        if (abs(0.5_wp*(mu*mu + mu**3) - u) < 1.0e-14_wp) exit
     enddo
     smu = sqrt(max(0.0_wp, 1.0_wp-mu*mu))
     phi = twopi*rand_number()
     !--- orthonormal basis (e1, e2) perpendicular to the normal.
     if (abs(uz) < 0.9_wp) then
        e1 = [-uy, ux, 0.0_wp]
     else
        e1 = [0.0_wp, -uz, uy]
     endif
     nrm = sqrt(sum(e1*e1));  e1 = e1/nrm
     e2 = [uy*e1(3)-uz*e1(2), uz*e1(1)-ux*e1(3), ux*e1(2)-uy*e1(1)]
     photon%kx = mu*ux + smu*(cos(phi)*e1(1) + sin(phi)*e2(1))
     photon%ky = mu*uy + smu*(cos(phi)*e1(2) + sin(phi)*e2(2))
     photon%kz = mu*uz + smu*(cos(phi)*e1(3) + sin(phi)*e2(3))
  else
     cost = 2.0_wp*rand_number()-1.0_wp;  sint = sqrt(1.0_wp-cost*cost);  phi = twopi*rand_number()
     photon%kx = sint*cos(phi);  photon%ky = sint*sin(phi);  photon%kz = cost
     mu = photon%kx*ux + photon%ky*uy + photon%kz*uz
  endif
  if (present(mu_out)) mu_out = mu
  end subroutine mrw_move_to_sphere

  !---------------------------------------------------------------
  ! Rounding can place a binary64 exit just outside its clump. Keep interior
  ! and surface points unchanged. For radial excess 0 < delta <= eps, project
  ! to the surface and count the correction. A larger excess stops the run.
  subroutine mrw_clump_surface(photon)
  use mpi, only: MPI_COMM_WORLD, MPI_ABORT
  type(photon_type), intent(inout) :: photon
  real(wp) :: center(3), pos(3), radius, eps
  real(qp) :: offset(3), dist
  integer :: ic, ierr, j
  ic = photon%icell_clump
  center = [cl_x(ic), cl_y(ic), cl_z(ic)]
  radius = cl_radius(ic)
  pos = [photon%x, photon%y, photon%z]
  offset = real(pos,qp) - real(center,qp)
  dist = norm2(offset)
  if (dist <= real(radius,qp)) return
  eps = 8.0_wp*spacing(norm2(center)+radius)
  if (dist-real(radius,qp) > real(eps,qp)) then
     write(*,'(a,i0,2(a,es24.16))') 'MRW exit outside clump ',ic,' delta=',real(dist-radius,wp),' limit=',eps
     flush(6)
     call MPI_ABORT(MPI_COMM_WORLD,1,ierr)
     return
  endif
  pos = real(real(center,qp)+real(radius,qp)*offset/dist,wp)
  if (norm2(real(pos,qp)-real(center,qp)) > real(radius,qp)) then
     do j=1,3
        if (pos(j)/=center(j)) pos(j)=nearest(pos(j),sign(1.0_wp,center(j)-pos(j)))
     enddo
  endif
  photon%x=pos(1)
  photon%y=pos(2)
  photon%z=pos(3)
  surface_corrections=surface_corrections+1_int64
  end subroutine mrw_clump_surface

  ! Global diagnostics for one Lucy energy pass or the complete BW transport.
  subroutine report_mrw_deposits(bw_steps,bw_abs,total_corrections)
  use mpi
  integer(int64), optional, intent(in) :: bw_steps
  integer(int64), optional, intent(out) :: total_corrections
  real(wp), optional, intent(in) :: bw_abs
  integer(int64) :: counts(2)
  real(wp) :: power
  integer :: ierr
  counts = [lucy_steps,surface_corrections]
  power = lucy_mrw_abs
  if (present(bw_steps)) counts(1)=bw_steps
  if (present(bw_abs)) power=bw_abs
  call MPI_ALLREDUCE(MPI_IN_PLACE,counts,2,MPI_INTEGER8,MPI_SUM,MPI_COMM_WORLD,ierr)
  call MPI_ALLREDUCE(MPI_IN_PLACE,power,1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
  if (present(total_corrections)) total_corrections=counts(2)
  if (mpar%p_rank==0) then
     write(*,'(a,i0)') 'MRW_STEPS = ',counts(1)
     write(*,'(a,i0)') 'MRW_CORR = ',counts(2)
     write(*,'(a,es24.16)') 'MRW_ABS = ',power
  endif
  lucy_steps=0
  lucy_mrw_abs=0.0_wp
  surface_corrections=0
  end subroutine report_mrw_deposits

  !--- Angular density per steradian of the outward exit direction drawn in
  !--- mrw_move_to_sphere: p(mu)/(2 pi) with p(mu) = mu (1 + 3 mu/2) for
  !--- mu > 0 (normalized on [0,1]) and zero inward.  A peel-off at the exit
  !--- point uses this density so that it matches the sampled direction.
  real(kind=wp) pure function mrw_exit_density(mu) result(f)
  implicit none
  real(kind=wp), intent(in) :: mu
  f = 0.0_wp
  if (mu > 0.0_wp) f = mu*(1.0_wp + 1.5_wp*mu)/twopi
  end function mrw_exit_density

  !---------------------------------------------------------------
  !--- attempt one MRW step at the photon's current position.  Returns .true.
  !--- if a step was taken (photon moved, energy deposited); .false. if the
  !--- cell is not optically thick enough (caller does the normal walk).
  logical function mrw_try_step(photon, grid) result(stepped)
  implicit none
  type(photon_type), intent(inout) :: photon
  type(grid_type),   intent(in)    :: grid
  real(kind=wp) :: atr, aabs, R0, y, ct, jt_seg, alb, rhk
  integer :: cid

  stepped = .false.
  if (.not. mrw_on) return
  cid = cell_id_of_photon(photon, grid)
  if (cid <= 0) return
  rhk = cell_rhokap(grid, cid)*photon%s_ext
  if (rhk <= 0.0_wp) return
  !--- split into scattering and absorption opacity.  MRW models the diffusion
  !--- of the SCATTERING random walk with the transport opacity (1-g)*sigma;
  !--- absorption decays the weight along the path (so it works in absorbing
  !--- dust, where it simply rarely triggers because the scattering optical
  !--- depth stays small).  Valid where the sphere is thick in (1-g)*sigma.
  alb  = photon%albedo
  atr  = rhk*alb*(1.0_wp - photon%hgg)
  aabs = rhk*(1.0_wp - alb)

  R0 = mrw_wall_distance(photon, grid, cid)
  if (R0 <= 0.0_wp) return
  if (atr*R0 <= mrw_gamma) return            ! not scattering-thick: normal walk

  y = mrw_first_passage_y()

  !--- total scattering path length inside the inscribed sphere (Robitaille
  !--- 2010): ct = -ln(y) * 3 * atr * (R0/pi)^2, D = 1/(3 atr).  The J-tally deposit is the
  !--- absorption-weighted path integral int_0^ct wgt*exp(-aabs*l) dl, and the
  !--- weight decays by exp(-aabs*ct) over the diffusion path.
  ct = -log(max(y, tinest)) * 3.0_wp*atr*(R0/pi)**2
  jt_seg = ct
  if (aabs > 0.0_wp) jt_seg = one_minus_exp(aabs*ct)/aabs
  if (jt_on) then
     call jt_step_cell(photon, cid, jt_seg)
     ! The event counter receives the power removed from the packet along this path.
     jt_eabs = jt_eabs + photon%wgt*photon%Lpacket*(aabs*jt_seg)
     lucy_mrw_abs = lucy_mrw_abs + photon%wgt*photon%Lpacket*(aabs*jt_seg)
  endif
  lucy_steps = lucy_steps + 1_int64
  photon%wgt = photon%wgt * exp(-aabs*ct)

  !--- move the photon to a random point on the sphere of radius R0 and give it
  !--- a fresh isotropic propagation direction.
  call mrw_move_to_sphere(photon, grid, R0, .false.)
  stepped = .true.
  if (.not. photon%inside) return
  photon%nscatt = photon%nscatt + 1
  end function mrw_try_step

end module mrw_mod
