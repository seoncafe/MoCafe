module clump_mod
!---------------------------------------------------------------------------
! Clumpy dust medium for MoCafe (par%grid_type = 'clump').
!
! Geometry: N_clumps spherical dust clumps of radius cl_radius(:)
! placed uniformly at random (non-overlapping via RSA) inside a sphere of
! radius sphere_R.  Each clump carries a grey dust opacity cl_rhokap(:)
! (extinction per unit code length).  Outside the clumps the medium is vacuum.
! When all radial profiles are 'constant', every clump entry equals the
! corresponding reference scalar; otherwise the arrays are populated from
! radial profiles.
!
! This is the dust-only slim of LaRT_v2.00/clump_mod.f90: all Lyman-alpha /
! velocity / temperature / Voigt / frequency handling is stripped (see
! docs/MoCafe_clump.tex).  The clump subsystem is purely geometric plus a
! scalar opacity of each clump.
!
! Algorithms:
!   Placement : linked-list RSA, O(N_cl) expected time for f_vol < 35%.
!   Raytrace  : DDA through CSR acceleration grid (Amanatides & Woo 1987).
!   Memory    : MPI-3 shared memory (one copy per node).
!---------------------------------------------------------------------------
  use define
  use memory_mod
  use random
  use mpi
  implicit none
  public

  !--- Physical properties of the clump population
  integer(int64), save :: N_clumps    = 0_int64
  real(kind=wp),  save :: sphere_R    = 0.0_wp   ! outer sphere radius [code units]
  real(kind=wp),  save :: r_min_clump = 0.0_wp   ! inner placement radius [code units]
                                                 ! (= max(0, par%rmin); 0 -> filled sphere)

  !--- Dust properties of each clump (MPI shared memory, dimension N_clumps).
  real(kind=wp), pointer, save :: cl_radius(:)  => null()  ! clump radius [code units]
  real(kind=wp), pointer, save :: cl_radius2(:) => null()  ! cl_radius(icl)**2
  real(kind=wp), pointer, save :: cl_rhokap(:)  => null()  ! grey dust opacity per code unit

  !--- Reference / representative scalars used during initialisation, grid
  !    setup, and FITS-header reporting.  cl_radius_max also sizes the RSA /
  !    CSR acceleration grids so the 27-neighbor overlap search stays complete
  !    when r_cl varies between clumps.
  real(kind=wp), save :: cl_radius_max = 0.0_wp
  real(kind=wp), save :: cl_rhokap_ref = 0.0_wp

  !--- Clump positions [code units] - MPI shared memory.
  real(kind=dp), pointer, save :: cl_x(:) => null()
  real(kind=dp), pointer, save :: cl_y(:) => null()
  real(kind=dp), pointer, save :: cl_z(:) => null()

  !--- Radial-profile handling (geometry only).
  real(kind=wp), save :: base_radius_in  = 0.0_wp     ! par%clump_radius (peak radius)
  real(kind=wp), save :: base_rhokap_in  = 0.0_wp     ! peak rhokap that shapes scale
  logical,       save :: profiles_active = .false.    ! .true. if any profile != 'constant'
  logical,       save :: clumps_from_file = .false.   ! .true. if loaded from clump_input_file

  !--- Tabulated radial CDF for inverse-CDF sampling of clump positions.
  integer, parameter :: NPROF = 4001
  real(kind=wp), save :: prof_dr = 0.0_wp
  real(kind=wp), save :: prof_r(NPROF)
  real(kind=wp), save :: prof_shape_number(NPROF)     ! n_cl(r) shape (unnormalized)
  real(kind=wp), save :: prof_shape_radius(NPROF)     ! r_cl(r) shape
  real(kind=wp), save :: prof_shape_density(NPROF)    ! rhokap(r) shape
  real(kind=wp), save :: prof_cdf_pos(NPROF)          ! CDF for r ~ shape_number * r^2

  !--- Optional tabulated profile from clump_profile_file.
  integer, save :: NTAB = 0
  real(kind=wp), allocatable, save :: tab_r(:)
  real(kind=wp), allocatable, save :: tab_radius(:)
  real(kind=wp), allocatable, save :: tab_density(:)
  real(kind=wp), allocatable, save :: tab_number(:)

  !--- CSR acceleration grid (MPI shared memory)
  !    Cell (i,j,k), 0-based -> 1-based index = 1 + i + j*cgx + k*cgx*cgy
  !    cg_start(icell) .. cg_start(icell+1)-1 -> entries in cg_list for that cell
  integer,       save :: cgx = 0, cgy = 0, cgz = 0
  real(kind=wp), save :: cg_xmin, cg_ymin, cg_zmin
  real(kind=wp), save :: cg_dx, cg_dy, cg_dz
  real(kind=wp), save :: cg_inv_dx, cg_inv_dy, cg_inv_dz
  integer(int32), pointer, save :: cg_start(:) => null()   ! size ncells+1
  integer(int32), pointer, save :: cg_list(:)  => null()   ! size total_registrations

  !--- sphere_roots evaluations on this rank: all, full real128, real128 residual
  integer(int64), save :: root_calls = 0_int64, root_calls_accurate = 0_int64
  integer(int64), save :: root_calls_residual = 0_int64


contains

  !===========================================================================
  pure integer function cg_cell_idx(i, j, k)
  integer, intent(in) :: i, j, k
  cg_cell_idx = 1 + i + j*cgx + k*cgx*cgy
  end function cg_cell_idx

  !---------------------------------------------------------------------------
  ! ro**3 - ri**3 as (ro - ri)(ro**2 + ro ri + ri**2): for a thin shell the
  ! difference ro - ri is exact, where ro**3 - ri**3 would cancel digits.
  !---------------------------------------------------------------------------
  pure real(kind=wp) function cube_difference(ro, ri)
  real(kind=wp), intent(in) :: ro, ri
  cube_difference = (ro - ri)*(ro*ro + ro*ri + ri*ri)
  end function cube_difference
  !===========================================================================

  !===========================================================================
  ! Radial-profile evaluator. Returns the multiplicative shape factor for a
  ! profile name at radius r (code units, 0 <= r <= R_box).
  !   'constant' : 1;  'powerlaw' : (max(r,0.05 r0)/max(r0,0.05 r0))^(-alpha);
  !   'gaussian' : exp(-(r/r0)^2);  'exponential' : exp(-r/r0);
  !   'file' : linear interpolation from the tabulated column.
  ! axis_id selects the file column: 1=radius, 2=density, 3=number-shape.
  !===========================================================================
  pure real(kind=wp) function profile_shape(shape_name, alpha, r0, r, axis_id) &
       result(f)
  character(len=*), intent(in) :: shape_name
  real(kind=wp),    intent(in) :: alpha, r0, r
  integer,          intent(in) :: axis_id
  real(kind=wp) :: r_eff, r0_eff, r_floor

  select case (trim(shape_name))
  case ('constant', '')
     f = 1.0_wp
  case ('powerlaw', 'power_law')
     if (r0 > 0.0_wp) then
        r_floor = 0.05_wp * r0
        r_eff   = max(r,  r_floor)
        r0_eff  = max(r0, r_floor)
        f = (r_eff / r0_eff) ** (-alpha)
     else
        f = 1.0_wp
     end if
  case ('gaussian')
     if (r0 > 0.0_wp) then
        f = exp(-(r/r0)**2)
     else
        f = 1.0_wp
     end if
  case ('exponential')
     if (r0 > 0.0_wp) then
        f = exp(-r/r0)
     else
        f = 1.0_wp
     end if
  case ('file')
     f = profile_file_interp(r, axis_id)
  case default
     f = 1.0_wp
  end select
  end function profile_shape
  !===========================================================================

  !===========================================================================
  pure real(kind=wp) function profile_file_interp(r, axis_id) result(f)
  real(kind=wp), intent(in) :: r
  integer,       intent(in) :: axis_id
  integer :: lo, hi, mid
  real(kind=wp) :: t

  if (NTAB <= 1) then
     f = 1.0_wp;  return
  end if

  if (r <= tab_r(1)) then
     lo = 1;  hi = 2
  else if (r >= tab_r(NTAB)) then
     lo = NTAB-1;  hi = NTAB
  else
     lo = 1;  hi = NTAB
     do while (hi - lo > 1)
        mid = (lo + hi) / 2
        if (r >= tab_r(mid)) then
           lo = mid
        else
           hi = mid
        end if
     end do
  end if

  t = (r - tab_r(lo)) / max(tab_r(hi) - tab_r(lo), tiny(1.0_wp))
  t = max(0.0_wp, min(1.0_wp, t))

  select case (axis_id)
  case (1)
     if (allocated(tab_radius)) then
        f = (1.0_wp - t) * tab_radius(lo) + t * tab_radius(hi)
     else
        f = 1.0_wp
     end if
  case (2)
     if (allocated(tab_density)) then
        f = (1.0_wp - t) * tab_density(lo) + t * tab_density(hi)
     else
        f = 1.0_wp
     end if
  case (3)
     if (allocated(tab_number)) then
        f = (1.0_wp - t) * tab_number(lo) + t * tab_number(hi)
     else
        f = 1.0_wp
     end if
  case default
     f = 1.0_wp
  end select
  end function profile_file_interp
  !===========================================================================

  !===========================================================================
  pure real(kind=wp) function shape_radius(r) result(f)
  real(kind=wp), intent(in) :: r
  real(kind=wp) :: r0_use
  r0_use = par%clump_radius_r0
  if (r0_use <= 0.0_wp) r0_use = sphere_R
  f = profile_shape(par%clump_radius_profile,  par%clump_radius_alpha, r0_use, r, 1)
  end function shape_radius

  pure real(kind=wp) function shape_density(r) result(f)
  real(kind=wp), intent(in) :: r
  real(kind=wp) :: r0_use
  r0_use = par%clump_density_r0
  if (r0_use <= 0.0_wp) r0_use = sphere_R
  f = profile_shape(par%clump_density_profile, par%clump_density_alpha, r0_use, r, 2)
  end function shape_density

  pure real(kind=wp) function shape_number(r) result(f)
  real(kind=wp), intent(in) :: r
  real(kind=wp) :: r0_use
  r0_use = par%clump_number_r0
  if (r0_use <= 0.0_wp) r0_use = sphere_R
  f = profile_shape(par%clump_number_profile,  par%clump_number_alpha, r0_use, r, 3)
  end function shape_number
  !===========================================================================

  !===========================================================================
  ! Build the radial CDF for inverse-CDF sampling of clump positions.
  ! P(r) ~ shape_number(r) * r^2  on [0, sphere_R].  Also sets cl_radius_max.
  !===========================================================================
  subroutine build_radial_profile_tables(R_box)
  real(kind=wp), intent(in) :: R_box
  integer        :: i
  real(kind=wp)  :: r, integrand, last_integrand, total, rcl_local

  prof_dr = R_box / real(NPROF - 1, wp)
  cl_radius_max = base_radius_in

  prof_r(1)             = 0.0_wp
  prof_shape_number(1)  = shape_number(0.0_wp)
  prof_shape_radius(1)  = shape_radius(0.0_wp)
  prof_shape_density(1) = shape_density(0.0_wp)
  prof_cdf_pos(1)       = 0.0_wp

  if (prof_r(1) < r_min_clump) prof_shape_number(1) = 0.0_wp

  if (prof_shape_number(1) > 0.0_wp) then
     rcl_local = base_radius_in * prof_shape_radius(1)
     if (rcl_local > cl_radius_max) cl_radius_max = rcl_local
  end if

  last_integrand = prof_shape_number(1) * 0.0_wp

  do i = 2, NPROF
     r = real(i-1, wp) * prof_dr
     prof_r(i)             = r
     prof_shape_number(i)  = shape_number(r)
     prof_shape_radius(i)  = shape_radius(r)
     prof_shape_density(i) = shape_density(r)
     if (r < r_min_clump) prof_shape_number(i) = 0.0_wp
     integrand             = prof_shape_number(i) * r * r
     prof_cdf_pos(i) = prof_cdf_pos(i-1) + 0.5_wp * (last_integrand + integrand) * prof_dr
     last_integrand = integrand

     if (prof_shape_number(i) > 0.0_wp) then
        rcl_local = base_radius_in * prof_shape_radius(i)
        if (rcl_local > cl_radius_max) cl_radius_max = rcl_local
     end if
  end do

  total = prof_cdf_pos(NPROF)
  if (total > 0.0_wp) then
     prof_cdf_pos(:) = prof_cdf_pos(:) / total
  else
     do i = 1, NPROF
        r = real(i-1, wp) * prof_dr
        prof_cdf_pos(i) = (r / R_box) ** 3
     end do
  end if
  end subroutine build_radial_profile_tables
  !===========================================================================

  !===========================================================================
  real(kind=wp) function sample_clump_radius() result(r_out)
  real(kind=wp) :: u, t
  integer       :: lo, hi, mid

  u = rand_number()
  if (u <= prof_cdf_pos(1)) then
     r_out = prof_r(1);  return
  end if
  if (u >= prof_cdf_pos(NPROF)) then
     r_out = prof_r(NPROF);  return
  end if

  lo = 1;  hi = NPROF
  do while (hi - lo > 1)
     mid = (lo + hi) / 2
     if (u >= prof_cdf_pos(mid)) then
        lo = mid
     else
        hi = mid
     end if
  end do

  t = (u - prof_cdf_pos(lo)) / max(prof_cdf_pos(hi) - prof_cdf_pos(lo), tiny(1.0_wp))
  t = max(0.0_wp, min(1.0_wp, t))
  r_out = (1.0_wp - t) * prof_r(lo) + t * prof_r(hi)
  end function sample_clump_radius
  !===========================================================================

  !===========================================================================
  pure real(kind=wp) function integrate_table(integrand) result(total)
  real(kind=wp), intent(in) :: integrand(NPROF)
  integer :: i
  total = 0.0_wp
  do i = 2, NPROF
     total = total + 0.5_wp * (integrand(i-1) + integrand(i)) * prof_dr
  end do
  end function integrate_table
  !===========================================================================

  !===========================================================================
  ! f_cov = integral_0^R A_norm * shape_number(r) * pi * r_cl(r)^2 dr
  !===========================================================================
  pure real(kind=wp) function f_cov_LOS_quad(A_norm) result(fcov)
  real(kind=wp), intent(in) :: A_norm
  real(kind=wp) :: rcl, integrand(NPROF)
  integer :: i
  do i = 1, NPROF
     rcl = base_radius_in * prof_shape_radius(i)
     integrand(i) = A_norm * prof_shape_number(i) * pi * rcl * rcl
  end do
  fcov = integrate_table(integrand)
  end function f_cov_LOS_quad
  !===========================================================================

  !===========================================================================
  ! f_vol = (4 pi / V_shell) * integral_0^R A_norm * shape_number(r)*r_cl^3*r^2 dr
  !===========================================================================
  pure real(kind=wp) function f_vol_quad(A_norm, R_box) result(fvol)
  real(kind=wp), intent(in) :: A_norm, R_box
  real(kind=wp) :: rcl, r, integrand(NPROF), V_shell
  integer :: i
  do i = 1, NPROF
     r   = prof_r(i)
     rcl = base_radius_in * prof_shape_radius(i)
     integrand(i) = A_norm * prof_shape_number(i) * rcl**3 * r * r
  end do
  V_shell = max(cube_difference(R_box, r_min_clump), tiny(1.0_wp))
  fvol = fourpi * integrate_table(integrand) / V_shell
  end function f_vol_quad
  !===========================================================================

  !===========================================================================
  ! N = integral_0^R A_norm * shape_number(r) * 4 pi r^2 dr
  !===========================================================================
  pure real(kind=wp) function total_count_quad(A_norm) result(Ntot)
  real(kind=wp), intent(in) :: A_norm
  real(kind=wp) :: integrand(NPROF), r
  integer :: i
  do i = 1, NPROF
     r = prof_r(i)
     integrand(i) = A_norm * prof_shape_number(i) * fourpi * r * r
  end do
  Ntot = integrate_table(integrand)
  end function total_count_quad
  !===========================================================================

  !===========================================================================
  ! Geometric factor for the radial-sightline taumax integral through the
  ! clumpy medium (dust analog of LaRT's LOS_geometric_quad with the Voigt
  ! factor removed):
  !   taumax = GF(A_norm) * base_rhokap   (profile mode)
  !===========================================================================
  pure real(kind=wp) function LOS_geometric_quad(A_norm) result(GF)
  real(kind=wp), intent(in) :: A_norm
  real(kind=wp) :: integrand(NPROF)
  integer :: i
  do i = 1, NPROF
     integrand(i) = prof_shape_number(i) * prof_shape_radius(i)**3 * prof_shape_density(i)
  end do
  GF = (fourpi / 3.0_wp) * A_norm * base_radius_in**3 * integrate_table(integrand)
  end function LOS_geometric_quad
  !===========================================================================

  !===========================================================================
  ! Load tabulated radial profile from par%clump_profile_file.
  ! ASCII format (whitespace-separated, '#' = comment), 5 columns:
  !   r [code units]   r_cl_factor   rhokap_factor   T [K, ignored]   n_cl_shape
  ! Column 4 (temperature) is read for LaRT file-format compatibility but
  ! ignored in the dust-only port.
  !===========================================================================
  subroutine load_clump_profile_file(R_box)
  real(kind=wp), intent(in) :: R_box
  integer :: u, ios, nread, count_lines, ierr
  character(len=512) :: linebuf
  real(kind=wp) :: r_v, rc_v, nH_v, T_v, nc_v

  if (len_trim(par%clump_profile_file) == 0) return

  open(newunit=u, file=trim(par%clump_profile_file), status='old', &
       action='read', iostat=ios)
  if (ios /= 0) then
     write(*,*) 'ERROR: cannot open clump_profile_file: ', trim(par%clump_profile_file)
     flush(6)
     call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
  end if

  count_lines = 0
  do
     read(u, '(a)', iostat=ios) linebuf
     if (ios /= 0) exit
     linebuf = adjustl(linebuf)
     if (len_trim(linebuf) == 0) cycle
     if (linebuf(1:1) == '#') cycle
     count_lines = count_lines + 1
  end do
  rewind(u)

  if (count_lines < 2) then
     write(*,*) 'ERROR: clump_profile_file needs at least 2 data rows'
     flush(6)
     call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
  end if

  NTAB = count_lines
  if (allocated(tab_r))       deallocate(tab_r)
  if (allocated(tab_radius))  deallocate(tab_radius)
  if (allocated(tab_density)) deallocate(tab_density)
  if (allocated(tab_number))  deallocate(tab_number)
  allocate(tab_r(NTAB), tab_radius(NTAB), tab_density(NTAB), tab_number(NTAB))

  nread = 0
  do
     read(u, '(a)', iostat=ios) linebuf
     if (ios /= 0) exit
     linebuf = adjustl(linebuf)
     if (len_trim(linebuf) == 0) cycle
     if (linebuf(1:1) == '#') cycle
     read(linebuf, *, iostat=ios) r_v, rc_v, nH_v, T_v, nc_v
     if (ios /= 0) cycle
     nread = nread + 1
     if (nread > NTAB) exit
     tab_r(nread)      = r_v
     tab_radius(nread) = rc_v
     tab_density(nread) = nH_v
     tab_number(nread) = nc_v
  end do
  close(u)

  if (nread /= NTAB) NTAB = nread

  if (mpar%p_rank == 0) then
     write(*,'(a,i6,a)') ' Clumps: loaded ', NTAB, ' rows from clump_profile_file'
     write(*,'(a,2es12.4)') ' Clumps: profile r range = ', tab_r(1), tab_r(NTAB)
  end if
  end subroutine load_clump_profile_file
  !===========================================================================

  !===========================================================================
  subroutine init_clumps(R_sphere)
  !---------------------------------------------------------------------------
  ! Derive N_clumps, compute the dust opacity, allocate MPI shared memory,
  ! run RSA placement, and build the CSR acceleration grid.
  !---------------------------------------------------------------------------
  implicit none
  real(kind=wp), intent(in) :: R_sphere
  real(kind=wp) :: A_norm, fvol_unit, fcov_unit, fvol_realized, fcov_realized
  real(kind=wp) :: GF_los, shell_R2_factor
  integer       :: ierr
  logical       :: opacity_from_target

  sphere_R       = R_sphere
  base_radius_in = par%clump_radius

  opacity_from_target = .false.
  r_min_clump = max(0.0_wp, par%rmin)
  if (r_min_clump >= R_sphere) then
     if (mpar%p_rank == 0) write(*,'(a,2es12.4)') &
        'ERROR: par%rmin must be < par%rmax for clump placement; rmin, rmax = ', &
        r_min_clump, R_sphere
     flush(6)
     call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
  end if

  !--- pre-built clump file: load and skip internal generation.  The keys
  !--- that prescribe a generated population would be ignored with a table,
  !--- so they stop the run.
  if (len_trim(par%clump_input_file) > 0) then
     call refuse_generation_keys_with_table()
     call read_clumps_info(trim(par%clump_input_file), R_sphere)
     call check_clump_overlap()
     return
  end if

  if (base_radius_in <= 0.0_wp) then
     if (mpar%p_rank == 0) write(*,*) 'ERROR: clump_radius must be > 0'
     flush(6)
     call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
  end if

  profiles_active = (trim(par%clump_radius_profile)  /= 'constant') .or. &
                    (trim(par%clump_density_profile) /= 'constant') .or. &
                    (trim(par%clump_number_profile)  /= 'constant')

  if (profiles_active .and. ( &
       trim(par%clump_radius_profile)  == 'file' .or. &
       trim(par%clump_density_profile) == 'file' .or. &
       trim(par%clump_number_profile)  == 'file')) then
     call load_clump_profile_file(R_sphere)
  end if

  if (profiles_active) then
     call build_radial_profile_tables(R_sphere)
  else
     cl_radius_max = base_radius_in
  end if

  !--- derive N_clumps + realized f_vol/f_cov.
  A_norm = 0.0_wp
  if (.not. profiles_active) then
     if (par%clump_N_clumps > 0) then
        N_clumps = int(par%clump_N_clumps, int64)
     else if (par%clump_f_vol > 0.0_wp) then
        N_clumps = nint(par%clump_f_vol * (cube_difference(R_sphere, r_min_clump)) / cl_radius_max**3, int64)
     else if (par%clump_f_cov > 0.0_wp) then
        N_clumps = nint((4.0_wp/3.0_wp)*par%clump_f_cov * &
                        (R_sphere**2 + R_sphere*r_min_clump + r_min_clump**2) / &
                        cl_radius_max**2, int64)
     else
        if (mpar%p_rank == 0) &
           write(*,*) 'ERROR: specify clump_N_clumps, clump_f_vol, or clump_f_cov'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     end if
     fvol_realized = real(N_clumps, wp) * cl_radius_max**3 / &
                     max(cube_difference(R_sphere, r_min_clump), tiny(1.0_wp))
     fcov_realized = 0.75_wp * real(N_clumps, wp) * cl_radius_max**2 / &
                     max(R_sphere**2 + R_sphere*r_min_clump + r_min_clump**2, tiny(1.0_wp))
  else
     if (par%clump_N_clumps > 0) then
        N_clumps = int(par%clump_N_clumps, int64)
        A_norm   = real(N_clumps, wp) / max(total_count_quad(1.0_wp), tiny(1.0_wp))
     else if (par%clump_f_vol > 0.0_wp) then
        fvol_unit = f_vol_quad(1.0_wp, R_sphere)
        A_norm    = par%clump_f_vol / max(fvol_unit, tiny(1.0_wp))
        N_clumps  = nint(total_count_quad(A_norm), int64)
     else if (par%clump_f_cov > 0.0_wp) then
        fcov_unit = f_cov_LOS_quad(1.0_wp)
        A_norm    = par%clump_f_cov / max(fcov_unit, tiny(1.0_wp))
        N_clumps  = nint(total_count_quad(A_norm), int64)
     else
        if (mpar%p_rank == 0) &
           write(*,*) 'ERROR: specify clump_N_clumps, clump_f_vol, or clump_f_cov'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     end if
     fvol_realized = f_vol_quad(A_norm, R_sphere)
     fcov_realized = f_cov_LOS_quad(A_norm)
  end if
  if (N_clumps <= 0_int64) N_clumps = 1_int64

  !--- clump dust opacity (peak value).  Direct inputs for each clump take
  !    priority over the system-level back-solve from par%taumax / par%tauhomo.
  shell_R2_factor = R_sphere**2 + R_sphere*r_min_clump + r_min_clump**2
  if (par%clump_tau0 > 0.0_wp) then
     ! dimensionless dust optical depth of one clump, center -> surface
     cl_rhokap_ref = par%clump_tau0 / base_radius_in
  else if (par%clump_ndust > 0.0_wp) then
     ! dust density [code-unit^-3 in physical cm^-3]; MoCafe convention
     ! rhokap = density * cext_dust * distance2cm  (cf. grid_create)
     cl_rhokap_ref = par%clump_ndust * par%cext_dust * par%distance2cm
  else if (par%clump_nH > 0.0_wp) then
     if (par%distance2cm <= 0.0_wp) then
        if (mpar%p_rank == 0) write(*,*) 'ERROR: clump_nH requires distance_unit'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     end if
     cl_rhokap_ref = par%clump_nH * par%cext_dust * par%distance2cm
  else if (par%taumax > 0.0_wp .or. par%tauhomo > 0.0_wp) then
     !--- back-solve the peak opacity from the system-level radial target
     !--- (the expected population); rescale_clumps_to_target makes the
     !--- realized population meet the target after placement.
     opacity_from_target = .true.
     if (profiles_active) then
        GF_los = LOS_geometric_quad(A_norm)
     else
        GF_los = real(N_clumps, wp) * cl_radius_max**3 / max(shell_R2_factor, tiny(1.0_wp))
     end if
     if (GF_los <= 0.0_wp) then
        if (mpar%p_rank == 0) write(*,*) &
           'ERROR: cannot back-solve clump opacity (geometric factor is zero)'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     end if
     if (par%taumax > 0.0_wp) then
        cl_rhokap_ref = par%taumax / GF_los
     else
        cl_rhokap_ref = par%tauhomo / GF_los
     end if
  else
     if (mpar%p_rank == 0) write(*,*) &
        'ERROR: specify clump_tau0, clump_ndust, clump_nH, taumax, or tauhomo'
     flush(6)
     call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
  end if
  base_rhokap_in = cl_rhokap_ref

  if (mpar%p_rank == 0) then
     write(*,'(a,i14)')    ' Clumps: N_clumps  = ', N_clumps
     write(*,'(a,f12.6)')  ' Clumps: f_vol     = ', fvol_realized
     write(*,'(a,f12.5)')  ' Clumps: f_cov     = ', fcov_realized
     write(*,'(a,2f12.5)') ' Clumps: rmin/rmax = ', r_min_clump, R_sphere
     write(*,'(a,es12.4)') ' Clumps: cl_rhokap = ', cl_rhokap_ref
     if (profiles_active) then
        write(*,'(a,a)') ' Clumps: radius profile  = ', trim(par%clump_radius_profile)
        write(*,'(a,a)') ' Clumps: density profile = ', trim(par%clump_density_profile)
        write(*,'(a,a)') ' Clumps: number profile  = ', trim(par%clump_number_profile)
        write(*,'(a,f12.6,a,f12.6)') ' Clumps: r_cl range      = ', &
              base_radius_in*minval(prof_shape_radius), ' to ', cl_radius_max
     end if
  end if

  !--- shared memory for clump positions and dust properties.
  call create_shared_mem(cl_x,        [int(N_clumps)])
  call create_shared_mem(cl_y,        [int(N_clumps)])
  call create_shared_mem(cl_z,        [int(N_clumps)])
  call create_shared_mem(cl_radius,   [int(N_clumps)])
  call create_shared_mem(cl_radius2,  [int(N_clumps)])
  call create_shared_mem(cl_rhokap,   [int(N_clumps)])

  if (mpar%h_rank == 0) then
     cl_radius(:)  = cl_radius_max
     cl_radius2(:) = cl_radius_max * cl_radius_max
     cl_rhokap(:)  = cl_rhokap_ref
  end if
  call MPI_BARRIER(mpar%hostcomm, ierr)

  !--- p_rank=0 generates positions; broadcast to all h_rank=0 (one per node).
  if (mpar%h_rank == 0) then
     if (mpar%p_rank == 0) call generate_clumps()
     call MPI_BCAST(cl_x, int(N_clumps), MPI_DOUBLE_PRECISION, 0, mpar%SAME_HRANK_COMM, ierr)
     call MPI_BCAST(cl_y, int(N_clumps), MPI_DOUBLE_PRECISION, 0, mpar%SAME_HRANK_COMM, ierr)
     call MPI_BCAST(cl_z, int(N_clumps), MPI_DOUBLE_PRECISION, 0, mpar%SAME_HRANK_COMM, ierr)
     if (profiles_active) then
        call MPI_BCAST(cl_radius,  int(N_clumps), MPI_DOUBLE_PRECISION, 0, mpar%SAME_HRANK_COMM, ierr)
        call MPI_BCAST(cl_radius2, int(N_clumps), MPI_DOUBLE_PRECISION, 0, mpar%SAME_HRANK_COMM, ierr)
        call MPI_BCAST(cl_rhokap,  int(N_clumps), MPI_DOUBLE_PRECISION, 0, mpar%SAME_HRANK_COMM, ierr)
     end if
  end if
  call MPI_BARRIER(mpar%hostcomm, ierr)

  if (opacity_from_target) call rescale_clumps_to_target()

  call build_clump_csr()
  call MPI_BARRIER(mpar%hostcomm, ierr)

  end subroutine init_clumps
  !===========================================================================

  !===========================================================================
  subroutine generate_clumps()
  !---------------------------------------------------------------------------
  ! RSA with linked-list grid acceleration.  Called only on h_rank=0.
  !---------------------------------------------------------------------------
  implicit none
  integer        :: rg, ncells_rsa
  real(kind=wp)  :: rg_cell, min_sep2_uniform
  real(kind=wp)  :: xc, yc, zc, dx, dy, dz, d2, sep_pair
  real(kind=wp)  :: r_trial, rcl_trial, cos_theta, sin_theta, phi_az
  real(kind=wp)  :: dens_factor
  real(kind=wp)  :: r_min_center, r_max_center, r_min_center2, r_max_center2
  real(kind=wp)  :: cos_cone_opening, cos_theta_min
  integer        :: ig, jg, kg, ig2, jg2, kg2, icell_rsa, jnb
  integer        :: ierr
  integer(int64) :: icl, n_attempts, stall
  logical        :: overlap
  integer, allocatable :: head(:), nxt(:)
  integer(int64), parameter :: MAX_STALL = 5000000_int64  ! RSA jamming guard

  rg         = min(512, max(32, int(real(N_clumps,wp)**(1.0_wp/3.0_wp)) + 1))
  ncells_rsa = rg**3
  rg_cell    = max(2.0_wp * sphere_R / real(rg, wp), 2.0_wp * cl_radius_max)
  rg         = max(2, int((2.0_wp * sphere_R) / rg_cell) + 1)
  rg_cell    = (2.0_wp * sphere_R) / real(rg, wp)
  ncells_rsa = rg**3
  min_sep2_uniform = (2.0_wp * cl_radius_max)**2

  if (par%clump_fully_inside) then
     if (cl_radius_max >= sphere_R) then
        if (mpar%p_rank == 0) write(*,'(a)') &
           'ERROR: par%clump_fully_inside=.true. but max clump radius >= sphere_R; '// &
           'cannot fit any clump entirely inside the medium.'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     end if
     !--- a clump must stay clear of an inner cavity (r_min_clump > 0); without a
     !--- cavity it may cover the center, and only cl_radius_max < sphere_R is needed.
     if (r_min_clump > 0.0_wp .and. r_min_clump + 2.0_wp*cl_radius_max >= sphere_R) then
        if (mpar%p_rank == 0) write(*,'(a,3es12.4)') &
           'ERROR: par%clump_fully_inside=.true. but rmin + 2*cl_radius_max >= rmax; '// &
           'no clump fits inside the shell. rmin, cl_radius_max, rmax = ', &
           r_min_clump, cl_radius_max, sphere_R
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     end if
  end if

  allocate(head(ncells_rsa),   source=-1)
  allocate(nxt(int(N_clumps)), source=-1)

  if (mpar%p_rank == 0) then
     write(*,'(a,i5,a,i14,a)') ' RSA: grid ', rg, '^3, placing ', N_clumps, ' clumps...'
     if (par%clump_fully_inside) then
        write(*,'(a)') ' RSA: clump_fully_inside = .true.  (clumps must fit inside the shell)'
     else
        write(*,'(a)') ' RSA: clump_fully_inside = .false. (only centers inside the shell)'
     end if
     if (r_min_clump > 0.0_wp) &
        write(*,'(a,2f12.5)') ' RSA: shell rmin/rmax    = ', r_min_clump, sphere_R
  end if

  n_attempts = 0_int64
  stall      = 0_int64
  icl        = 0_int64
  rcl_trial  = base_radius_in

  if (par%cone_opening > 0.0_wp .and. par%cone_opening < 90.0_wp) then
     cos_cone_opening = cos(par%cone_opening * deg2rad)
  else
     cos_cone_opening = -1.0_wp
  end if

  ! At the most favorable position (on the axis with r=R-rc), the
  ! distance to the cone side is (R-rc)*sin(opening). Outside this limit
  ! a constant-radius clump has no allowed center of nonzero volume.
  if (par%clump_fully_inside.and..not.profiles_active.and.cos_cone_opening>0.0_wp) then
     if (base_radius_in >= (sphere_R-base_radius_in)*sin(par%cone_opening*deg2rad)) &
        error stop 'Clump radius leaves no space inside the cone'
  endif

  do while (icl < N_clumps)
     n_attempts = n_attempts + 1_int64
     stall      = stall + 1_int64
     if (stall > MAX_STALL) then
        if (mpar%p_rank == 0) write(*,'(a,i0,a)') &
           'ERROR: RSA jamming -- failed to place clump ', icl+1_int64, &
           ' after 5e6 attempts.  Lower clump_f_vol/clump_f_cov or clump_radius '// &
           '(RSA is reliable only for volume filling factor < ~0.35).'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     end if

     if (profiles_active) then
        r_trial   = sample_clump_radius()
        rcl_trial = base_radius_in * shape_radius(r_trial)
        if (cos_cone_opening > 0.0_wp) then
           cos_theta = cos_cone_opening + (1.0_wp - cos_cone_opening) * rand_number()
           if (rand_number() < 0.5_wp) cos_theta = -cos_theta
        else
           cos_theta = 2.0_wp * rand_number() - 1.0_wp
        end if
        sin_theta = sqrt(max(0.0_wp, 1.0_wp - cos_theta*cos_theta))
        phi_az    = twopi * rand_number()
        xc = r_trial * sin_theta * cos(phi_az)
        yc = r_trial * sin_theta * sin(phi_az)
        zc = r_trial * cos_theta
        if (par%clump_fully_inside) then
           if (r_trial + rcl_trial > sphere_R)    cycle
           if (r_min_clump > 0.0_wp .and. r_trial - rcl_trial < r_min_clump) cycle
           if (cos_cone_opening > 0.0_wp) then
              !--- a clump that covers the apex cannot lie inside the cone.
              if (r_trial <= rcl_trial) cycle
              cos_theta_min = abs(cos_theta) * sqrt(1.0_wp - (rcl_trial/r_trial)**2) &
                            - sin_theta * (rcl_trial / r_trial)
              if (cos_theta_min < cos_cone_opening) cycle
           end if
        end if
     else
        if (par%clump_fully_inside) then
           r_max_center = sphere_R    - base_radius_in
           !--- the inner limit applies only to a cavity: without one (rmin = 0)
           !--- a clump may cover the center.
           r_min_center = 0.0_wp
           if (r_min_clump > 0.0_wp) r_min_center = r_min_clump + base_radius_in
        else
           r_max_center = sphere_R
           r_min_center = r_min_clump
        end if
        r_max_center2 = r_max_center * r_max_center
        r_min_center2 = r_min_center * r_min_center
        if (cos_cone_opening > 0.0_wp) then
           !--- every rejected candidate counts against the attempt limit.
           r_trial   = (r_min_center**3 + cube_difference(r_max_center, r_min_center) * rand_number())**(1.0_wp/3.0_wp)
           cos_theta = cos_cone_opening + (1.0_wp - cos_cone_opening) * rand_number()
           if (rand_number() < 0.5_wp) cos_theta = -cos_theta
           sin_theta = sqrt(max(0.0_wp, 1.0_wp - cos_theta*cos_theta))
           if (par%clump_fully_inside) then
              !--- a clump that covers the apex cannot lie inside the cone.
              if (r_trial <= base_radius_in) cycle
              cos_theta_min = abs(cos_theta) * sqrt(1.0_wp - (base_radius_in/r_trial)**2) &
                            - sin_theta * (base_radius_in / r_trial)
              if (cos_theta_min < cos_cone_opening) cycle
           end if
           phi_az = twopi * rand_number()
           xc = r_trial * sin_theta * cos(phi_az)
           yc = r_trial * sin_theta * sin(phi_az)
           zc = r_trial * cos_theta
        else
           xc = (2.0_wp * rand_number() - 1.0_wp) * r_max_center
           yc = (2.0_wp * rand_number() - 1.0_wp) * r_max_center
           zc = (2.0_wp * rand_number() - 1.0_wp) * r_max_center
           d2 = xc*xc + yc*yc + zc*zc
           if (d2 > r_max_center2 .or. d2 < r_min_center2) cycle
        end if
     end if

     !--- cell in RSA grid (0-based)
     ig = min(rg-1, max(0, int((xc + sphere_R) / rg_cell)))
     jg = min(rg-1, max(0, int((yc + sphere_R) / rg_cell)))
     kg = min(rg-1, max(0, int((zc + sphere_R) / rg_cell)))

     !--- check 27 neighbors for overlap
     overlap = .false.
     outer: do kg2 = max(0,kg-1), min(rg-1,kg+1)
        do jg2 = max(0,jg-1), min(rg-1,jg+1)
           do ig2 = max(0,ig-1), min(rg-1,ig+1)
              icell_rsa = 1 + ig2 + jg2*rg + kg2*rg*rg
              jnb = head(icell_rsa)
              do while (jnb > 0)
                 dx = xc - cl_x(jnb);  dy = yc - cl_y(jnb);  dz = zc - cl_z(jnb)
                 d2 = dx*dx + dy*dy + dz*dz
                 if (profiles_active) then
                    sep_pair = rcl_trial + cl_radius(int(jnb,int64))
                    if (d2 < sep_pair*sep_pair) then
                       overlap = .true.;  exit outer
                    end if
                 else
                    if (d2 < min_sep2_uniform) then
                       overlap = .true.;  exit outer
                    end if
                 end if
                 jnb = nxt(jnb)
              end do
           end do
        end do
     end do outer
     if (overlap) cycle

     !--- accept
     icl   = icl + 1_int64
     stall = 0_int64
     cl_x(icl) = real(xc, dp);  cl_y(icl) = real(yc, dp);  cl_z(icl) = real(zc, dp)

     if (profiles_active) then
        cl_radius(icl)  = rcl_trial
        cl_radius2(icl) = rcl_trial * rcl_trial
        dens_factor     = shape_density(r_trial)
        cl_rhokap(icl)  = base_rhokap_in * dens_factor
     end if

     !--- insert into RSA linked list
     icell_rsa       = 1 + ig + jg*rg + kg*rg*rg
     nxt(int(icl))   = head(icell_rsa)
     head(icell_rsa) = int(icl)

     if (mod(icl, 1000000_int64) == 0_int64 .and. mpar%p_rank == 0) &
        write(*,'(a,i14,a,i14)') '   placed ', icl, ' / ', N_clumps
  end do

  if (mpar%p_rank == 0) &
     write(*,'(a,f6.1,a)') ' RSA done, acceptance rate = ', &
        real(N_clumps,wp)/real(n_attempts,wp)*100.0_wp, '%'

  deallocate(head, nxt)
  end subroutine generate_clumps
  !===========================================================================

  !===========================================================================
  subroutine build_clump_csr()
  !---------------------------------------------------------------------------
  ! Two-pass CSR construction.  All ranks allocate shared memory; h_rank=0
  ! fills it.  Caller handles barrier after return.
  !---------------------------------------------------------------------------
  implicit none
  integer        :: ncells, total_regs
  integer        :: i, j, k, imin, imax, jmin, jmax, kmin, kmax, icell
  integer(int64) :: icl, nreg
  integer,       allocatable :: cnt(:)
  integer        :: ierr

  !--- cg_list holds a clump index and cg_start a registration offset, both
  !--- 32-bit; a population beyond that range stops instead of wrapping.
  if (N_clumps > int(huge(0_int32), int64)) then
     if (mpar%p_rank == 0) write(*,'(a,i0,a,i0)') 'ERROR: N_clumps = ', N_clumps, &
        ' exceeds the 32-bit clump index of the search grid, ', huge(0_int32)
     flush(6)
     call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
  end if

  cgx = min(512, max(32, int(real(N_clumps,wp)**(1.0_wp/3.0_wp)) + 1))
  cgy = cgx;  cgz = cgx
  ncells = cgx * cgy * cgz

  cg_xmin = -(sphere_R + cl_radius_max);  cg_ymin = cg_xmin;  cg_zmin = cg_xmin
  cg_dx   = (2.0_wp*(sphere_R + cl_radius_max)) / real(cgx, wp)
  cg_dy   = cg_dx;  cg_dz = cg_dx
  cg_inv_dx = 1.0_wp / cg_dx
  cg_inv_dy = 1.0_wp / cg_dy
  cg_inv_dz = 1.0_wp / cg_dz

  call create_shared_mem(cg_start, [ncells + 1])

  if (mpar%h_rank == 0) then
     allocate(cnt(ncells), source=0)
     do icl = 1_int64, N_clumps
        call clump_cell_range(icl, imin, imax, jmin, jmax, kmin, kmax)
        do k = kmin, kmax
           do j = jmin, jmax
              do i = imin, imax
                 icell = cg_cell_idx(i, j, k)
                 cnt(icell) = cnt(icell) + 1
              end do
           end do
        end do
     end do
     nreg = sum(int(cnt, int64))
     if (nreg + 1_int64 > int(huge(0_int32), int64)) then
        write(*,'(a,i0,a)') 'ERROR: the clump search grid needs ', nreg, &
           ' registrations, beyond its 32-bit offsets; use fewer or smaller clumps.'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     end if
     cg_start(1) = 1
     do icell = 1, ncells
        cg_start(icell+1) = cg_start(icell) + cnt(icell)
     end do
  end if
  call MPI_BARRIER(mpar%hostcomm, ierr)

  total_regs = cg_start(ncells+1) - 1
  call create_shared_mem(cg_list, [total_regs])

  if (mpar%h_rank == 0) then
     cnt(:) = 0
     do icl = 1_int64, N_clumps
        call clump_cell_range(icl, imin, imax, jmin, jmax, kmin, kmax)
        do k = kmin, kmax
           do j = jmin, jmax
              do i = imin, imax
                 icell = cg_cell_idx(i, j, k)
                 cg_list(cg_start(icell) + cnt(icell)) = int(icl, int32)
                 cnt(icell) = cnt(icell) + 1
              end do
           end do
        end do
     end do
     deallocate(cnt)
     if (mpar%p_rank == 0) write(*,'(a,i12,a,i5,a)') &
           ' CSR grid: ', total_regs, ' registrations in ', cgx, '^3 cells.'
  end if

  end subroutine build_clump_csr
  !===========================================================================

  !===========================================================================
  pure subroutine clump_cell_range(icl, imin, imax, jmin, jmax, kmin, kmax)
  integer(int64), intent(in)  :: icl
  integer,        intent(out) :: imin, imax, jmin, jmax, kmin, kmax
  real(kind=wp) :: rx, ry, rz
  !--- the radius widened by the rounding of center +- radius, so that the
  !--- range never ends one cell short of the clump.
  rx = cl_radius(icl) + 4.0_wp*spacing(abs(cl_x(icl)) + abs(cg_xmin) + cl_radius(icl))
  ry = cl_radius(icl) + 4.0_wp*spacing(abs(cl_y(icl)) + abs(cg_ymin) + cl_radius(icl))
  rz = cl_radius(icl) + 4.0_wp*spacing(abs(cl_z(icl)) + abs(cg_zmin) + cl_radius(icl))
  imin = max(0, int((cl_x(icl) - cg_xmin - rx) * cg_inv_dx))
  imax = min(cgx-1, int((cl_x(icl) - cg_xmin + rx) * cg_inv_dx))
  jmin = max(0, int((cl_y(icl) - cg_ymin - ry) * cg_inv_dy))
  jmax = min(cgy-1, int((cl_y(icl) - cg_ymin + ry) * cg_inv_dy))
  kmin = max(0, int((cl_z(icl) - cg_zmin - rz) * cg_inv_dz))
  kmax = min(cgz-1, int((cl_z(icl) - cg_zmin + rz) * cg_inv_dz))
  end subroutine clump_cell_range
  !===========================================================================

  !===========================================================================
  ! Roots of |p + t k - center|^2 = R^2, from the start point p and the center
  ! as given (code length).  With r = p - center, a = k.k, b = r.k and the
  ! residual c = |r|^2 - R^2, the quarter discriminant D = b^2 - a c equals
  ! a R^2 - |r x k|^2.  Written after MoCHII_v1.20/src/clump_mod.f90
  ! (sphere_roots, 2026-12-04).
  !
  ! binary64 branch.  r is formed with one rounding of each component, then
  ! D in the form with the smaller rounding scale: b^2 - a c near the surface
  ! (|c| << R^2, where a R^2 and |r x k|^2 cancel), a R^2 - |r x k|^2 far
  ! from a small sphere (|r| >> R, where b^2 and a c cancel).  Bounds on the
  ! absolute errors, with e = 8 epsilon (several roundings and the
  ! approximate division of -no-prec-div):
  !   E_c = e (|r|^2 + R^2),  E_b = e sqrt(a) |r|,
  !   E(b^2 - a c)     = 2 |b| E_b + a E_c + e (b^2 + a |c|),
  !   E(a R^2 - |r x k|^2) = 2 |r x k| E_b + e (a R^2 + |r x k|^2).
  ! The branch is used when its result is accurate: a miss when D < -E; a
  ! hit when E <= ROOT_RTOL D and E_c <= ROOT_RTOL |c| (the root c/q and the
  ! chord 2 sqrt(D)/a then carry a relative error below ROOT_RTOL = 1e-11).
  !
  ! Near a surface (E_c > ROOT_RTOL |c|, within about 2e-4 R, where the sign
  ! of c rounds away in binary64) the residual c alone is recomputed in
  ! real128 from the original operands, where r = p - center is exact; b and
  ! the rest stay in binary64 and the bounds are taken again.
  !
  ! Full real128 branch when the bounds still fail: near tangency, and for a
  ! sphere smaller than about 4e-4 of its distance.  The shares of the two
  ! real128 steps are counted (clump_root_counts).  A certain miss is decided
  ! first, without square roots.
  !
  ! Returns the ordered signed roots entry <= exit, the forward chord
  ! exit - max(entry, 0) evaluated without subtracting the two roots
  ! (2 sqrt(D)/a when entry > 0), and hit = exit > max(0, entry).  A tangent
  ! has no path.
  !===========================================================================
  subroutine sphere_roots(px, py, pz, cx, cy, cz, kx, ky, kz, radius, entry, exit, chord, hit)
  real(kind=wp), intent(in)  :: px, py, pz, cx, cy, cz, kx, ky, kz, radius
  real(kind=wp), intent(out) :: entry, exit, chord
  logical,       intent(out) :: hit
  real(kind=wp), parameter :: E8 = 8.0_wp*epsilon(1.0_wp), ROOT_RTOL = 1.0e-11_wp
  real(kind=wp) :: rx, ry, rz, a, b, rr, c, cross2, disc, err, err_c, err_b, err_near, err_far
  real(kind=wp) :: q, root1, root2, sd
  entry = 0.0_wp; exit = 0.0_wp; chord = 0.0_wp; hit = .false.
  a = kx*kx + ky*ky + kz*kz
  if (a <= 0.0_wp) return
  root_calls = root_calls + 1_int64
  rx = px - cx;  ry = py - cy;  rz = pz - cz
  rr = rx*rx + ry*ry + rz*rz
  cross2 = (ry*kz-rz*ky)**2 + (rz*kx-rx*kz)**2 + (rx*ky-ry*kx)**2
  !--- a certain miss first, from a R^2 - |r x k|^2 and a bound free of
  !--- square roots (2 sqrt(x y) <= x + y); most calls end here.
  if (a*radius*radius - cross2 < -E8*(2.0_wp*cross2 + a*rr + a*radius*radius)) return
  b = rx*kx + ry*ky + rz*kz
  c = rr - radius*radius
  err_c = E8*(rr + radius*radius)
  if (b*b - a*c < -(E8*(2.0_wp*b*b + a*rr + a*abs(c)) + a*err_c)) return
  !--- near a surface the residual c is the only term that cancels
  if (err_c > ROOT_RTOL*abs(c)) then
     c = sphere_residual_real128(px, py, pz, cx, cy, cz, radius)
     err_c = 2.0_wp*epsilon(1.0_wp)*abs(c)
  end if
  err_b    = E8*sqrt(a*rr)
  err_near = 2.0_wp*abs(b)*err_b + a*err_c + E8*(b*b + a*abs(c))
  err_far  = 2.0_wp*sqrt(cross2)*err_b + E8*(a*radius*radius + cross2)
  if (err_near <= err_far) then
     disc = b*b - a*c;  err = err_near
  else
     disc = a*radius*radius - cross2;  err = err_far
  end if
  if (disc < -err) return                          ! a certain miss
  if (disc <= 0.0_wp .and. err <= 0.0_wp) return   ! an exact tangent: no path
  if (err <= ROOT_RTOL*disc .and. err_c <= ROOT_RTOL*abs(c)) then
     sd = sqrt(disc)
     q  = -b - sign(sd, b)
     root1 = q/a
     if (q == 0.0_wp) then
        root2 = root1
     else
        root2 = c/q
     end if
     entry = min(root1, root2)
     exit  = max(root1, root2)
     hit   = exit > max(0.0_wp, entry)
     if (.not. hit) return
     if (entry > 0.0_wp) then
        chord = 2.0_wp*sd/a
     else
        chord = exit
     end if
     return
  end if
  call sphere_roots_real128(px, py, pz, cx, cy, cz, kx, ky, kz, radius, entry, exit, chord, hit)
  end subroutine sphere_roots

  !--- |p - center|^2 - R^2 in real128 from the binary64 operands (p - center
  !--- is exact there), rounded once to binary64.
  real(kind=wp) function sphere_residual_real128(px, py, pz, cx, cy, cz, radius) result(c)
  !DIR$ ATTRIBUTES NOINLINE :: sphere_residual_real128
  real(kind=wp), intent(in) :: px, py, pz, cx, cy, cz, radius
  real(real128) :: rq(3)
  root_calls_residual = root_calls_residual + 1_int64
  rq = [real(px, real128) - real(cx, real128), real(py, real128) - real(cy, real128), &
        real(pz, real128) - real(cz, real128)]
  c = real(sum(rq*rq) - real(radius, real128)**2, wp)
  end function sphere_residual_real128

  !--- the roots, forward chord and hit of sphere_roots entirely in real128,
  !--- with the discriminant in the form chosen by rounding scale.
  subroutine sphere_roots_real128(px, py, pz, cx, cy, cz, kx, ky, kz, radius, entry, exit, chord, hit)
  !DIR$ ATTRIBUTES NOINLINE :: sphere_roots_real128
  real(kind=wp), intent(in)  :: px, py, pz, cx, cy, cz, kx, ky, kz, radius
  real(kind=wp), intent(out) :: entry, exit, chord
  logical,       intent(out) :: hit
  real(real128) :: rq(3), kq(3), aq, bq, cqq, dq, sq, qq, r1, r2, x2, rr2, r2c
  entry = 0.0_wp; exit = 0.0_wp; chord = 0.0_wp; hit = .false.
  root_calls_accurate = root_calls_accurate + 1_int64
  rq  = [real(px, real128) - real(cx, real128), real(py, real128) - real(cy, real128), &
         real(pz, real128) - real(cz, real128)]
  kq  = [real(kx, real128), real(ky, real128), real(kz, real128)]
  aq  = sum(kq*kq)
  bq  = sum(rq*kq)
  rr2 = sum(rq*rq)
  r2c = real(radius, real128)**2
  cqq = rr2 - r2c
  x2  = (rq(2)*kq(3)-rq(3)*kq(2))**2 + (rq(3)*kq(1)-rq(1)*kq(3))**2 + (rq(1)*kq(2)-rq(2)*kq(1))**2
  !--- b^2 - a c cancels for a distant small sphere, a R^2 - |r x k|^2 only
  !--- near the surface, where c (exact r) keeps b^2 - a c accurate
  if (bq*bq + aq*abs(cqq) <= aq*r2c + x2 + 2.0_real128*sqrt(x2*aq*rr2)) then
     dq = bq*bq - aq*cqq
  else
     dq = aq*r2c - x2
  end if
  if (dq <= 0.0_real128) return                   ! a tangent has zero path length
  sq = sqrt(dq)
  qq = -bq - sign(sq, bq)
  r1 = qq/aq
  if (qq == 0.0_real128) then
     r2 = r1
  else
     r2 = cqq/qq
  end if
  entry = real(min(r1, r2), wp)
  exit  = real(max(r1, r2), wp)
  hit   = max(r1, r2) > max(0.0_real128, min(r1, r2))
  if (.not. hit) return
  if (min(r1, r2) > 0.0_real128) then
     chord = real(2.0_real128*sq/aq, wp)
  else
     chord = real(max(r1, r2), wp)
  end if
  end subroutine sphere_roots_real128

  !--- numbers of sphere_roots evaluations on this rank that reached the
  !--- root stage or a miss decision, of those that took the full real128
  !--- branch, and of those whose residual was recomputed in real128.
  subroutine clump_root_counts(total, accurate, residual)
  integer(int64), intent(out) :: total, accurate, residual
  total = root_calls;  accurate = root_calls_accurate;  residual = root_calls_residual
  end subroutine clump_root_counts

  !===========================================================================

  !===========================================================================
  ! The roots of clump icl on the ray from (ox,oy,oz) along (kx,ky,kz); see
  ! sphere_roots.  chord is the forward chord from the ray origin.
  !===========================================================================
  subroutine clump_roots(ox, oy, oz, kx, ky, kz, icl, t_entry, t_exit, chord, hit)
  real(kind=wp),  intent(in)  :: ox, oy, oz, kx, ky, kz
  integer(int64), intent(in)  :: icl
  real(kind=wp),  intent(out) :: t_entry, t_exit, chord
  logical,        intent(out) :: hit
  call sphere_roots(ox, oy, oz, real(cl_x(icl),wp), real(cl_y(icl),wp), real(cl_z(icl),wp), &
                    kx, ky, kz, cl_radius(icl), t_entry, t_exit, chord, hit)
  end subroutine clump_roots
  !===========================================================================

  !===========================================================================
  ! Length of the part of clump icl on the ray from (ox,oy,oz) along
  ! (kx,ky,kz) that lies inside the domain sphere and at distances in
  ! [0, cap] (cap < 0: no cap), from real128 roots of the clump and of the
  ! domain sphere taken from the original operands.  Used where a chord
  ! is cut by the domain surface (near or far side) or by a cap, or begins
  ! at the search point: there the binary64 difference of two distances of
  ! order |p| would lose the precision of a short chord (a clump of radius
  ! 1e-10 cut by a cap at its center lost 8e-8 of its depth).  The near-side
  ! domain root itself bounds the chord, so no rounded entry distance of the
  ! walk enters the interval (a rounded entry cut 5e-7 of the depth of a
  ! clump of radius 1e-10 just inside the domain surface).
  !===========================================================================
  real(kind=wp) function clump_clipped_chord(ox, oy, oz, kx, ky, kz, icl, cap) result(len)
  !DIR$ ATTRIBUTES NOINLINE :: clump_clipped_chord
  real(kind=wp),  intent(in) :: ox, oy, oz, kx, ky, kz, cap
  integer(int64), intent(in) :: icl
  real(real128) :: e1, x1, e2, x2, lo, hi
  logical :: h1, h2
  len = 0.0_wp
  call sphere_roots_q(ox, oy, oz, real(cl_x(icl),wp), real(cl_y(icl),wp), real(cl_z(icl),wp), &
                      kx, ky, kz, cl_radius(icl), e1, x1, h1)
  if (.not. h1) return
  call sphere_roots_q(ox, oy, oz, 0.0_wp, 0.0_wp, 0.0_wp, kx, ky, kz, sphere_R, e2, x2, h2)
  if (.not. h2) return
  lo = max(e1, e2, 0.0_real128)
  hi = min(x1, x2)
  if (cap >= 0.0_wp) hi = min(hi, real(cap, real128))
  if (hi > lo) len = real(hi - lo, wp)
  end function clump_clipped_chord

  !--- the two signed roots of |p + t k - c|^2 = R^2 in real128 from the
  !--- binary64 operands (hit = .false. for a miss or a tangent), with the
  !--- discriminant in the form of smaller rounding scale (sphere_roots_real128)
  subroutine sphere_roots_q(px, py, pz, cx, cy, cz, kx, ky, kz, radius, entry, exit, hit)
  real(kind=wp), intent(in)  :: px, py, pz, cx, cy, cz, kx, ky, kz, radius
  real(real128), intent(out) :: entry, exit
  logical,       intent(out) :: hit
  real(real128) :: rq(3), kq(3), aq, bq, cqq, dq, sq, qq, r1, r2, x2, rr2, r2c
  entry = 0.0_real128;  exit = 0.0_real128;  hit = .false.
  rq  = [real(px, real128) - real(cx, real128), real(py, real128) - real(cy, real128), &
         real(pz, real128) - real(cz, real128)]
  kq  = [real(kx, real128), real(ky, real128), real(kz, real128)]
  aq  = sum(kq*kq)
  if (aq <= 0.0_real128) return
  bq  = sum(rq*kq)
  rr2 = sum(rq*rq)
  r2c = real(radius, real128)**2
  cqq = rr2 - r2c
  x2  = (rq(2)*kq(3)-rq(3)*kq(2))**2 + (rq(3)*kq(1)-rq(1)*kq(3))**2 + (rq(1)*kq(2)-rq(2)*kq(1))**2
  if (bq*bq + aq*abs(cqq) <= aq*r2c + x2 + 2.0_real128*sqrt(x2*aq*rr2)) then
     dq = bq*bq - aq*cqq
  else
     dq = aq*r2c - x2
  end if
  if (dq <= 0.0_real128) return
  sq = sqrt(dq)
  qq = -bq - sign(sq, bq)
  r1 = qq/aq
  if (qq == 0.0_real128) then
     r2 = r1
  else
     r2 = cqq/qq
  end if
  entry = min(r1, r2);  exit = max(r1, r2);  hit = .true.
  end subroutine sphere_roots_q
  !===========================================================================

  !===========================================================================
  ! Forward distance from (xp,yp,zp) along (kx,ky,kz) to the surface of the
  ! domain sphere of radius sphere_R.  An inward start on the surface crosses
  ! the sphere; an outward or tangent start returns zero.
  !===========================================================================
  real(kind=wp) function sphere_exit_dist(xp, yp, zp, kx, ky, kz) result(distance)
  real(kind=wp), intent(in) :: xp, yp, zp, kx, ky, kz
  real(kind=wp) :: entry, exit, chord
  logical :: hit
  call sphere_roots(xp, yp, zp, 0.0_wp, 0.0_wp, 0.0_wp, kx, ky, kz, sphere_R, entry, exit, chord, hit)
  distance = max(0.0_wp, exit)
  end function sphere_exit_dist
  !===========================================================================

  !===========================================================================
  ! Forward interval [t_in, t_out] of the ray from (xp,yp,zp) along
  ! (kx,ky,kz) inside the domain sphere: t_in = max(0, entry root), t_out =
  ! the exit root; t_out <= t_in when the ray misses the domain or leaves it.
  !===========================================================================
  subroutine domain_interval(xp, yp, zp, kx, ky, kz, t_in, t_out)
  real(kind=wp), intent(in)  :: xp, yp, zp, kx, ky, kz
  real(kind=wp), intent(out) :: t_in, t_out
  real(kind=wp) :: entry, exit, chord
  logical :: hit
  call sphere_roots(xp, yp, zp, 0.0_wp, 0.0_wp, 0.0_wp, kx, ky, kz, sphere_R, entry, exit, chord, hit)
  t_in = max(0.0_wp, entry)
  t_out = 0.0_wp
  if (hit) t_out = exit
  end subroutine domain_interval
  !===========================================================================

  !===========================================================================
  ! Nearest clump on the ray from (ox,oy,oz) along (kx,ky,kz) after the walk
  ! has reached the distance t_origin on it, up to t_max beyond that point.
  ! The search runs through the CSR grid (Amanatides & Woo 1987) from the
  ! cell of ox + t_origin k; the roots are taken on the ray from (ox,oy,oz)
  ! and shifted by t_origin, so the moved point adds no rounding to an
  ! intersection.  Clump skip_icl (0: none) is excluded (the one just left).
  ! A containing clump or an inward start on a surface enters at zero.
  ! Returns the entry and exit distances from the search point (exit clipped
  ! to t_max) and the forward chord t_chord from one root evaluation, clipped
  ! to t_max - t_entry.  A miss returns found = .false. and zeros.
  !===========================================================================
  subroutine next_clump_on_ray(ox, oy, oz, t_origin, kx, ky, kz, skip_icl, t_max, &
                               t_entry, t_exit, t_chord, icl_found, found)
  real(kind=wp),  intent(in)  :: ox, oy, oz, t_origin, kx, ky, kz, t_max
  integer(int64), intent(in)  :: skip_icl
  real(kind=wp),  intent(out) :: t_entry, t_exit, t_chord
  integer(int64), intent(out) :: icl_found
  logical,        intent(out) :: found
  real(kind=wp)  :: origin(3), direction(3), crossing(3), increment(3), cmin(3), width(3), inv(3)
  real(kind=wp)  :: d, te, tx, ch, best, best_exit, best_chord
  integer        :: cell(3), stride(3), ncg(3), axis, icell, ip
  integer(int64) :: icl
  logical        :: hit
  t_entry = 0.0_wp; t_exit = 0.0_wp; t_chord = 0.0_wp; icl_found = 0_int64; found = .false.
  if (cgx <= 0 .or. t_max < 0.0_wp) return
  direction = [kx, ky, kz]
  if (all(direction == 0.0_wp)) return
  origin = [ox + t_origin*kx, oy + t_origin*ky, oz + t_origin*kz]
  cmin   = [cg_xmin, cg_ymin, cg_zmin]
  width  = [cg_dx, cg_dy, cg_dz]
  inv    = [cg_inv_dx, cg_inv_dy, cg_inv_dz]
  ncg    = [cgx, cgy, cgz]
  do axis = 1, 3
     cell(axis) = max(0, min(ncg(axis)-1, floor((origin(axis) - cmin(axis))*inv(axis))))
     if (direction(axis) > 0.0_wp) then
        stride(axis)    = 1
        crossing(axis)  = (cmin(axis) + real(cell(axis)+1,wp)*width(axis) - origin(axis))/direction(axis)
        increment(axis) = width(axis)/direction(axis)
     else if (direction(axis) < 0.0_wp) then
        stride(axis)    = -1
        crossing(axis)  = (cmin(axis) + real(cell(axis),wp)*width(axis) - origin(axis))/direction(axis)
        increment(axis) = -width(axis)/direction(axis)
     else
        stride(axis)    = 0
        crossing(axis)  = hugest
        increment(axis) = hugest
     end if
  end do
  d = 0.0_wp; best = hugest; best_exit = 0.0_wp; best_chord = 0.0_wp
  do
     if (d > best .or. d > t_max) exit
     icell = cg_cell_idx(cell(1), cell(2), cell(3))
     do ip = cg_start(icell), cg_start(icell+1) - 1
        icl = int(cg_list(ip), int64)
        if (icl == skip_icl) cycle
        call clump_roots(ox, oy, oz, kx, ky, kz, icl, te, tx, ch, hit)
        if (.not. hit) cycle
        te = te - t_origin;  tx = tx - t_origin
        if (tx <= 0.0_wp) cycle                    ! behind the search point
        if (te < 0.0_wp) ch = tx                   ! the search point is inside
        te = max(0.0_wp, te)                       ! inward surface starts enter at zero
        if (te < best .and. te <= t_max) then
           best = te; best_exit = tx; best_chord = ch; icl_found = icl
        end if
     end do
     axis = minloc(crossing, dim=1)
     d = crossing(axis)
     cell(axis) = cell(axis) + stride(axis)
     if (cell(axis) < 0 .or. cell(axis) >= ncg(axis)) exit
     crossing(axis) = crossing(axis) + increment(axis)
  end do
  if (icl_found > 0_int64) then
     found   = .true.
     t_entry = best
     t_exit  = min(best_exit, t_max)
     t_chord = max(0.0_wp, min(best_chord, t_max - best))
  end if
  end subroutine next_clump_on_ray
  !===========================================================================

  !===========================================================================
  subroutine check_clump_overlap()
  !---------------------------------------------------------------------------
  ! Scan clump pairs through the CSR grid for an overlap.  The walks assume
  ! non-overlapping clumps (in an overlap they would use the opacity of one
  ! clump only), so a loaded population with an overlapping pair stops the
  ! run.  Touching clumps are accepted: a pair overlaps when its center
  ! distance is below (r_i + r_j)(1 - 1e-12).  RSA-generated populations
  ! never overlap.
  !---------------------------------------------------------------------------
  implicit none
  real(kind=dp), parameter :: TOUCH_RTOL = 1.0e-12_dp
  integer        :: imin, imax, jmin, jmax, kmin, kmax
  integer        :: i, j, k, icell, ip
  integer(int64) :: icl_i, icl_j, pair(2)
  real(kind=dp)  :: dx, dy, dz, dist2, r_sum
  integer        :: ierr

  pair = 0_int64
  if (mpar%p_rank == 0) then
     outer: do icl_i = 1_int64, N_clumps
        call clump_cell_range(icl_i, imin, imax, jmin, jmax, kmin, kmax)
        do k = kmin, kmax
           do j = jmin, jmax
              do i = imin, imax
                 icell = cg_cell_idx(i, j, k)
                 do ip = cg_start(icell), cg_start(icell+1) - 1
                    icl_j = int(cg_list(ip), int64)
                    if (icl_j <= icl_i) cycle
                    dx    = cl_x(icl_j) - cl_x(icl_i)
                    dy    = cl_y(icl_j) - cl_y(icl_i)
                    dz    = cl_z(icl_j) - cl_z(icl_i)
                    dist2 = dx*dx + dy*dy + dz*dz
                    r_sum = real(cl_radius(icl_i) + cl_radius(icl_j), dp)*(1.0_dp - TOUCH_RTOL)
                    if (dist2 < r_sum*r_sum) then
                       pair = [icl_i, icl_j]
                       exit outer
                    end if
                 end do
              end do
           end do
        end do
     end do outer
     if (pair(1) > 0_int64) then
        write(*,'(a,i0,a,i0,a)') 'ERROR: clumps ', pair(1), ' and ', pair(2), &
           ' overlap; the clump medium requires non-overlapping clumps.'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     end if
  end if
  call MPI_BARRIER(MPI_COMM_WORLD, ierr)
  end subroutine check_clump_overlap
  !===========================================================================

  !===========================================================================
  subroutine check_table_rows()
  !---------------------------------------------------------------------------
  ! The rules of the generator (generate_clumps) applied to a loaded table,
  ! on p_rank 0 before the broadcast and after the conversion of a density
  ! column.  Every row needs finite coordinates, a finite radius > 0 and a
  ! finite opacity >= 0 (zero: a transparent clump).  With
  ! par%clump_fully_inside every clump lies in the shell: d + r <= rmax and,
  ! with rmin > 0, d - r >= rmin; without it only the centers lie in the
  ! shell (rmin <= d <= rmax), and the walks cut the chords at rmax.  Each
  ! bound has the relative tolerance 1e-12, so clumps tangent to a boundary
  ! (or centers on it) are accepted; with rmin = 0 a clump may contain the
  ! origin.  A violation stops the run with the row.
  !---------------------------------------------------------------------------
  implicit none
  real(kind=wp), parameter :: BOUND_RTOL = 1.0e-12_wp
  integer(int64) :: i
  real(kind=wp)  :: d
  integer        :: ierr
  character(len=160) :: why
  do i = 1_int64, N_clumps
     why = ''
     if (.not. (finite(cl_x(i)) .and. finite(cl_y(i)) .and. finite(cl_z(i)))) then
        why = 'has a center that is not a finite number'
     else if (.not. finite(cl_radius(i)) .or. cl_radius(i) <= 0.0_wp) then
        why = 'has a radius that is not a finite number > 0'
     else if (.not. finite(cl_rhokap(i)) .or. cl_rhokap(i) < 0.0_wp) then
        why = 'has an opacity that is not a finite number >= 0'
     else
        d = sqrt(cl_x(i)**2 + cl_y(i)**2 + cl_z(i)**2)
        if (par%clump_fully_inside) then
           if (d + cl_radius(i) > sphere_R*(1.0_wp + BOUND_RTOL)) then
              why = 'crosses the outer boundary rmax (clump_fully_inside = .true.)'
           else if (r_min_clump > 0.0_wp .and. d - cl_radius(i) < r_min_clump*(1.0_wp - BOUND_RTOL)) then
              why = 'crosses the inner boundary rmin (clump_fully_inside = .true.)'
           end if
        else
           if (d > sphere_R*(1.0_wp + BOUND_RTOL) .or. d < r_min_clump*(1.0_wp - BOUND_RTOL)) then
              why = 'has its center outside the shell rmin <= d <= rmax'
           end if
        end if
     end if
     if (len_trim(why) > 0) then
        write(*,'(a,i0,2a)') 'ERROR: clump_input_file: clump ', i, ' ', trim(why)
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     end if
  end do
  contains
     !--- finite (not Inf or NaN) from the exponent bits of the binary64
     !--- value, which no fast-math setting can fold away
     pure logical function finite(x)
     real(kind=wp), intent(in) :: x
     finite = iand(ishft(transfer(x, 0_int64), -52), 2047_int64) /= 2047_int64
     end function finite
  end subroutine check_table_rows
  !===========================================================================

  !===========================================================================
  subroutine refuse_generation_keys_with_table()
  !---------------------------------------------------------------------------
  ! A clump table fixes positions, radii and opacities; the keys that
  ! prescribe a generated population (radius, count, filling factors,
  ! profiles and their coefficients, the cone, the opacity of each clump)
  ! would be ignored, so they stop the run.
  ! par%taumax / par%tauhomo remain valid: they rescale the table opacities.
  !---------------------------------------------------------------------------
  implicit none
  character(len=256) :: keys
  integer :: ierr
  keys = ''
  if (par%clump_radius > 0.0_wp)   keys = trim(keys)//' clump_radius'
  if (par%clump_N_clumps > 0)      keys = trim(keys)//' clump_N_clumps'
  if (par%clump_f_vol > 0.0_wp)    keys = trim(keys)//' clump_f_vol'
  if (par%clump_f_cov > 0.0_wp)    keys = trim(keys)//' clump_f_cov'
  if (par%clump_tau0 > 0.0_wp)     keys = trim(keys)//' clump_tau0'
  if (par%clump_ndust > 0.0_wp)    keys = trim(keys)//' clump_ndust'
  if (par%clump_nH > 0.0_wp)       keys = trim(keys)//' clump_nH'
  if (par%cone_opening > 0.0_wp .and. par%cone_opening < 90.0_wp) keys = trim(keys)//' cone_opening'
  if (trim(par%clump_radius_profile)  /= 'constant') keys = trim(keys)//' clump_radius_profile'
  if (trim(par%clump_density_profile) /= 'constant') keys = trim(keys)//' clump_density_profile'
  if (trim(par%clump_number_profile)  /= 'constant') keys = trim(keys)//' clump_number_profile'
  if (len_trim(par%clump_profile_file) > 0)          keys = trim(keys)//' clump_profile_file'
  if (par%clump_radius_alpha  /= 0.0_wp) keys = trim(keys)//' clump_radius_alpha'
  if (par%clump_density_alpha /= 0.0_wp) keys = trim(keys)//' clump_density_alpha'
  if (par%clump_number_alpha  /= 0.0_wp) keys = trim(keys)//' clump_number_alpha'
  if (par%clump_radius_r0  > 0.0_wp) keys = trim(keys)//' clump_radius_r0'
  if (par%clump_density_r0 > 0.0_wp) keys = trim(keys)//' clump_density_r0'
  if (par%clump_number_r0  > 0.0_wp) keys = trim(keys)//' clump_number_r0'
  if (len_trim(keys) > 0) then
     if (mpar%p_rank == 0) write(*,'(3a)') 'ERROR: par%clump_input_file is given together with', &
        trim(keys), '; these keys prescribe a generated population and would be ignored.'
     flush(6)
     call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
  end if
  end subroutine refuse_generation_keys_with_table
  !===========================================================================

  !===========================================================================
  subroutine active_set_at_point(xp, yp, zp, active, n_active)
  !---------------------------------------------------------------------------
  ! Return all clump indices containing point (xp,yp,zp).  active(1:n_active)
  ! are the 1-based clump indices.  Used to set photon%icell_clump at birth.
  !---------------------------------------------------------------------------
  implicit none
  real(kind=wp),  intent(in)  :: xp, yp, zp
  integer(int64), intent(out) :: active(:)
  integer,        intent(out) :: n_active

  integer        :: ci, cj, ck, i, j, k, icell, ip
  integer(int64) :: icl
  real(kind=dp)  :: rx, ry, rz

  n_active = 0
  if (cgx <= 0) return
  ci = max(0, min(cgx-1, int((xp - cg_xmin) * cg_inv_dx)))
  cj = max(0, min(cgy-1, int((yp - cg_ymin) * cg_inv_dy)))
  ck = max(0, min(cgz-1, int((zp - cg_zmin) * cg_inv_dz)))

  do k = max(0, ck-1), min(cgz-1, ck+1)
     do j = max(0, cj-1), min(cgy-1, cj+1)
        do i = max(0, ci-1), min(cgx-1, ci+1)
           icell = cg_cell_idx(i, j, k)
           do ip = cg_start(icell), cg_start(icell+1) - 1
              icl = int(cg_list(ip), int64)
              rx  = real(xp, dp) - cl_x(icl)
              ry  = real(yp, dp) - cl_y(icl)
              rz  = real(zp, dp) - cl_z(icl)
              if (rx*rx + ry*ry + rz*rz <= real(cl_radius2(icl), dp)) then
                 if (n_active == 0 .or. all(active(1:n_active) /= icl)) then
                    if (n_active < size(active)) then
                       n_active = n_active + 1
                       active(n_active) = icl
                    end if
                 end if
              end if
           end do
        end do
     end do
  end do
  end subroutine active_set_at_point
  !===========================================================================

  !===========================================================================
  subroutine destroy_clumps()
  implicit none
  ! destroy_shared_mem_all() frees the windows collectively; then nullify.
  call destroy_shared_mem_all()
  nullify(cl_x, cl_y, cl_z)
  nullify(cl_radius, cl_radius2, cl_rhokap)
  nullify(cg_start, cg_list)
  N_clumps = 0_int64
  end subroutine destroy_clumps
  !===========================================================================

  !===========================================================================
  ! Radial weights of a sphere of radius rc whose center is at distance d
  ! from the origin, up to the radius rlim (code length):
  !   w0 = int_0^rlim f(r) dr,   w2 = int_0^rlim f(r) r^2 dr,
  ! with f(r) the fraction of the shell of radius r inside the sphere
  ! (f = 1 for r < rc - d, f = (rc^2 - (r - d)^2)/(4 d r) for
  ! |d - rc| < r < d + rc).  kappa w0 is the direction mean of the radial
  ! optical depth from the origin through the sphere,
  ! (1/4 pi) int kappa dV/r^2, and 4 pi w2 the volume of the sphere inside
  ! rlim.  For a whole sphere (rlim >= d + rc)
  !   w0 = rc/2 + ((rc^2 - d^2)/(4 d)) ln|(d + rc)/(d - rc)|
  ! (rc at d = 0, rc/2 at d = rc, rc^3/(3 d^2) for d >> rc) and w2 = rc^3/3.
  ! Evaluated in s = r - d, where the limits of a whole sphere are exact:
  ! w2 by Gauss-Legendre (its integrand is a cubic in s, so 4 nodes are
  ! exact); w0 by 16-node Gauss-Legendre when the pole of f at r = 0 is
  ! farther from the interval than its length (relative error below 1e-24,
  ! and the closed form above would cancel for a small distant sphere),
  ! and by the closed form otherwise (d between rc/3 and 3 rc, no
  ! cancellation).
  !===========================================================================
  subroutine clump_radial_weights(d, rc, rlim, w0, w2)
  use mathlib, only : gauleg
  real(kind=wp), intent(in)  :: d, rc, rlim
  real(kind=wp), intent(out) :: w0, w2
  real(kind=wp), save :: x16(16), g16(16), x4(4), g4(4)
  logical,       save :: nodes_ready = .false.
  real(kind=wp) :: r_a, r_b, s_a, s_b, h, m, s, l1
  integer       :: i
  if (.not. nodes_ready) then
     call gauleg(-1.0_wp, 1.0_wp, x16, g16)
     call gauleg(-1.0_wp, 1.0_wp, x4, g4)
     nodes_ready = .true.
  end if
  w0 = 0.0_wp;  w2 = 0.0_wp
  if (rlim <= 0.0_wp .or. rc <= 0.0_wp) return
  !--- the part around the origin covered by the sphere (f = 1)
  if (d < rc) then
     l1 = min(rlim, rc - d)
     w0 = l1
     w2 = l1**3/3.0_wp
  end if
  if (d <= 0.0_wp) return
  !--- limits in s = r - d, decided there and not from d +- rc, which round
  !--- to d for a sphere smaller than the spacing of d
  if (d >= rc) then
     s_a = -rc
  else
     s_a = rc - 2.0_wp*d
  end if
  s_b = min(rc, rlim - d)
  if (s_b <= s_a) return
  r_a = d + s_a
  r_b = d + s_b
  h = 0.5_wp*(s_b - s_a)
  m = 0.5_wp*(s_b + s_a)
  do i = 1, 4
     s  = m + h*x4(i)
     w2 = w2 + h*g4(i)*(rc - s)*(rc + s)*(d + s)/(4.0_wp*d)
  end do
  if (r_a >= s_b - s_a) then
     do i = 1, 16
        s  = m + h*x16(i)
        w0 = w0 + h*g16(i)*(rc - s)*(rc + s)/(4.0_wp*d*(d + s))
     end do
  else
     w0 = w0 + 0.5_wp*(r_b - r_a) - (r_b - r_a)*(r_b + r_a)/(8.0_wp*d)
     if (r_a > 0.0_wp) w0 = w0 + (rc - d)*(rc + d)/(4.0_wp*d)*log(r_b/r_a)
  end if
  end subroutine clump_radial_weights
  !===========================================================================

  !===========================================================================
  subroutine compute_clump_scalars(tauhomo_out, taumax_out)
  !---------------------------------------------------------------------------
  ! System-level dust optical depths of the realized population, from the
  ! dust inside rmax (clump_radial_weights):
  !   taumax  = sum_i kappa_i w0_i: the radial optical depth from the
  !             origin to rmax, averaged over all directions (each clump
  !             exactly, not a sample of directions);
  !   tauhomo = sum_i kappa_i (V_i/V_shell)(rmax - rmin) = sum_i kappa_i 3 w2_i
  !             /(rmax^2 + rmax rmin + rmin^2): the radial depth of the same
  !             dust spread uniformly over the shell, with V_i the part of
  !             clump i inside rmax.
  ! Both differ from the Cartesian pole depth (one ray along +z), which
  ! grid_mod_clump prints as a diagnostic.  Computed on p_rank 0, then
  ! broadcast.
  !---------------------------------------------------------------------------
  implicit none
  real(kind=wp), intent(out) :: tauhomo_out, taumax_out
  integer        :: ierr
  integer(int64) :: i
  real(kind=wp)  :: shell_R2_factor, w0, w2, d
  real(kind=wp)  :: vals(2)

  shell_R2_factor = sphere_R**2 + sphere_R*r_min_clump + r_min_clump**2

  vals(:) = 0.0_wp
  if (mpar%p_rank == 0 .and. N_clumps > 0_int64) then
     do i = 1_int64, N_clumps
        d = sqrt(cl_x(i)**2 + cl_y(i)**2 + cl_z(i)**2)
        call clump_radial_weights(d, cl_radius(i), sphere_R, w0, w2)
        vals(1) = vals(1) + cl_rhokap(i) * 3.0_wp*w2/shell_R2_factor
        vals(2) = vals(2) + cl_rhokap(i) * w0
     end do
  end if
  call MPI_BCAST(vals, 2, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)

  tauhomo_out = vals(1)
  taumax_out  = vals(2)
  end subroutine compute_clump_scalars
  !===========================================================================


  !===========================================================================
  subroutine write_clumps_info(fname)
  !---------------------------------------------------------------------------
  ! Write clump positions and dust opacity to a FITS/HDF5 binary table.
  ! Called only on p_rank == 0 after init_clumps().
  !   HDU 2 (BinTable): columns X, Y, Z [code units]; R_CLUMP, RHOKAP written
  !   only when non-constant (otherwise captured by header keywords).
  !---------------------------------------------------------------------------
  use define
  use iofile_mod
  implicit none
  character(len=*), intent(in) :: fname

  type(io_file_type) :: iofh
  integer :: status, bitpix
  real(kind=real64), allocatable :: tmp(:)
  integer(int64) :: ncl, i
  real(kind=wp)  :: f_vol_actual, f_cov_actual
  real(kind=wp)  :: rcl_min, rcl_max, rcl_mean, tau_mean
  real(kind=wp)  :: kap_min_w, kap_max_w, kap_mean_w
  logical        :: write_radius, write_rhokap

  status = 0
  ncl    = N_clumps
  bitpix = -64

  if (clumps_from_file .or. profiles_active) then
     f_vol_actual = 0.0_wp
     f_cov_actual = 0.0_wp
     do i = 1_int64, ncl
        f_vol_actual = f_vol_actual + cl_radius(i)**3
        f_cov_actual = f_cov_actual + cl_radius(i)**2
     end do
     f_vol_actual = f_vol_actual / max(cube_difference(sphere_R, r_min_clump), tiny(1.0_wp))
     f_cov_actual = 0.75_wp * f_cov_actual / &
                    max(sphere_R**2 + sphere_R*r_min_clump + r_min_clump**2, tiny(1.0_wp))
  else
     f_vol_actual = real(ncl,wp) * cl_radius_max**3 / &
                    max(cube_difference(sphere_R, r_min_clump), tiny(1.0_wp))
     f_cov_actual = 0.75_wp * real(ncl,wp) * cl_radius_max**2 / &
                    max(sphere_R**2 + sphere_R*r_min_clump + r_min_clump**2, tiny(1.0_wp))
  end if

  rcl_min  = huge(1.0_wp);  rcl_max = 0.0_wp;  rcl_mean = 0.0_wp;  tau_mean = 0.0_wp
  do i = 1_int64, ncl
     rcl_min  = min(rcl_min,  cl_radius(i))
     rcl_max  = max(rcl_max,  cl_radius(i))
     rcl_mean = rcl_mean + cl_radius(i)
     tau_mean = tau_mean + cl_rhokap(i) * cl_radius(i)
  end do
  if (ncl > 0_int64) then
     rcl_mean = rcl_mean / real(ncl, wp)
     tau_mean = tau_mean / real(ncl, wp)
  end if

  if (mpar%p_rank == 0) then
     write(*,'(a,es12.4)') ' Clumps: realized f_vol      = ', f_vol_actual
     write(*,'(a,es12.4)') ' Clumps: realized f_cov      = ', f_cov_actual
     write(*,'(a,3es12.4)')' Clumps: r_cl min/mean/max   = ', rcl_min, rcl_mean, rcl_max
     write(*,'(a,es12.4)') ' Clumps: mean tau_per_clump  = ', tau_mean
  end if

  !--- a requested clump table that cannot be written stops the run, as the
  !--- observer and sightline products do.
  status = 0
  call io_open_new(iofh, trim(fname), status)
  if (status /= 0) error stop 'Cannot create output file '//trim(fname)

  allocate(tmp(ncl))
  tmp = cl_x(1:ncl)
  call io_write_table_column(iofh, 'X', tmp, status, bitpix)
  tmp = cl_y(1:ncl)
  call io_write_table_column(iofh, 'Y', tmp, status, bitpix)
  tmp = cl_z(1:ncl)
  call io_write_table_column(iofh, 'Z', tmp, status, bitpix)

  kap_min_w  = minval(cl_rhokap(1:ncl))
  kap_max_w  = maxval(cl_rhokap(1:ncl))
  kap_mean_w = sum(cl_rhokap(1:ncl)) / max(real(ncl,wp), 1.0_wp)

  !--- a column unless every clump has the same value, so a population read
  !--- back is the written one.
  write_radius = rcl_max   > rcl_min
  write_rhokap = kap_max_w > kap_min_w

  if (write_radius) then
     tmp = cl_radius(1:ncl)
     call io_write_table_column(iofh, 'R_CLUMP', tmp, status, bitpix)
  end if
  if (write_rhokap) then
     tmp = cl_rhokap(1:ncl)
     call io_write_table_column(iofh, 'RHOKAP', tmp, status, bitpix)
  end if
  deallocate(tmp)

  call io_put_keyword(iofh, 'N_CLUMPS', ncl,                'number of clumps (realized)',         status)
  call io_put_keyword(iofh, 'SPHERE_R', sphere_R,           'outer sphere radius [code units]',     status)
  call io_put_keyword(iofh, 'RMIN',     r_min_clump,        'inner placement radius [code units]',  status)
  call io_put_keyword(iofh, 'CL_RAD',   cl_radius_max,      'clump radius (max) [code units]',      status)
  call io_put_keyword(iofh, 'F_VOL',    f_vol_actual,       'volume filling factor (realized)',     status)
  call io_put_keyword(iofh, 'F_COV',    f_cov_actual,       'covering factor (realized)',           status)
  call io_put_keyword(iofh, 'TAU0',     par%clump_tau0,     'dust tau of one clump (center->surf)', status)
  call io_put_keyword(iofh, 'RHOKAP',   cl_rhokap_ref,      'dust opacity/code-unit (reference)',   status)
  call io_put_keyword(iofh, 'RMAX',     par%rmax,           'outer sphere radius input (par%rmax)', status)
  call io_put_keyword(iofh, 'IN_FCOV',  par%clump_f_cov,    'covering factor (input)',              status)
  call io_put_keyword(iofh, 'IN_FVOL',  par%clump_f_vol,    'volume filling factor (input)',        status)
  call io_put_keyword(iofh, 'IN_NCL',   par%clump_N_clumps, 'N_clumps (input)',                     status)
  call io_put_keyword(iofh, 'IN_NDUST', par%clump_ndust,    'clump dust density input',             status)
  call io_put_keyword(iofh, 'IN_NH',    par%clump_nH,       'clump nH density input [cm^-3]',       status)
  call io_put_keyword(iofh, 'DISTUNIT', par%distance_unit,  'Distance Unit',                        status)
  call io_put_keyword(iofh, 'DIST_CM',  par%distance2cm,    'Distance Unit (cm)',                   status)

  call io_close(iofh, status)
  if (status /= 0) error stop 'Cannot write output file '//trim(fname)
  if (mpar%p_rank == 0) write(*,'(2a)') ' Clumps saved to ', trim(fname)
  end subroutine write_clumps_info
  !===========================================================================

  !===========================================================================
  subroutine read_clump_column_or_keyword(iofh, colnames, keyname, scratch, ncl, dst, found_name)
  !---------------------------------------------------------------------------
  ! Try each comma-separated column name in `colnames`; the first present is
  ! read into `dst`.  If none is present, fall back to header keyword
  ! `keyname` and fill `dst` uniformly.  Optional found_name returns the used
  ! column name (or empty for the keyword fallback).
  !---------------------------------------------------------------------------
  use iofile_mod
  implicit none
  type(io_file_type), intent(in)             :: iofh
  character(len=*),   intent(in)             :: colnames, keyname
  real(real64),       intent(inout)          :: scratch(:)
  integer(int64),     intent(in)             :: ncl
  real(kind=wp),      intent(out)            :: dst(:)
  character(len=*),   intent(out),  optional :: found_name

  integer            :: status, colnum, ierr, ks, ke, lstr
  real(kind=wp)      :: keyval
  character(len=80)  :: cmt
  character(len=64)  :: candidate
  character(len=64)  :: tried
  logical            :: found

  found = .false.
  tried = ''
  if (present(found_name)) found_name = ''
  lstr  = len_trim(colnames)
  ks    = 1
  do while (ks <= lstr .and. .not. found)
     ke = index(colnames(ks:lstr), ',')
     if (ke == 0) then
        candidate = adjustl(colnames(ks:lstr))
        ks = lstr + 1
     else
        candidate = adjustl(colnames(ks:ks+ke-2))
        ks = ks + ke
     end if
     if (len_trim(candidate) == 0) cycle
     tried = trim(tried)//' '//trim(candidate)
     status = 0
     call io_get_column_number(iofh, trim(candidate), colnum, status)
     if (status == 0) then
        call io_read_table_column(iofh, colnum, scratch, status)
        dst(1:ncl) = real(scratch(1:ncl), wp)
        if (present(found_name)) found_name = trim(candidate)
        found = .true.
     end if
  end do

  if (.not. found) then
     status = 0
     call io_get_keyword(iofh, trim(keyname), keyval, status, cmt)
     if (status /= 0) then
        write(*,'(5a)') 'ERROR: clump_input_file is missing every column in {', &
             trim(adjustl(tried)), ' } and header keyword ', trim(keyname), &
             '; cannot fall back to a constant value'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     end if
     dst(1:ncl) = keyval
  end if
  end subroutine read_clump_column_or_keyword
  !===========================================================================

  !===========================================================================
  subroutine read_clumps_info(fname, R_sphere)
  !---------------------------------------------------------------------------
  ! Read a clump population from a FITS/HDF5 file written by write_clumps_info
  ! (or the python make_clumps.py generator).  Reads X, Y, Z (mandatory) and
  ! R_CLUMP, RHOKAP (for each clump, or via header keywords CL_RAD / RHOKAP).  A
  ! DENSITY/DENS column is converted to opacity via cext_dust * distance2cm.
  ! Builds the CSR grid.  Sets clumps_from_file = .true.
  !---------------------------------------------------------------------------
  use define
  use iofile_mod
  use mpi
  implicit none
  character(len=*), intent(in) :: fname
  real(kind=wp),    intent(in) :: R_sphere

  type(io_file_type) :: iofh
  integer        :: status, ierr, colnum
  integer(int64) :: ncl, i
  real(kind=real64), allocatable :: tmp(:)
  character(len=80)  :: cmt
  character(len=64)  :: rhokap_colname
  character(len=128) :: distunit_file
  real(kind=wp)      :: distcm_file
  logical            :: rhokap_is_density, distance_unit_ok, user_set_distunit
  character(len=:), allocatable :: resolved_fname

  status   = 0
  sphere_R = R_sphere
  base_radius_in   = par%clump_radius
  profiles_active  = .false.
  clumps_from_file = .true.
  r_min_clump      = max(0.0_wp, par%rmin)

  resolved_fname = io_resolve_filename(fname)

  if (mpar%p_rank == 0) then
     write(*,'(2a)') ' Clumps: reading from ', resolved_fname
     call io_open_old(iofh, resolved_fname, status)
     if (status /= 0) then
        write(*,'(2a)') 'ERROR: cannot open clump_input_file: ', resolved_fname
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     end if
     call io_move_to_next_section(iofh, status)
     if (status /= 0) then
        write(*,'(a)') 'ERROR: clump_input_file: cannot reach binary-table HDU 2'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     end if
     call io_get_keyword(iofh, 'N_CLUMPS', ncl, status, cmt)
     if (status /= 0 .or. ncl <= 0_int64) then
        write(*,'(a)') 'ERROR: clump_input_file: N_CLUMPS keyword missing or <= 0'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     end if
  end if
  call MPI_BCAST(ncl, 1, MPI_INTEGER8, 0, MPI_COMM_WORLD, ierr)
  N_clumps = ncl

  call create_shared_mem(cl_x,       [int(N_clumps)])
  call create_shared_mem(cl_y,       [int(N_clumps)])
  call create_shared_mem(cl_z,       [int(N_clumps)])
  call create_shared_mem(cl_radius,  [int(N_clumps)])
  call create_shared_mem(cl_radius2, [int(N_clumps)])
  call create_shared_mem(cl_rhokap,  [int(N_clumps)])

  if (mpar%p_rank == 0) then
     allocate(tmp(ncl))

     call io_get_column_number(iofh, 'X', colnum, status)
     call io_read_table_column(iofh, colnum, tmp, status)
     cl_x = real(tmp, dp)
     call io_get_column_number(iofh, 'Y', colnum, status)
     call io_read_table_column(iofh, colnum, tmp, status)
     cl_y = real(tmp, dp)
     call io_get_column_number(iofh, 'Z', colnum, status)
     call io_read_table_column(iofh, colnum, tmp, status)
     cl_z = real(tmp, dp)

     call read_clump_column_or_keyword(iofh, 'R_CLUMP',             'CL_RAD', tmp, ncl, cl_radius)
     call read_clump_column_or_keyword(iofh, 'RHOKAP,DENSITY,DENS', 'RHOKAP', tmp, ncl, cl_rhokap, &
                                   found_name=rhokap_colname)

     status        = 0
     distunit_file = ''
     call io_get_keyword(iofh, 'DISTUNIT', distunit_file, status, cmt)
     if (status /= 0) distunit_file = ''
     status        = 0
     distcm_file   = 0.0_wp
     call io_get_keyword(iofh, 'DIST_CM', distcm_file, status, cmt)
     if (status /= 0) distcm_file = 0.0_wp

     deallocate(tmp)
     call io_close(iofh, status)

     user_set_distunit = (len_trim(par%distance_unit) > 0 .and. par%distance2cm > 1.0_wp)
     if (.not. user_set_distunit) then
        if (len_trim(distunit_file) > 0) par%distance_unit = trim(distunit_file)
        if (distcm_file > 0.0_wp)        par%distance2cm   = distcm_file
     end if

     do i = 1_int64, ncl
        cl_radius2(i) = cl_radius(i) * cl_radius(i)
     end do


     !--- DENSITY/DENS column -> dust opacity per code unit (MoCafe convention).
     rhokap_is_density = (trim(rhokap_colname) == 'DENSITY' .or. trim(rhokap_colname) == 'DENS')
     distance_unit_ok  = (len_trim(par%distance_unit) > 0 .or. par%distance2cm > 1.0_wp)
     if (rhokap_is_density) then
        if (distance_unit_ok) then
           do i = 1_int64, ncl
              cl_rhokap(i) = cl_rhokap(i) * par%cext_dust * par%distance2cm
           end do
           write(*,'(3a)') ' Clumps: ', trim(rhokap_colname), &
                ' column converted to dust opacity via cext_dust * distance2cm.'
        else
           write(*,'(3a)')  ' Clumps: WARNING -- column ', trim(rhokap_colname), &
                ' found but distance_unit not set; treating values as RHOKAP.'
        end if
     end if

     call check_table_rows()
  end if

  call MPI_BCAST(par%distance_unit, len(par%distance_unit), MPI_CHARACTER,        0, MPI_COMM_WORLD, ierr)
  call MPI_BCAST(par%distance2cm,   1,                      MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)

  call MPI_BARRIER(mpar%hostcomm, ierr)
  if (mpar%h_rank == 0) then
     call MPI_BCAST(cl_x,       int(ncl), MPI_DOUBLE_PRECISION, 0, mpar%SAME_HRANK_COMM, ierr)
     call MPI_BCAST(cl_y,       int(ncl), MPI_DOUBLE_PRECISION, 0, mpar%SAME_HRANK_COMM, ierr)
     call MPI_BCAST(cl_z,       int(ncl), MPI_DOUBLE_PRECISION, 0, mpar%SAME_HRANK_COMM, ierr)
     call MPI_BCAST(cl_radius,  int(ncl), MPI_DOUBLE_PRECISION, 0, mpar%SAME_HRANK_COMM, ierr)
     call MPI_BCAST(cl_radius2, int(ncl), MPI_DOUBLE_PRECISION, 0, mpar%SAME_HRANK_COMM, ierr)
     call MPI_BCAST(cl_rhokap,  int(ncl), MPI_DOUBLE_PRECISION, 0, mpar%SAME_HRANK_COMM, ierr)
  end if
  call MPI_BARRIER(mpar%hostcomm, ierr)

  cl_radius_max  = maxval(cl_radius(1:ncl))
  cl_rhokap_ref  = cl_rhokap(1)
  base_rhokap_in = cl_rhokap_ref

  call rescale_clumps_to_target()

  if (mpar%p_rank == 0) then
     write(*,'(a,i14)')    ' Clumps: N_clumps  = ', N_clumps
     write(*,'(a,es12.4)') ' Clumps: cl_rhokap = ', cl_rhokap_ref
     write(*,'(a,2es12.4)')' Clumps: r_cl min/max  = ', minval(cl_radius(1:ncl)), cl_radius_max
  end if

  call build_clump_csr()
  call MPI_BARRIER(mpar%hostcomm, ierr)

  end subroutine read_clumps_info

  !===========================================================================
  subroutine install_clump_spheres(xyz, diameter, rhokap, R_sphere, r_inner)
  !---------------------------------------------------------------------------
  ! Clump medium of a MoCHII solve: the spheres of its leaves (centers xyz,
  ! diameters LeafSize, code length) in the leaf order, with the given grey
  ! opacities, inside the shell r_inner <= d <= R_sphere.  Every sphere lies
  ! inside the shell and no two overlap (MoCHII validate_population); both
  ! are checked again here.  The arrays are present on every rank.
  !---------------------------------------------------------------------------
  use define
  use mpi
  implicit none
  real(kind=wp), intent(in) :: xyz(:,:), diameter(:), rhokap(:), R_sphere, r_inner
  real(kind=wp), parameter :: BOUND_RTOL = 1.0e-12_wp
  integer(int64) :: i
  integer        :: ierr
  real(kind=wp)  :: d

  N_clumps         = size(diameter, kind=int64)
  sphere_R         = R_sphere
  r_min_clump      = max(0.0_wp, r_inner)
  profiles_active  = .false.
  clumps_from_file = .true.
  call create_shared_mem(cl_x,       [int(N_clumps)])
  call create_shared_mem(cl_y,       [int(N_clumps)])
  call create_shared_mem(cl_z,       [int(N_clumps)])
  call create_shared_mem(cl_radius,  [int(N_clumps)])
  call create_shared_mem(cl_radius2, [int(N_clumps)])
  call create_shared_mem(cl_rhokap,  [int(N_clumps)])
  if (mpar%h_rank == 0) then
     cl_x       = real(xyz(1,:), dp)
     cl_y       = real(xyz(2,:), dp)
     cl_z       = real(xyz(3,:), dp)
     cl_radius  = 0.5_wp*diameter
     cl_radius2 = cl_radius*cl_radius
     cl_rhokap  = rhokap
  end if
  call MPI_BARRIER(mpar%hostcomm, ierr)
  do i = 1_int64, N_clumps
     d = sqrt(cl_x(i)**2 + cl_y(i)**2 + cl_z(i)**2)
     if (d + cl_radius(i) > sphere_R*(1.0_wp + BOUND_RTOL) .or. (r_min_clump > 0.0_wp .and. &
         d - cl_radius(i) < r_min_clump*(1.0_wp - BOUND_RTOL))) then
        if (mpar%p_rank == 0) write(*,'(a,i0,a)') 'ERROR: MoCHII clump ', i, ' crosses the shell rmin <= d <= rmax'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     end if
  end do
  cl_radius_max  = maxval(cl_radius(1:N_clumps))
  cl_rhokap_ref  = cl_rhokap(1)
  base_radius_in = cl_radius_max
  base_rhokap_in = cl_rhokap_ref
  call build_clump_csr()
  call MPI_BARRIER(mpar%hostcomm, ierr)
  call check_clump_overlap()
  end subroutine install_clump_spheres
  !===========================================================================

  !===========================================================================
  subroutine rescale_clumps_to_target()
  !---------------------------------------------------------------------------
  ! When par%taumax or par%tauhomo (priority order) is supplied, multiply
  ! every cl_rhokap(i) by one factor so that the realized scalar of
  ! compute_clump_scalars meets the target.  Called for a loaded table and
  ! for a generated population whose opacity was back-solved from the
  ! target.  A positive target with zero realized opacity stops the run.
  !---------------------------------------------------------------------------
  implicit none
  integer           :: ierr
  integer(int64)    :: i
  real(kind=wp)     :: realized, target_val, alpha
  real(kind=wp)     :: tauhomo_r, taumax_r
  character(len=12) :: which_target

  if (par%taumax <= 0.0_wp .and. par%tauhomo <= 0.0_wp) return

  call compute_clump_scalars(tauhomo_r, taumax_r)

  if (par%taumax > 0.0_wp) then
     realized = taumax_r;   target_val = par%taumax;   which_target = 'taumax'
  else
     realized = tauhomo_r;  target_val = par%tauhomo;  which_target = 'tauhomo'
  end if

  if (realized <= 0.0_wp) then
     if (mpar%p_rank == 0) write(*,'(3a,es12.4,a)') &
        'ERROR: par%', trim(which_target), ' = ', target_val, &
        ' is given, but the realized clump population has no opacity to rescale.'
     flush(6)
     call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
  end if
  alpha = target_val / realized

  if (mpar%h_rank == 0) then
     do i = 1_int64, N_clumps
        cl_rhokap(i) = cl_rhokap(i) * alpha
     end do
  end if
  call MPI_BARRIER(mpar%hostcomm, ierr)

  cl_rhokap_ref  = cl_rhokap_ref * alpha
  base_rhokap_in = cl_rhokap_ref

  if (mpar%p_rank == 0) write(*,'(3a,es12.4,a,es12.4)') &
     ' Clumps: rescaled to par%', trim(which_target), ' = ', target_val, ', alpha = ', alpha
  end subroutine rescale_clumps_to_target
  !===========================================================================

end module clump_mod
