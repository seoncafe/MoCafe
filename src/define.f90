module define
  use, intrinsic :: iso_fortran_env, only: real32, real64, real128, int32, int64
public

!! kind parameter for single and double precision (6 and 15 significant decimal digits)
!! precision of 32-, 64-, and 128-bit reals
!  integer, parameter :: sp = selected_real_kind(6, 37)
!  integer, parameter :: dp = selected_real_kind(15, 307)
!  integer, parameter :: qp = selected_real_kind(33, 4931)
!! precision of 32-, 64- bit integers
!  integer, parameter :: i4b = selected_int_kind(r=9)
!  integer, parameter :: i8b = selected_int_kind(r=18)
  integer, parameter :: sp  = real32
  integer, parameter :: dp  = real64
  integer, parameter :: qp  = real128
  integer, parameter :: i4b = int32
  integer, parameter :: i8b = int64

! working precision
! Note that (1) iwp (integer working precision) applies only to seed of KISS random number generator.
!           (2) nphotons is always 64-bit integer.
!           (3) other integer variables are always 32-bit integers.
!  integer, parameter :: wp  = sp
!  integer, parameter :: iwp = i4b
  integer, parameter :: wp  = dp
  integer, parameter :: iwp = i8b

! numerical values
  real(kind=wp), parameter :: pi      = 3.141592653589793238462643383279502884197_wp
  real(kind=wp), parameter :: twopi   = 6.283185307179586476925286766559005768394_wp
  real(kind=wp), parameter :: fourpi  = 12.56637061435917295385057353311801153679_wp
  real(kind=wp), parameter :: halfpi  = pi/2.0_wp
  real(kind=wp), parameter :: sqrttwo = sqrt(2.0_wp)

! conversion factor (radian to degree, degree to radian)
  real(kind=wp), parameter :: rad2deg = 180.0_wp/pi
  real(kind=wp), parameter :: deg2rad = pi/180.0_wp

! speed of light in km/s
  real(kind=wp), parameter :: speedc  = 2.99792458e5_wp

! distances: au (IAU 2012 Resolution B2, exact) and pc = (648000/pi) au
! (IAU 2015 Resolution B2).
  real(kind=wp), parameter :: au2cm  = 1.495978707e13_wp
  real(kind=wp), parameter :: pc2cm  = (648000.0_wp/pi) * au2cm
  real(kind=wp), parameter :: kpc2cm = pc2cm * 1e3_wp
  real(kind=wp), parameter :: ang2m  = 1.0e-10_wp
  real(kind=wp), parameter :: ang2km = 1.0e-13_wp
  real(kind=wp), parameter :: um2m   = 1.0e-6_wp
  real(kind=wp), parameter :: um2km  = 1.0e-9_wp

! dust mass per hydrogen nuclei (g/H)
  real(kind=wp), parameter :: h2dust = 1.87e-26_wp

! kappa_v : dust extinction cross-section (cm^2/g) at V-band
  real(kind=wp), parameter :: kappa_v = 25992.6_wp

! maximum number of observers
  integer, parameter :: MAX_OBSERVERS = 181

! maximum number of albedo/asymmetry-factor values in a single-run (a,g) scan
  integer, parameter :: MAX_SCAN = 32

! maximum number of stellar source components (multi-population SED, Stage 6)
  integer, parameter :: MAX_SRC = 16

! tinest = the smallest positive number
! eps    = the least positive number
!          that added to 1 returns a number that is greater than 1
! hugest = the hugest positive number
  real(kind=wp), parameter :: tinest = tiny(0.0_wp)
  real(kind=wp), parameter :: eps    = epsilon(0.0_wp)
  real(kind=sp), parameter :: eps_sp = epsilon(0.0_sp)
  real(kind=dp), parameter :: eps_dp = epsilon(0.0_dp)
  real(kind=wp), parameter :: hugest = huge(1.0_wp)

! define NaN
  real(real64),  parameter :: nan64 = transfer(-2251799813685248_int64, 1._real64)
  real(real32),  parameter :: nan32 = transfer(-4194304_int32, 1._real32)

! photon type
  type photon_type
     !--- global photon number (set at emission, carried through the history;
     !--- indexes the quasi-random Sobol launch point when launch_sequence='sobol').
     integer(kind=int64) :: id = 0_int64
     real(kind=wp) :: x,y,z
     real(kind=wp) :: kx,ky,kz
     real(kind=wp) :: nx,ny,nz
     real(kind=wp) :: mx,my,mz
     integer       :: icell,jcell,kcell
     integer       :: icell_clump = 0    ! current/owner clump index (0 = vacuum; clump grid only)
     integer       :: icell_amr   = 0    ! current leaf index (0 = unknown/outside; amr grid only)
     integer       :: nscatt
     real(kind=wp) :: wgt
     logical       :: inside
     real(kind=wp) :: albedo, hgg
     !--- .true. when this packet is an external-field photon (set at birth in
     !--- gen_photon).  Used to route the direct peel to the external-boundary
     !--- peel when an internal source and the external field COMPOSE.
     logical       :: is_external = .false.
     !--- SED (multi-wavelength) mode: wavelength bin index, wavelength [um],
     !--- and the grey-rescaling factor s_ext = C_ext(lambda)/C_ext(lambda_ref).
     !--- s_ext = 1 in monochromatic mode (keeps the mono path bit-identical).
     integer       :: il     = 0
     real(kind=wp) :: lambda = 0.0_wp
     real(kind=wp) :: s_ext  = 1.0_wp
     !--- physical luminosity carried by the packet [erg/s], used by the
     !--- energy (J_lambda) tally so stellar and dust-emission photons with
     !--- different packet energies combine correctly (1.0 in mono mode).
     real(kind=wp) :: Lpacket = 1.0_wp
     !--- the two uniforms that place the cloud-surface point of the
     !--- spherical external-field direct peel (peeling_direct_external_sph2):
     !--- dimensions 8 and 9 of the packet's Sobol point with
     !--- launch_sequence = 'sobol' (unused by an external_sph packet);
     !--- negative = draw them on the Mersenne Twister.
     real(kind=wp) :: u_peel(2) = -1.0_wp
     ! Stokes parameters
     real(kind=wp) :: I,Q,U,V
  end type photon_type

! cylindrical grid type
! nr, np, nz          - number of cells
! rface, pface, zface - locations of cell faces
! opacity             - opacity per unit length
  type grid_type
     integer :: nx,ny,nz
     real(kind=wp) :: rmax
     real(kind=wp) :: xmin,xmax,xrange
     real(kind=wp) :: ymin,ymax,yrange
     real(kind=wp) :: zmin,zmax,zrange
     real(kind=wp) :: dx,dy,dz
     real(kind=wp), pointer :: xface(:)      => null()
     real(kind=wp), pointer :: yface(:)      => null()
     real(kind=wp), pointer :: zface(:)      => null()
     real(kind=wp), pointer :: rhokap(:,:,:) => null()
     !--- rhokap as one array over the stored cells (the same memory), read by
     !--- reflection_mod::cartesian_extinction
     real(kind=wp), pointer, contiguous :: rhokap_cells(:) => null()
  end type grid_type

! input parameters
  type params_type
     integer(kind=int64) :: nphotons   = 1e5
     integer             :: nprint     = 1e7
     real(kind=wp)       :: no_photons = 1e5
     real(kind=wp)       :: no_print   = 1e7
     integer       :: iseed        = 0
     character(len=1024) :: mochii_emis_file = ''
     character(len=32) :: mochii_emis_block(8) = ''
     real(wp) :: mochii_emis_wavelength(8) = 0.0_wp  ! vacuum Angstrom
     !--- without mochii_emis_block every transition of the emission file is
     !--- imaged in one run: lines of similar dust cross section share one
     !--- transport, the image of each line obtained by reweighting; the
     !--- grouping criteria (mochii_lines_mod) are
     !---   line_group_tau : largest ln(C_l/C_0)*taumax_l within a group
     !---   line_group_smax: largest C_l/C_0 within a group
     !---   line_group_emin: smallest eta_l*N_g/(C_l/C_0) of a member
     real(wp) :: line_group_tau   = 1.0_wp
     real(wp) :: line_group_smax  = 2.0_wp
     real(wp) :: line_group_emin  = 1.0_wp
     !--- MoCHII line images take the dust amount by the rules of the MoCHII
     !--- solve, from the same keys: dust_density_law, relative_DGR, Z_global, Z_ref,
     !--- f_ion_dust, f_pah, f_ion_pah, xHI_init, amr_file, clump_input_file,
     !--- taumax/tauhomo (targets at lambda_ref), cext_dust (C_ext/H at
     !--- lambda_ref; given only when it appears in the input and is >= 0),
     !--- ion_add_dust (.false. = no grains) and ion_dust_kext (optics table;
     !--- empty = the grain model dust_model).  The four keys below are read
     !--- only in that mode.
     real(wp) :: xHI_init  = 1.0_wp
     real(wp) :: f_pah     = 0.0_wp
     real(wp) :: f_ion_pah = 0.0_wp
     logical  :: ion_add_dust = .false.
     character(len=1024) :: ion_dust_kext = ''
     !--- source luminosity [erg/s].  Default -999 = unset sentinel: read_input
     !--- maps it to 1.0 (exact legacy) unless an absolute (physical-type)
     !--- source spectrum file will DERIVE it from the file integral.
     real(kind=wp) :: luminosity   = -999.0_wp
     real(kind=wp) :: tauhomo      = -999.0
     real(kind=wp) :: taumax       = -999.0
     real(kind=wp) :: lambda0      = 6563.0_wp
     !--- grid geometry parameters
     character(len=128) :: geometry = ''
     logical       :: xyz_symmetry    = .false.
     logical       :: xy_periodic     = .false.
     logical       :: z_symmetry      = .false.
     logical       :: sightline_tau   = .false.
     integer       :: nx   = 1
     integer       :: ny   = 1
     integer       :: nz   = 11
     real(kind=wp) :: xmax = 1.0_wp
     real(kind=wp) :: ymax = 1.0_wp
     real(kind=wp) :: zmax = 1.0_wp
     !--- to simulate spherical geometry
     integer       :: nr   = -999
     real(kind=wp) :: rmax = -999.0
     real(kind=wp) :: rmin = 0.0
     !real(kind=wp) :: rsource = 0.0_wp
     !--- continuum parameters
     real(kind=wp) :: source_zscale          = nan64
     !--- radial scale length of an 'exponential' stellar disk source; when set,
     !--- x,y are drawn radially exponential (r ~ r*exp(-r/source_rscale))
     !--- instead of uniform over the plane.
     real(kind=wp) :: source_rscale          = nan64
     real(kind=wp) :: density_zscale         = nan64
     real(kind=wp) :: density_rscale         = nan64
     real(kind=wp) :: density_powerlaw_index = nan64
     !--- disk vertical profile ('exp' = exp(-|z|/zscale), 'sech' = sech^2(z/zscale))
     !--- and log-spiral arm modulation (1 + spiral_amp*sin(m*(ln r/tan(pitch)-phi)))
     !--- applied to the cylinder dust density and to 'exp_spiral' disk sources.
     !--- spiral_m = 0 disables the arms.
     character(len=8)  :: density_zprofile = 'exp'
     integer           :: spiral_m         = 0
     real(kind=wp)     :: spiral_pitch     = 15.0_wp    ! pitch angle [deg]
     real(kind=wp)     :: spiral_amp       = 0.5_wp     ! arm amplitude
     real(kind=wp) :: distance2cm          = kpc2cm
     character(len=128) :: distance_unit   = 'kpc'
     character(len=128) :: source_geometry = 'point'
     !--- Output names: 1024 characters, the longest file name CFITSIO accepts
     !--- (FLEN_FILENAME-1). read_input stops when a given or composed name does
     !--- not fit; the names derived from them in the writers are not limited.
     character(len=1024) :: base_name      = ''
     character(len=1024) :: out_file       = ''
     integer            :: out_bitpix      = -32
     logical            :: out_bitpix_force = .false.   ! .true. = keep out_bitpix, skip the float32->float64 auto-promote
     character(len=8)   :: file_format     = 'hdf5'
     !--- location of a point source.
     real(kind=wp) :: xs_point = 0.0_wp
     real(kind=wp) :: ys_point = 0.0_wp
     real(kind=wp) :: zs_point = 0.0_wp
     !--- master-slave algorithm
     integer       :: num_send_at_once   = 10000
     logical       :: use_master_slave   = .true.
     logical       :: use_reduced_wgt    = .true.
     !--- quasi-random (Owen-scrambled Sobol) photon launching.  'sobol' replaces
     !--- the launch draws (origin/component/wavelength/direction/entry) by a
     !--- scrambled Sobol point indexed by the global photon number; every
     !--- post-launch transport draw stays on the Mersenne Twister.  qmc_seed
     !--- selects the scramble; a different seed is an independent replicate.
     !--- qmc_seed <= 0 (the default) draws the seed at setup (rank 0, given
     !--- to every rank) and prints it; enter that value to reproduce a run.
     character(len=16) :: launch_sequence = 'random'
     integer           :: qmc_seed        = 0
     !--- Dust-related parameters
     real(kind=wp) :: hgg           = 0.6761
     real(kind=wp) :: albedo        = 0.3253
     real(kind=wp) :: cext_dust     = 1.6059e-21
     logical       :: use_stokes    = .true.
     character(len=1024) :: scatt_mat_file = ''
     !--- (albedo, asymmetry-factor) scan: one run, many (a,g).  See Seon 2010, PKAS, 25, 177.
     !--- When use_ag_list = .true., par%hgg is the simulated g0; the scattered image
     !--- becomes a 4-D array scatt(x,y,albedo_list,hgg_list).  Empty (NaN) lists are
     !--- auto-filled with the canonical paper grids (a=0.1..1.0, g=0.0..0.9).
     !--- SED (multi-wavelength) mode (MoCafe v2.00, Stage 1).  When
     !--- use_sed = .true., a single run transports photons over a log-spaced
     !--- wavelength grid [lambda_min, lambda_max] (um) with nlambda bins.
     !--- Dust properties C_ext/albedo/g vs lambda come from the grain model
     !--- named by dust_model: SEDust serves the size-integrated extinction
     !--- curve precomputed for that model (par%sed_kext) interpolated onto the
     !--- model's own wavelength grid, so that the transport and the dust
     !--- emission refer to the same grains.  Setting kext_file skips the grain
     !--- model altogether and reads an explicit table (lambda, albedo, <cos>,
     !--- C_ext/H columns; '#' comments), which is consistent with the emission
     !--- only if it came from the same model.
     !--- The source spectrum is either a
     !--- 2-column file source_spectrum (lambda[um], L_lambda[arb]) or a
     !--- Planck function with temperature tstar (K).  The grid opacity and
     !--- par%taumax/tauhomo refer to the reference wavelength lambda_ref.
     logical            :: use_sed         = .false.
     integer            :: nlambda         = 128
     real(kind=wp)      :: lambda_min      = 0.0912_wp
     real(kind=wp)      :: lambda_max      = 2000.0_wp
     real(kind=wp)      :: lambda_ref      = 0.55_wp
     character(len=1024) :: kext_file       = ''
     character(len=1024) :: source_spectrum = ''
     real(kind=wp)      :: tstar           = -999.0_wp
     !--- par%spectrum_type sets the COLUMN UNITS of every source spectrum file
     !--- (par%source_spectrum, par%src_spectrum(:)):
     !---   'shape'   col1 lambda [um], col2 L_lambda [arbitrary] (renormalized; legacy);
     !---   'per_um'  col1 lambda [um], col2 L_lambda [erg/s/um];
     !---   'per_ang' col1 lambda [A],  col2 L_lambda [erg/s/A];
     !---   'per_hz'  col1 nu [Hz],     col2 L_nu     [erg/s/Hz];
     !---   'per_ev'  col1 E [eV],      col2 L_E      [erg/s/eV].
     !--- A physical type is ABSOLUTE: the luminosity comes from the file integral
     !--- over the wavelength grid when the scale (par%luminosity / src_lum(i)) is
     !--- unset; a set scale rescales the file to it.  'shape' keeps the legacy
     !--- renormalize-to-scale behavior.  Planck (tstar) sources are always shapes.
     character(len=16)  :: spectrum_type   = 'shape'
     !--- external-field spectrum for SED mode.  A 2-column file (columns set by
     !--- par%spectrum_type; a physical type carries mean-intensity densities
     !--- J_lambda [erg/s/cm^2/sr/um] etc.) if nonblank, else a Planck function at
     !--- ext_tstar (K) if > 0, else the global source spectrum
     !--- (par%source_spectrum / par%tstar).
     character(len=1024) :: ext_spectrum  = ''
     real(kind=wp)      :: ext_tstar     = -999.0_wp
     !--- band-integrated mean intensity J [erg/s/cm^2/sr] of the external field.
     !--- Sets the scale of a shape spectrum; rescales an absolute (physical-type)
     !--- ext_spectrum file; unset (-999) with an absolute file DERIVES J from the
     !--- file integral.  The luminosity entering the grid is pi*J*A_surface.
     real(kind=wp)      :: ext_intensity = -999.0_wp
     !--- external-field boundary geometry ('sph'|'cyl'|'rec') used to place the
     !--- external field when it COMPOSES with internal sources (an internal
     !--- source coexisting with an external field); the external-only shorthand
     !--- still uses source_geometry='external_*'.  Blank = auto (from geometry/rmax).
     character(len=8)   :: ext_geometry  = ''
     !--- Stage 2: mean-intensity tally J_lambda(x,y,z) in each cell (Lucy 1999
     !--- pathlength estimator); writes '<base>_jlam.<ext>'.  Requires use_sed;
     !--- not available with xy_periodic.
     logical            :: save_jlam       = .false.
     !--- Stage 3: dust thermal emission via the SEDust library (Mode 1, Lucy
     !--- 1999).  Requires use_sed, and save_jlam for the method 'lucy'.
     !--- par%luminosity must be the physical stellar luminosity in erg/s for
     !--- absolute dust temperatures.  Writes '<base>_dustsed.<ext>'.
     logical            :: use_dustemis     = .false.
     !--- dust emission method: 'lucy' = Lucy 1999 + SEDust (equilibrium +
     !--- stochastic + PAH; iterable); 'bw01' = Bjorkman & Wood 2001 immediate
     !--- reemission (approximate, equilibrium mixture-mean opacity, no PAH).
     character(len=8)   :: dust_emission_method = 'lucy'
     !--- the SEDust grain model the run's dust physics comes from:
     !---   'astrodust'  Hensley & Draine 2023, one composite grain + PAHs
     !---   'dl07'       Draine & Li 2007, astrosilicate + carbonaceous + PAHs
     !---   'mrn'        Mathis, Rumpl & Nordsieck 1977 as Draine & Lee 1984
     !---                normalized it: graphite + silicate on a^-3.5 over
     !---                0.005-0.25 um, with no PAHs, so the emergent SED
     !---                carries no aromatic features
     !---   'zubko'      Zubko et al. 2004 BARE-GR-S
     !---   'themis'     THEMIS (Jones et al. 2013 carbon grains, Koehler et
     !---                al. 2014 silicates, Ysard et al. 2015 densities and
     !---                mass ratios), read from its DustEM input files
     !---   'g18d'       Guillet et al. 2018 Model D, read the same way
     character(len=16)  :: dust_model   = 'astrodust'
     !--- SEDust data directory, and the ONE path a run names.  It is the data
     !--- root for the whole library while the model is built: SEDust keeps one
     !--- directory per dust model holding everything that model owns, so
     !--- build_dust takes the whole of the named model's optics -- its
     !--- wavelength axis, its (lambda, a_eff) cross sections and its
     !--- size-integrated extinction curve alike -- out of
     !--- <sed_datadir>/<dust_model>/sedust_<dust_model>.h5, and what is not
     !--- optics from beside it: the dielectric functions and PAH cross
     !--- sections under dielectric/, the ZDA config, size distributions and
     !--- calorimetry under zubko/, the DustEM GRAIN_*.DAT, wavelength grid
     !--- and heat capacities under themis/ and g18d/.  The HD23 size
     !--- distribution is analytic (SEDust size_dist_mod), so nothing is read
     !--- for it.  Blank (default) =
     !--- auto-resolve to <executable dir>/SEDust/data at run time (see
     !--- read_input), so a fresh checkout runs from any working directory.
     !---
     !--- That product carries ONE wavelength axis and the index at which it
     !--- crosses the Lyman limit, so the grain model's grid is a view of it
     !--- rather than a choice of file: the non-ionizing part (1129 wavelengths
     !--- from 0.0912 um for astrodust, 1129 of 1823 for dl07 and mrn, which
     !--- share an axis, 866 of 1201 for zubko, 750 of 800 for themis and
     !--- g18d) unless par%lambda_min asks for
     !--- shorter wavelengths, and then the whole axis.  The cut is an index
     !--- cut at the last node at or below the Lyman limit, so the grid covers
     !--- that limit whichever model is named.  grain_model_mod decides the view from lambda_min; there is
     !--- nothing to set here.  The wider view costs roughly a factor 2.4 in
     !--- emission-solve wall time for astrodust and moves the emitted SED by
     !--- 0.02% (median over the bins above a tenth of the peak), so a run that
     !--- transports nothing below the Lyman limit should not ask for it.
     character(len=1024) :: sed_datadir      = ''
     integer            :: sed_NT           = 200
     real(kind=wp)      :: sed_Tlo          = 2.7_wp
     real(kind=wp)      :: sed_Thi          = 5.0e3_wp
     !--- DL07 (Draine & Li 2007; dust_model='dl07') only: sed_dl07_sdindex =
     !--- WD01 size-distribution index (7 = MW R_V=3.1, b_C=6e-5);
     !--- sed_dl07_uisrf = reference radiation-field scaling U at which the PAH
     !--- ionization balance is computed (1 = MMP83 diffuse ISM).  Ignored by
     !--- the other models, whose size distributions are fixed by the model.
     integer            :: sed_dl07_sdindex = 7
     real(kind=wp)      :: sed_dl07_uisrf   = 1.0_wp
     !--- Precomputed size-integrated extinction curve (lambda, albedo, <cos>,
     !--- C_ext/H, C_abs/H, C_sca/H) that SEDust interpolates onto the model
     !--- wavelength grid to give the transport its cross sections.  Blank
     !--- (default) = /kext of the model's own product, which is the same size
     !--- integral over the same optics on the same axis, so it covers whichever
     !--- view of that axis the grid is.  Naming a file here makes it mandatory
     !--- -- the run stops if it cannot be read -- and it must have been computed
     !--- from the same model and size distribution the emission uses, which is
     !--- what SEDust's calc_kext.x writes.
     character(len=1024) :: sed_kext         = ''
     !--- Lucy iteration for dust self-absorption (Stage 3 follow-up #1).
     !--- dust_niter = max iterations (1 = non-iterative); dust_nphotons =
     !--- dust-emission photons per iteration; dust_tol = relative-change
     !--- convergence on the total emitted (=absorbed) luminosity.
     integer            :: dust_niter       = 1
     real(kind=wp)      :: dust_no_photons  = 1.0e6_wp
     real(kind=wp)      :: dust_tol         = 1.0e-3_wp
     !--- fast emission-table path (Stage 3 follow-up #3): interpolate the
     !--- emission spectrum in the absorbed power U (relative to the reference
     !--- field) over a fixed reference shape, instead of an exact SEDust solve
     !--- in each cell.  Much faster on large grids; approximate where the local
     !--- spectral shape departs from the reference (hardened fields near
     !--- sources, cells heated by reddened light or infrared alone).
     logical            :: dust_fast_table  = .false.
     integer            :: dust_nU          = 40
     !--- single-temperature (equilibrium-only) SEDust solve: one mixture
     !--- equilibrium T per cell (dust_emission_single_teq).  Faster than the
     !--- full stochastic solve and gives the true Teq, but drops PAH /
     !--- stochastic-heating features.  More accurate than the B&W mixture mean.
     logical            :: dust_single_teq  = .false.
     !--- multiple stellar source components (Stage 6).  When par%nsource > 1,
     !--- each component i has its own spectrum (Planck src_tstar(i) or file
     !--- src_spectrum(i)), luminosity src_lum(i) [erg/s], geometry
     !--- src_geometry(i) ('point'|'uniform'|'gaussian'|'exponential') and
     !--- geometry parameters (src_x/y/z for 'point', src_zscale/src_rscale
     !--- for disks).  Sources are sampled in proportion to src_lum; the total
     !--- luminosity par%luminosity is set to sum(src_lum).
     integer            :: nsource                 = 1
     character(len=16)  :: src_geometry(MAX_SRC)   = 'point'
     real(kind=wp)      :: src_tstar(MAX_SRC)      = -999.0_wp
     character(len=1024) :: src_spectrum(MAX_SRC)   = ''
     real(kind=wp)      :: src_lum(MAX_SRC)        = -999.0_wp
     real(kind=wp)      :: src_x(MAX_SRC)          = 0.0_wp
     real(kind=wp)      :: src_y(MAX_SRC)          = 0.0_wp
     real(kind=wp)      :: src_z(MAX_SRC)          = 0.0_wp
     real(kind=wp)      :: src_zscale(MAX_SRC)     = -999.0_wp
     real(kind=wp)      :: src_rscale(MAX_SRC)     = -999.0_wp
     !--- Sersic bulge (src_geometry = 'sersic'): index n, effective radius Re,
     !--- and vertical axial ratio (oblate flattening z = r*cos*axratio).
     real(kind=wp)      :: src_sersic_index(MAX_SRC) = 4.0_wp
     real(kind=wp)      :: src_reff(MAX_SRC)         = -999.0_wp
     real(kind=wp)      :: src_axial_ratio(MAX_SRC)  = 1.0_wp
     !--- boxiness exponent for 'boxy'/'bar'/'xbar' bulges (2 = ellipsoidal,
     !--- >2 = boxy, <2 = disky); src_reff sets the scale, src_sersic_index is
     !--- the 'boxy' power-law index, src_axial_ratio flattens z.
     real(kind=wp)      :: src_boxiness(MAX_SRC)     = 2.0_wp
     !--- HEALPix all-sky interior observer (Milky-Way case).  When
     !--- par%allsky = .true. the observer sits at par%allsky_x/y/z INSIDE the
     !--- grid and each event peels toward it, binned into the HEALPix pixel
     !--- (RING scheme, npix = 12*allsky_nside^2) of the incoming sky direction.
     logical            :: allsky        = .false.
     integer            :: allsky_nside  = 64       ! HEALPix nside (power of 2)
     real(kind=wp)      :: allsky_x      = 0.0_wp   ! interior observer position (code units)
     real(kind=wp)      :: allsky_y      = 0.0_wp
     real(kind=wp)      :: allsky_z      = 0.0_wp
     !--- Modified Random Walk (Stage 8) for very optically thick cells; used
     !--- in the Lucy energy passes.  mrw_gamma is the trigger threshold on
     !--- R0*rho*kappa (nearest-wall optical depth); ~2 is typical.
     logical            :: use_mrw       = .false.
     real(kind=wp)      :: mrw_gamma     = 2.0_wp
     logical       :: use_ag_list   = .false.
     real(kind=wp) :: albedo_list(MAX_SCAN) = nan64
     real(kind=wp) :: hgg_list(MAX_SCAN)    = nan64
     !--- polychromatic optical-depth (tau) scan: one run, many tau.  See Jonsson 2006,
     !--- MNRAS, 372, 2 (eqs. 29-32).  When use_tau_list = .true., par%taumax is the
     !--- simulated reference tau0 and the scattered image gains a tau axis
     !--- scatt(x,y,albedo,hgg,tau) while the direct image becomes direc(x,y,tau).
     !--- Composes with use_ag_list (the a/g axes collapse to length 1 when it is off).
     !--- tau_list holds target taumax values; the reference par%taumax is auto-inserted
     !--- if absent.  An empty (NaN) list is auto-filled with sqrt(2)-spaced
     !--- tau/taumax in [0.5, 2].
     logical       :: use_tau_list  = .false.
     real(kind=wp) :: tau_list(MAX_SCAN)     = nan64
     !--- grid-type selector (modeled on LaRT v2.10).  'car' = Cartesian (default);
     !--- 'clump' = clumpy spherical dust medium (Part B); 'amr' reserved (Part A).
     !--- Legacy booleans use_clump_medium / use_amr_grid are mapped to grid_type
     !--- in read_input for backward compatibility.
     character(len=8) :: grid_type        = 'car'
     logical          :: use_clump_medium = .false.
     logical          :: use_amr_grid     = .false.
     !--- AMR octree grid (dust only; velocity/temperature deferred).  See
     !--- docs/MoCafe_amr.tex.  Leaf data are read from a generic AMR
     !--- file (FITS/HDF5/text) produced by the Python builders/converters;
     !--- amr_type='ramses' is rejected (convert to 'generic' first).  The
     !--- dust opacity of each leaf follows dust_density_law: 'global_dgr'
     !--- (nH*cext_dust*relative_DGR), 'from_file' (ndust column), or 'laursen09'
     !--- ((Z/Z_ref)*(nHI+f_ion*nHII)*relative_DGR, requires an xHI column).
     character(len=32)  :: amr_type   = 'generic'
     character(len=1024) :: amr_file   = ''
     character(len=32)  :: dust_density_law = 'global_dgr'
     !--- relative_DGR is the dust-to-gas ratio relative to that of the grain
     !--- model: cext_dust is already an extinction per H, so 1 keeps the
     !--- model's own dust.
     real(kind=wp)      :: relative_DGR = 1.0_wp
     real(kind=wp)      :: Z_global   = 0.0134_wp
     real(kind=wp)      :: Z_ref      = 0.0134_wp
     real(kind=wp)      :: f_ion_dust = 0.01_wp
     !--- clumpy-medium parameters (dust only; velocity/temperature deferred).
     !--- See docs/MoCafe_clump.tex.  A sphere of
     !--- radius par%rmax holds N non-overlapping dust clumps of radius
     !--- clump_radius; the inter-clump medium is vacuum (par%rmin carves an
     !--- inner cavity with clump_fully_inside, and bounds only the centers
     !--- without it).  Clump count: one of clump_f_cov / clump_f_vol /
     !--- clump_N_clumps.  Dust opacity of each clump kappa_c: one of clump_tau0
     !--- (dimensionless, center->surface) / clump_ndust / clump_nH; otherwise
     !--- back-solved from the system target par%taumax or par%tauhomo.
     real(kind=wp) :: clump_radius   = -1.0_wp
     real(kind=wp) :: clump_f_cov    = -1.0_wp
     real(kind=wp) :: clump_f_vol    = -1.0_wp
     integer       :: clump_N_clumps = -1
     real(kind=wp) :: clump_tau0     = -1.0_wp
     real(kind=wp) :: clump_ndust    = -1.0_wp
     real(kind=wp) :: clump_nH       = -1.0_wp
     logical       :: clump_fully_inside = .true.
     !--- optional spatial profiles (geometry only): constant|powerlaw|gaussian|exponential|file
     character(len=16) :: clump_radius_profile  = 'constant'
     character(len=16) :: clump_density_profile = 'constant'
     character(len=16) :: clump_number_profile  = 'constant'
     real(kind=wp) :: clump_radius_alpha  = 0.0_wp
     real(kind=wp) :: clump_radius_r0     = -1.0_wp
     real(kind=wp) :: clump_density_alpha = 0.0_wp
     real(kind=wp) :: clump_density_r0    = -1.0_wp
     real(kind=wp) :: clump_number_alpha  = 0.0_wp
     real(kind=wp) :: clump_number_r0     = -1.0_wp
     character(len=1024) :: clump_profile_file = ''
     real(kind=wp) :: cone_opening    = 0.0_wp
     character(len=1024) :: clump_input_file = ''
     logical       :: save_clump_info = .false.
     !--- volume points of each emitting clump for the emergent dust SED and
     !--- image (a 3-D Owen-scrambled Sobol net keyed by the clump index and
     !--- par%iseed); each point is traced to the observer with its full path.
     integer       :: clump_sed_points = 64
     !--- output-related parameters
     logical       :: save_direc0   = .false.
     character(len=16)  :: output_normalization = 'luminosity'
     !--- distribution function for external illumination
     character(len=1024) :: radiation_angular_PDF_file = ''
     !--- density file
     character(len=1024) :: density_file  = ''
     integer            :: reduce_factor = 1
     integer            :: centering     = 0
     !--- parameters for PEELING-OFF
     integer :: nobs = 1
     integer :: nxim = 129
     integer :: nyim = 129
     real(kind=wp) :: distance          = nan64
     real(kind=wp) :: inclination_angle(MAX_OBSERVERS) = nan64
     real(kind=wp) :: position_angle(MAX_OBSERVERS)    = nan64
     real(kind=wp) :: phase_angle(MAX_OBSERVERS)       = nan64
     real(kind=wp) :: alpha(MAX_OBSERVERS) = nan64
     real(kind=wp) :: beta(MAX_OBSERVERS)  = nan64
     real(kind=wp) :: gamma(MAX_OBSERVERS) = nan64
     real(kind=wp) :: obsx(MAX_OBSERVERS)  = nan64
     real(kind=wp) :: obsy(MAX_OBSERVERS)  = nan64
     real(kind=wp) :: obsz(MAX_OBSERVERS)  = nan64
     real(kind=wp) :: dxim  = nan64
     real(kind=wp) :: dyim  = nan64
     !--- number of scatterings, these are not input parameters.
     real(kind=wp) :: nscatt_tot  = 0.0_wp
     real(kind=wp) :: exetime     = 0.0_wp
  end type params_type

  !--- observer type
  type observer_type
     real(kind=wp) :: x,y,z
     real(kind=wp) :: inclination_angle = 0.0_wp
     real(kind=wp) :: position_angle    = 0.0_wp
     real(kind=wp) :: phase_angle       = 0.0_wp
     real(kind=wp) :: alpha             = nan64
     real(kind=wp) :: beta              = nan64
     real(kind=wp) :: gamma             = nan64
     real(kind=wp) :: distance          = -999.9_wp
     real(kind=wp) :: rmatrix(3,3)
     integer       :: nxim,nyim
     real(kind=wp) :: dxim,dyim
     real(kind=wp) :: steradian_pix
     real(kind=wp), pointer :: tau(:,:)    => null()
     real(kind=wp), pointer :: scatt(:,:)  => null()
     !--- 4-D scattered image (nxim,nyim,n_albedo,n_hgg) used only when par%use_ag_list = .true.
     real(kind=wp), pointer :: scatt_ag(:,:,:,:) => null()
     !--- 5-D scattered image (nxim,nyim,n_albedo,n_hgg,n_tau) used when par%use_tau_list = .true.
     real(kind=wp), pointer :: scatt_agt(:,:,:,:,:) => null()
     !--- 3-D direct image (nxim,nyim,n_tau) used when par%use_tau_list = .true.
     real(kind=wp), pointer :: direc_t(:,:,:) => null()
     !--- 3-D wavelength-resolved images (nxim,nyim,nlambda) used when par%use_sed = .true.
     real(kind=wp), pointer :: scatt_sed(:,:,:)  => null()
     real(kind=wp), pointer :: direc_sed(:,:,:)  => null()
     real(kind=wp), pointer :: direc0_sed(:,:,:) => null()
     !--- 3-D line images (nxim,nyim,nline) used when mochii_all_lines = .true.
     real(kind=wp), pointer :: scatt_line(:,:,:)  => null()
     real(kind=wp), pointer :: direc_line(:,:,:)  => null()
     real(kind=wp), pointer :: direc0_line(:,:,:) => null()
     real(kind=wp), pointer :: direc(:,:)  => null()
     real(kind=wp), pointer :: direc0(:,:) => null()
     real(kind=wp), pointer :: I(:,:)      => null()
     real(kind=wp), pointer :: Q(:,:)      => null()
     real(kind=wp), pointer :: U(:,:)      => null()
     real(kind=wp), pointer :: V(:,:)      => null()
  end type observer_type

! scattering related global variables
  type scattering_matrix_type
     integer :: nPDF
     real(kind=wp), pointer :: coss(:)      => null()
     real(kind=wp), pointer :: S11(:)       => null()
     real(kind=wp), pointer :: S12(:)       => null()
     real(kind=wp), pointer :: S33(:)       => null()
     real(kind=wp), pointer :: S34(:)       => null()
     real(kind=wp), pointer :: phase_PDF(:) => null()
     integer,       pointer :: alias(:)     => null()
  end type scattering_matrix_type

  type params_mpi
     !--- p_rank    = process (thread) rank
     !--- h_rank    = host rank (rank defined for each process of a node)
     !--- nproc     = number of total processes
     !--- hostcomm  = communicator for host
     !--- SAME_HRANK_COMM  = communicator for processes with the same h_rank
     !--- SAME_HRANK_NPROC = number of processes with the same h_rank
     integer :: p_rank
     integer :: h_rank
     integer :: nproc
     integer :: hostcomm
     integer :: SAME_HRANK_COMM
     integer :: SAME_HRANK_NPROC
  end type params_mpi

  ! globar parameters
  type(params_type) :: par
  type(params_mpi)  :: mpar

  !--- MoCHII run mode, derived from the input (not input keys)
  !---   mochii_all_lines: no mochii_emis_block given; every line is imaged (setup)
  !---   mochii_dust_free: zero dust opacity in every leaf; the direct image is
  !---                     the unattenuated one and is written as Direct0 alone
  !---                     (mochii_grid_create)
  logical :: mochii_all_lines = .false.
  logical :: mochii_dust_free = .false.
  type(scattering_matrix_type) :: scatt_mat
  type(observer_type), allocatable :: observer(:)

  !------------------------------------------------------------
  ! define procedure pointers
  procedure(raytrace_tau), pointer :: raytrace_to_tau => null()
  abstract interface
     subroutine raytrace_tau(photon,grid,tau_in)
     import
     type(photon_type), intent(inout) :: photon
     type(grid_type),   intent(inout) :: grid
     real(kind=wp),     intent(in)    :: tau_in
     end subroutine raytrace_tau
  end interface

  procedure(raytrace_edge), pointer :: raytrace_to_edge => null()
  abstract interface
     subroutine raytrace_edge(photon,grid,tau)
     import
     type(photon_type), intent(in)  :: photon
     type(grid_type),   intent(in)  :: grid
     real(kind=wp),     intent(out) :: tau
   end subroutine raytrace_edge
  end interface

  procedure(peeling_direct), pointer :: peeling_direct_photon => null()
  abstract interface
     subroutine peeling_direct(photon,grid)
     import
     type(photon_type), intent(in) :: photon
     type(grid_type),   intent(in) :: grid
   end subroutine peeling_direct
  end interface

  procedure(peeling_scattered), pointer :: peeling_scattered_photon => null()
  abstract interface
     subroutine peeling_scattered(photon,grid)
     import
     type(photon_type), intent(in) :: photon
     type(grid_type),   intent(in) :: grid
   end subroutine peeling_scattered
  end interface

  procedure(scatter), pointer :: scattering => null()
  abstract interface
     subroutine scatter(photon,grid)
     import
     type(photon_type), intent(inout) :: photon
     type(grid_type),   intent(inout) :: grid
     end subroutine scatter
  end interface

  procedure(run_sim), pointer :: run_simulation => null()
  abstract interface
     subroutine run_sim(grid)
     import
     type(grid_type),   intent(inout) :: grid
     end subroutine run_sim
  end interface

  procedure(write_out), pointer :: write_output => null()
  abstract interface
     subroutine write_out(filename,grid)
     import
     character(len=*),  intent(in) :: filename
     type(grid_type),   intent(in) :: grid
     end subroutine write_out
  end interface
  !------------------------------------------------------------
contains
  pure logical function is_point_source(geometry, catalog) result(point)
    ! Classify the default position branch of the scalar and catalog samplers.
    character(len=*), intent(in) :: geometry
    logical, intent(in) :: catalog
    select case (geometry)
    case ('uniform', 'gaussian', 'exponential', 'sech', 'exp_spiral')
       point = .false.
    case ('sersic', 'boxy', 'bar', 'xbar')
       point = .not. catalog
    case ('uniform_xy', 'external_cyl', 'external_sph', 'external_sph_radial', 'external_rec')
       point = catalog
    case default
       point = .true.
    end select
  end function is_point_source

  logical function listed_sources()
    ! A one-entry catalog can supply exactly the same keys as a longer catalog.
    listed_sources=par%nsource>1.or.(par%nsource==1.and.(par%src_lum(1)>0.or. &
       par%src_tstar(1)>0.or.len_trim(par%src_spectrum(1))>0.or.par%src_geometry(1)/='point'.or. &
       any([par%src_x(1),par%src_y(1),par%src_z(1)]/=0)))
  end function
end module define
