# MoCafe User Guide

MoCafe is a Monte-Carlo dust radiative-transfer code (Fortran 90 + MPI).  This
guide covers building, running, every input parameter, the single-run scans,
the clumpy and AMR media, the RAMSES/Illustris-TNG converters, and the Python
analysis tools.  All physics conventions (rotation angles, image geometry,
output normalization) are in `docs/MoCafe_Geometry.pdf` and
`docs/output_definitions.pdf`.

**v2.00** adds panchromatic **dust thermal emission**: a multi-wavelength
(SED) transport mode, a mean-intensity tally in each cell, and two dust-emission
methods — Lucy (1999) coupled to the **SEDust** grain library (equilibrium +
stochastically heated grains + PAHs) and Bjorkman & Wood (2001) immediate
reemission.  It also adds multiple stellar populations, an all-sky interior
observer (the Milky-Way case), and a Modified Random Walk for very optically
thick regions.  See **[Dust Thermal Emission (v2.00)](#dust-thermal-emission-v200)**.

## How to Compile and Run

### Prerequisites

1. **Fortran/MPI compiler** — Fortran 2008 (Intel oneAPI `mpiifort`/`mpiifx`, or
   GNU `mpif90`).  MoCafe is MPI-only.
2. **CFITSIO** — <https://heasarc.gsfc.nasa.gov/fitsio/> (required).
3. **HDF5** (optional, default on) — 1.14+ with Fortran bindings built by the
   same compiler.  The default `HDF5_PREFIX` follows the compiler:
   `/opt/hdf5_intel` (HDF5 2.2.0, ifx 2026.1.1) for `mpiifort`/`mpiifx`, and
   `/opt/hdf5_gfortran` (HDF5 2.2.0, gfortran 13.1) for `make F90=mpif90`; the
   SEDust archive is built with the same compiler (`ifort`, `ifx` or
   `gfortran`).  A GNU build needs an MPI built for gfortran, such as MPICH in
   `/opt/mpich_gcc`, first on `PATH` and with the oneAPI variables
   (`LIBRARY_PATH`, `LD_LIBRARY_PATH`) out of the environment; Intel MPI's
   `mpif90` supplies an `mpi.mod` that gfortran cannot read.  Build with `make HDF5=1` (default) or `make HDF5=0` to
   skip.  That install is a local rebuild whose static Fortran archives contain
   their C stubs (source and patch:
   `/nfs/mocafe/kiseon/MoCafe/new/hdf5-2.2.0/LOCAL_CHANGES`), so it links
   exactly as 1.14 does.  An unmodified 2.x install has one more archive,
   `libhdf5_f90cstub.a`, which the Makefile adds when the prefix has it.
4. **Python 3** (for the analysis tools / converters): `numpy`, `astropy`,
   `h5py`, and `scipy` (Illustris converter only).

### Build

```bash
make                                # HDF5=1 (default) -> MoCafe.x
make HDF5=0                         # CFITSIO only (no HDF5 link)
make HDF5_PREFIX=/usr/local/hdf5    # override HDF5 location
make F90=mpif90                     # force a compiler
make DEBUG=1                        # checked/traceback flags
```

The compiler is auto-selected `mpiifort → mpiifx → mpif90`.  The build always
passes `-cpp -DMPI` and (default) `-DHDF5`.  Module dependencies are generated
from the `use` statements (`fortran_deps.awk` writes `src/deps.mk`), so a
parallel build (`make -j8 main`) works and a changed module rebuilds its
users.  When adding a `.f90` file, add its `.o` to `OBJS` in the `Makefile`.

### Run

```bash
mpirun -np <N> ./MoCafe.x <input>.in
```

The single argument is a Fortran namelist file with one `&parameters` group.
End the group with `/`. Only whitespace and comments may follow. Overlong
character values and values that fill an entire key are errors. Path values
can use up to 1023 characters. Sample inputs and `run.sh`
scripts are under `examples/*/`.

### Reference

See `params_type` in `src/define.f90` for the default value of every parameter.
All parameters take the `par%` prefix in the namelist (`&parameters / par%... /`).

---

## Input Parameters

### Simulation control

| Parameter | Default | Description |
|-----------|---------|-------------|
| `no_photons` | 1e5 | Number of photon packets |
| `no_print` | 1e7 | Progress print interval (photons) |
| `iseed` | 0 | RNG seed (0 → seeded from time/pid) |
| `launch_sequence` | `'random'` | `'sobol'` replaces the launch draws (origin/component/wavelength/direction/entry) by an Owen-scrambled Sobol point indexed by the global photon number; transport draws stay on the Mersenne Twister.  See below |
| `qmc_seed` | 0 | Scramble seed for `'sobol'`; a different seed is an independent replicate. `<= 0`: drawn at setup (rank 0, given to every rank) and printed in the log; enter that value to reproduce the run |
| `luminosity` | 1.0 | Source luminosity (output is per unit luminosity) |
| `use_master_slave` | `.true.` | Master–slave MPI with two or more ranks. One rank uses equal share. |
| `num_send_at_once` | 10000 | Photon batch size in master–slave mode |
| `use_reduced_wgt` | `.true.` | Forced first scattering + reduced-weight immortal photons |

### Grid geometry (Cartesian)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `nx`, `ny`, `nz` | 1, 1, 11 | Cells per axis |
| `nr` | -999 | Shorthand: sets `nx=ny=nz=nr` |
| `xmax`, `ymax`, `zmax` | 1.0 | Half-extent per axis; box is `(-xmax, xmax)` etc. |
| `rmax` | -999 | Sphere radius; if `>0` and not a cylinder, the box becomes a cube of side `rmax` and density is 0 for `r > rmax` |
| `rmin` | 0.0 | Inner cavity radius (shell / clump cavity) |
| `geometry` | `''` | `'sphere'`, `'cylinder'`, `'Plummer'` (else a uniform/file box) |
| `xyz_symmetry` | `.false.` | Use the positive octant as the fundamental Cartesian domain |
| `xy_periodic` | `.false.` | Periodic slab in x,y |
| `z_symmetry` | `.false.` | Use the positive-z half as the fundamental Cartesian domain |

The system center is always at `(0, 0, 0)`. With reflection, the cell counts
describe the fundamental domain. An odd count on a reflected axis includes
a whole central cell shared by the two sides. The input source list holds
point sources in the fundamental domain. MoCafe assigns the listed luminosity
to each distinct mirror image and uses the full-domain luminosity for
transport and observer normalization. A source on a reflecting plane is
counted once across that plane. The observer rays traverse the full domain.
Cell outputs use the fundamental shape. `taumax` measures the polar optical
depth from the midplane. Spiral modulation of a disk source or cylinder
density requires a full x-y grid. The xy-periodic option cannot be
combined with xyz reflection. AMR requires open boundaries. The AMR box
comes from the mesh header. A uniform source with no positive radius fills
that box, which also determines the default field of view.

### Grid type

| Parameter | Default | Description |
|-----------|---------|-------------|
| `grid_type` | `'car'` | `'car'` (Cartesian), `'clump'` (clumpy medium), `'amr'` (octree) |
| `use_clump_medium` | `.false.` | Legacy switch, maps to `grid_type='clump'` |
| `use_amr_grid` | `.false.` | Legacy switch, maps to `grid_type='amr'` |

### Distance unit

| Parameter | Default | Description |
|-----------|---------|-------------|
| `distance_unit` | `'kpc'` | `'kpc'`, `'pc'`, `'au'`, or `''` (dimensionless code units) |
| `distance2cm` | (from unit) | cm per code unit |

For a dimensionless model with no density file, `distance_unit` is forced to
`''` and the dust column is set by `taumax` / `tauhomo` (see below).

### Source geometry

| Parameter | Default | Description |
|-----------|---------|-------------|
| `source_geometry` | `'point'` | `'point'`, `'uniform'`, `'uniform_xy'`, `'gaussian'`, `'exponential'`, `'sech'`, `'exp_spiral'`, or `'external_{sph,cyl,rec}'` |
| `xs_point`, `ys_point`, `zs_point` | 0.0 | Point-source location |
| `source_zscale` | NaN | Vertical scale height (`gaussian`/`exponential`/`sech`/`exp_spiral`) |
| `source_rscale` | NaN | Radial scale length of the exponential disk (`exponential`/`sech`/`exp_spiral`) |
| `radiation_angular_PDF_file` | `''` | Angular PDF for external illumination |

For multi-component galaxies (disk + bulge, Sersic / boxy / bar bulges, spiral
arms) use the multi-source `nsource` / `src_*` parameters in
[§5](#5-multiple-stellar-populations-and-galaxy-models).

### Source configurations (monochromatic vs SED)

MoCafe runs one or more internal sources, an external isotropic radiation
field, or an internal source composed with an external field, in either the
monochromatic (scattering-only) mode or the SED mode:

| Source configuration | Monochromatic (scattering only) | SED (spectrum → dust emission) |
|---|---|---|
| Single internal source (point / uniform / gaussian / disk / bulge) | supported | supported |
| Multiple internal sources (`nsource > 1`) | supported | supported |
| External isotropic field (`source_geometry = 'external_*'`) | supported | supported |
| Internal source(s) + external field composed in one run | supported | supported |

Monochromatic mode does grey single-wavelength scattering with `par%albedo` and
`par%hgg`; SED mode (`par%use_sed = .true.`) transports over a wavelength grid
and optionally drives dust thermal emission.  Multiple internal sources are set
with `par%nsource > 1` and the `par%src_*` arrays ([§5](#5-multiple-stellar-populations-and-galaxy-models))
— this works in **both** modes, not only in SED.  A single internal source uses
the scalar `source_geometry`.  The external-only field uses
`source_geometry = 'external_{sph,cyl,rec}'`; the composed internal + external
case is described under [Composition](#composition-internal-source--external-field).

### Dust & scattering

| Parameter | Default | Description |
|-----------|---------|-------------|
| `albedo` | 0.3253 | Dust single-scattering albedo |
| `hgg` | 0.6761 | Henyey–Greenstein asymmetry `g` |
| `cext_dust` | 1.6059e-21 | Dust extinction per H nucleus [cm²] |
| `scatt_mat_file` | `''` | Tabulated Mueller matrix (`data/mueller_*.dat`); enables Stokes |
| `use_stokes` | `.true.` | Stokes polarization (auto-off if no `scatt_mat_file`) |

### Optical depth & density

| Parameter | Default | Description |
|-----------|---------|-------------|
| `taumax` | -999 | Radial optical depth, center → outer edge (sets the density scale) |
| `tauhomo` | -999 | Optical depth of the volume-equivalent homogeneous medium |
| `density_file` | `''` | 3-D density cube (FITS/HDF5); `rhokap = density·cext_dust·distance2cm` |
| `reduce_factor` | 1 | Down-sampling factor for the density file |
| `centering` | 0 | Re-centering mode for the density file |
| `density_zscale`, `density_rscale`, `density_powerlaw_index` | NaN | Analytic density modulations for `'sphere'`/`'cylinder'`/`'Plummer'` |

### Peel-off observers

If `nxim`,`nyim` > 0, an image is peeled off toward each observer.  Up to
`MAX_OBSERVERS = 181` observers per run.

| Parameter | Default | Description |
|-----------|---------|-------------|
| `nobs` | 1 | Number of observers |
| `nxim`, `nyim` | 129 | Image pixels |
| `dxim`, `dyim` | NaN | Pixel size (auto to cover the grid if unset) |
| `distance` | NaN | Observer distance; renormalizes `(obsx,obsy,obsz)` |
| `inclination_angle`, `position_angle`, `phase_angle` | NaN | Observer angles [deg] (arrays) |
| `alpha`, `beta`, `gamma` | NaN | Euler rotation angles [deg] (alternative) |
| `obsx`, `obsy`, `obsz` | NaN | Explicit observer direction (alternative) |

See `docs/MoCafe_Geometry.pdf` for the angle conventions.

### Output control

| Parameter | Default | Description |
|-----------|---------|-------------|
| `file_format` | `'hdf5'` | `'hdf5'` or `'fits'` — authoritative for the output container |
| `out_file` | `''` | Output file with optional directory. When blank, derive the name from the input and write in the launch directory. |
| `out_bitpix` | -32 | FITS bitpix (-32 = float32, -64 = float64) |
| `save_direc0` | `.false.` | Also write the unattenuated direct image `Direct0` |
| `output_normalization` | `'luminosity'` | Output normalization |
| `sightline_tau` | `.false.` | Also write a sight-line optical-depth map for each pixel |

The `TOT_LUM` image header gives the total source luminosity. For an
external isotropic field of mean intensity `J`, the incident luminosity
is `pi * J * A`, where `A` is the illuminated boundary area. Under
`output_normalization='intensity'`, a relative external field uses
`J=1`. An absolute external spectrum retains its specified or
spectrum-derived `J` in this header. An xy-periodic rectangular field
enters through the two z faces.

---

## Dust Thermal Emission (v2.00)

MoCafe v2.00 transports photons over a wavelength grid, absorbs starlight in
the dust, and re-emits the absorbed energy as thermal dust emission.  A run
proceeds: **SED transport** (panchromatic scattering) → **J_λ tally** (mean intensity
in each cell) → **dust emission** (Lucy+SEDust or Bjorkman & Wood) →
observer SED images.

Turn it on with `par%use_sed = .true.`; add `par%save_jlam` and
`par%use_dustemis` for the emission.  All of it is **opt-in** — a plain
monochromatic scattering run is unchanged.

### The SEDust grain library

The Lucy emission engine is the **SEDust** library, self-contained
under `SEDust/`: `SEDust/sed/src/` is byte-identical to SEDust v1.00 revision
`9a2b7c1` (2026-10-22), and so is `SEDust/sed/build_lib.sh` except for its two
default HDF5 prefixes, `/opt/hdf5_intel` and `/opt/hdf5_gfortran` here
(`/data/opt/...` upstream).  `make` builds
it as part of MoCafe:

```bash
make main                                # builds SEDust/sed/lib/libsedust.a when needed
make sedust                              # rebuild the archive alone
```

The archive is compiled against the HDF5 Fortran modules, so it must come from
the same HDF5 as MoCafe.  `make main` records the `HDF5`/`HDF5_PREFIX` it was
built with in `SEDust/sed/lib/hdf5_build.txt` and rebuilds the archive when
they change or a source under `SEDust/sed/src/` is newer.  Running
`SEDust/sed/build_lib.sh` by hand uses that script's own default prefix,
`/opt/hdf5_intel`, the same as the Makefile's; with any other `HDF5_PREFIX`
for MoCafe it would mix two HDF5s, so `make sedust` is the way to rebuild the
archive.

**Data works out of the box.** Each model's whole optics is one HDF5 product,
`SEDust/data/<model>/sedust_<model>.h5` (~44 MB for the six), and those are
committed together with the dielectric functions, the ZDA model definition and
the DustEM definitions of THEMIS and G18 Model D; `par%sed_datadir`
defaults to blank so MoCafe auto-resolves the SEDust data directory relative to
the `MoCafe.x` executable at run time — a fresh checkout runs dust emission from
any working directory with no path editing.  That directory is the data root for
the whole build, the dielectric functions included, so there is no directory to
change into either.  You only need `SEDust/populate_data.sh` to fetch what is
kept out of git — the 17 MB D16 spheroid Q-library (used only by the non-default
graphite path), the text Q tables and extinction curves, and the 25 MB
distributed ZDA optics tables, which a run that has `sedust_zubko.h5` never
opens (that product carries them as its default `/qtable`) and only an `HDF5=0`
build needs; edit the source path inside that script,
or set `SEDUST_SRC=/your/SEDust`, to point at your own SEDust tree.

### 1. Multi-wavelength (SED) mode

| Parameter | Default | Description |
|-----------|---------|-------------|
| `use_sed` | `.false.` | Enable panchromatic (multi-wavelength) scattering transport |
| `save_jlam` | `.false.` | Tally `J_λ(x,y,z)`; **opt-in**, required by the `'lucy'` dust emission |
| `use_dustemis` | `.false.` | Add dust thermal emission (requires `use_sed`); **leave this and `save_jlam` off for scattering only** over the wavelength range |
| `nlambda` | 128 | Number of log-spaced wavelength bins. Binning only — a packet's wavelength is drawn continuously from the spectrum, and `s_ext`/albedo/`g` are read at that wavelength, so `nlambda` sets output resolution, not sampling fidelity |
| `lambda_min`, `lambda_max` | 0.0912, 2000 | Wavelength range [µm] |
| `lambda_ref` | 0.55 | Reference wavelength [µm]; `taumax`/`tauhomo` and the grid opacity are defined here |
| `kext_file` | `''` | **Override.** Explicit table of `λ, albedo, ⟨cos⟩, C_ext/H`, read directly and without building a grain model at all. Leave blank (default) and the cross sections come from the `dust_model` grain model, which serves its own precomputed extinction curve (`sed_kext`) on the model's wavelength grid. Set it only to force a different table, and only if it came from the same model — a mismatch silently breaks the absorbed-power/reemission balance |
| `source_spectrum` | `''` | Two-column source spectrum `λ, L_λ` (single source); column units set by `spectrum_type` |
| `spectrum_type` | `'shape'` | Column units of every source spectrum file (see below) |
| `tstar` | -999 | Planck source temperature [K] (single source), if no `source_spectrum` |
| `luminosity` | -999 (unset) | **Physical** stellar luminosity [erg/s] — required for absolute dust temperatures |
| `ext_spectrum` | `''` | External-field spectrum file (columns set by `spectrum_type`; column 2 is the mean-intensity density `J_λ`) |
| `ext_tstar` | -999 | External-field Planck temperature [K] (shape) |
| `ext_intensity` | -999 | Band mean intensity `J` [erg/s/cm²/sr]; sets the absolute scale of a shape external spectrum or rescales an absolute `ext_spectrum` file |
| `ext_geometry` | `''` | Boundary the external field enters through **when composing** an internal source with an external field: `'sph'` / `'cyl'` / `'rec'` (blank auto-selects from `geometry`/`rmax`).  The external-*only* run uses `source_geometry='external_*'` instead — see [Composition](#composition-internal-source--external-field) |

Wavelength-dependent extinction is applied as a grey rescaling for each photon
`s_ext = C_ext(λ)/C_ext(λ_ref)`, so the grid stores the reference-wavelength
opacity and all three raytracers are shared with the mono path.  In SED mode
`distance_unit` sets the physical length scale (1 code unit = 1 distance unit),
needed for absolute intensities and temperatures.

`spectrum_type` sets the shape-vs-absolute treatment and the column units of
every source spectrum file (`source_spectrum`, `src_spectrum(:)`):

| `spectrum_type` | Column 1 | Column 2 |
|-----------------|----------|----------|
| `'shape'` (default) | `λ` [µm] | `L_λ` [arbitrary] — renormalized to `luminosity` (legacy) |
| `'per_um'` | `λ` [µm] | `L_λ` [erg/s/µm] |
| `'per_ang'` | `λ` [Å] | `L_λ` [erg/s/Å] |
| `'per_hz'` | `ν` [Hz] | `L_ν` [erg/s/Hz] |
| `'per_ev'` | `E` [eV] | `L_E` [erg/s/eV] |

A physical (non-`'shape'`) type is **absolute**: when `luminosity` (or
`src_lum(i)` for a multi-source component) is left unset, the source luminosity
[erg/s] is derived from the file integral over the wavelength grid; when set, the
file is rescaled to that value.  `'shape'` keeps the legacy behavior (the file is
renormalized and `luminosity` supplies the absolute scale).  Planck (`tstar`)
sources are always shapes.  A physical `spectrum_type` requires `use_sed`.  For an
external field (`ext_spectrum`) column 2 carries the mean-intensity density `J_λ`
in the same convention (e.g. `[erg/s/cm²/sr/µm]` for `per_um`).

External illumination in SED mode: the external geometries (`external_sph`,
`external_cyl`, `external_rec`) are supported.  The external field is given as an
isotropic mean intensity — either a shape (`ext_spectrum` file or `ext_tstar`
Planck) scaled by the band mean intensity `ext_intensity`, or an absolute
`ext_spectrum` file (whose `J` is derived from the file integral when
`ext_intensity` is unset).  The luminosity entering the grid is
`L = π·J·A_surface`, where `A_surface` is the illuminated boundary area:
`4π(rmax·distance2cm)²` for `external_sph`, the six box faces for `external_rec`,
and the side plus both end caps for `external_cyl`.  This `L` becomes
`par%luminosity` for the absolute image normalization.  The spectrum priority is
`ext_spectrum` file > `ext_tstar` Planck > global `source_spectrum`/`tstar`.

Restrictions: no Stokes, no `(a,g)`/`tau` scans.

#### Composition (internal source + external field)

An internal source (or sources) and an external isotropic field can illuminate
the medium in a single run.  This activates when at least one internal source is
present (`nsource >= 1`, with `source_geometry` **not** an `external_*` value)
and the external field is also switched on — `par%ext_intensity > 0` in the
monochromatic mode, or `ext_intensity > 0` / `ext_spectrum` / `ext_tstar` set in
SED mode.

- `par%ext_geometry` (`'sph'` / `'cyl'` / `'rec'`; blank auto-selects from
  `geometry`/`rmax`) sets the boundary the external field enters through, used
  **only** when composing.  The external-only run keeps
  `source_geometry='external_*'`.
- Luminosity model: `L_int` is the internal total (a single `par%luminosity`, or
  `Σ src_lum` for multiple sources) and `L_ext = π·J·A_surface`, with
  `J = ext_intensity` (monochromatic) or `J` from `ext_intensity`/`ext_spectrum`
  (SED).  The total is `L_tot = L_int + L_ext`, and `par%luminosity` (the output
  normalization) is set to `L_tot`.  `A_surface` is `4π(rmax·distance2cm)²`
  (`sph`), the six box faces (`rec`), or the side plus both end caps (`cyl`).
- Each photon's origin is drawn internal-vs-external in proportion to
  `L_int : L_ext`, and every packet carries `L_tot / no_photons`.  The run
  reports `TOT_LUM = L_int + L_ext`, and the composed image equals
  (internal-only) + (external-only) within Monte-Carlo noise.
- Composition is incompatible with Stokes polarization (`use_stokes`) and with
  the `(a,g)`/`tau` scans (`use_ag_list` / `use_tau_list`).  Pre-existing
  external-only and internal-only runs are unchanged.

### 2. Mean intensity J_λ in each cell

| Parameter | Default | Description |
|-----------|---------|-------------|
| `save_jlam` | `.false.` | Tally `J_λ(x,y,z)` (Lucy 1999 pathlength estimator); write `<base>_jlam` |

Writes `J_lambda(λ,x,y,z)`, the wavelength-integrated `J_bol`, and an
absorbed-energy check (`EABS_A` pathlength tally vs `EABS_B` event counter).
Memory ≈ `nλ × ncell × 8` bytes per MPI rank.  Works on the **Cartesian grid
and the AMR octree** (tally in each leaf); the whole dust-emission suite (SED
mode, `J_λ`, Lucy, single-Teq, table, B&W, MRW) runs identically on both.
On AMR the `_jlam`/`_dustsed`/`_bwdust` outputs are arrays indexed by leaf plus a
`LeafXYZ` table of leaf centers. Fully contained clumps use the same layout,
with one entry for each clump.

### 3. Dust emission — Mode 1 (Lucy 1999 + SEDust)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `use_dustemis` | `.false.` | Compute dust emission (requires `use_sed`) |
| `dust_emission_method` | `'lucy'` | `'lucy'` (SEDust) or `'bw01'` (Bjorkman & Wood) |
| `dust_model` | `'astrodust'` | SEDust grain model: `'astrodust'` (Hensley & Draine 2023), `'dl07'` (Draine & Li 2007), `'mrn'` (Mathis, Rumpl & Nordsieck 1977 as normalized by Draine & Lee 1984 — graphite + silicate on `a^-3.5` over 0.005–0.25 µm, with no PAHs, so the emergent SED carries no aromatic features), `'zubko'` (Zubko et al. 2004 BARE-GR-S), `'themis'` (THEMIS: Jones et al. 2013 carbon grains, Köhler et al. 2014 silicates, Ysard et al. 2015 densities and mass ratios, read from its DustEM input files), or `'g18d'` (Guillet et al. 2018 Model D, read the same way) |
| `sed_datadir` | `''` (auto) | The SEDust data directory, and the only path a run names; blank auto-resolves to `<MoCafe.x dir>/SEDust/data`. It is the data root for the whole build — the optics product, the dielectric functions and the default extinction curve all resolve inside it, so there is no working directory to change into. The whole of the named model's optics — its wavelength axis, its `(λ, a_eff)` cross sections and its size-integrated extinction curve alike — is one file, `<sed_datadir>/<dust_model>/sedust_<dust_model>.h5`; what is not optics comes from beside it (the dielectric functions and PAH cross sections under `dielectric/`, the ZDA config, size distributions and calorimetry under `zubko/`, the DustEM `GRAIN_*.DAT`, wavelength grid and heat capacities under `themis/` and `g18d/`; the HD23 size distribution is analytic and nothing is read for it). That product carries **one** wavelength axis with the Lyman limit marked in it, so the grain model's grid is a view of it rather than a choice of file: its non-ionizing part unless `lambda_min` asks for shorter wavelengths, and then the whole axis. `grain_model_mod` decides that from `lambda_min`; there is nothing to set. The two views are 1129 of 1762 wavelengths for `astrodust`, 1129 of 1823 for `dl07` and `mrn`, which share an axis, 866 of 1201 for `zubko`, 750 of 800 for `themis` and `g18d`; the cut is an index cut at the last node at or below the Lyman limit, so the grid covers that limit whichever model is named, and on `examples/dustemis/model_compare_astrodust.in` the wider one costs a factor ≈2.4 in wall time and moves the emitted SED by 0.02 % (median over bins above a tenth of the peak) |
| `sed_dl07_sdindex`, `sed_dl07_uisrf` | 7, 1.0 | `dl07` only: WD01 size-distribution index (7 = MW R_V=3.1) and reference field scaling U |
| `sed_kext` | `''` (model default) | Precomputed size-integrated extinction curve the model serves to the transport, interpolated onto its wavelength grid. Blank takes `/kext` from the model's own product, which is the same size integral over the same optics on the same axis — read on the whole of it, so it covers whichever view the grid is. Naming a file makes it mandatory (the run stops if it cannot be read) and it must come from the same model **and size distribution** as the emission: change `sed_dl07_sdindex` and the curve has to be regenerated with SEDust's `calc_kext.x` |
| `sed_NT`, `sed_Tlo`, `sed_Thi` | 200, 2.7, 5000 | Grain temperature grid |
| `dust_niter` | 1 | Lucy iterations for dust self-absorption (1 = non-iterative) |
| `dust_no_photons` | 1e6 | Dust-emission photons per iteration |
| `dust_tol` | 1e-3 | Convergence on the total emitted luminosity |

`'lucy'` requires `save_jlam`; `'bw01'` refuses it (B&W writes its absorbed
power and temperature to `_bwdust` and has no `J_λ` output).  The emission spectrum in each cell comes from
SEDust (equilibrium + stochastically heated grains + PAH features); the
luminosity in each cell is set to the locally absorbed power, so energy is
conserved exactly.  With `dust_niter > 1` the re-emitted photons are
transported so dust self-absorption heats other cells (needed at high τ_IR).
Writes `<base>_dustsed` (emergent + intrinsic SED, a pixel-resolved
`DustEmis_image(x,y,λ)`, and `Tdust`/`Ldust` maps for each cell).

**Emission-solver speed options** (exact solve is ~0.1 s/cell):

| Parameter | Default | Description |
|-----------|---------|-------------|
| `dust_single_teq` | `.false.` | One mixture equilibrium T per cell — fastest (~55× vs full stochastic); true `Teq`; **no PAH/stochastic features** |
| `dust_fast_table` | `.false.` | Interpolate emission in the absorbed power U (relative to the reference field) over a fixed reference shape; SED-shape error up to 4 % at τ_V = 1, 16 % at τ_V = 5; keeps stochastic/PAH; use the exact solve for τ_V ≫ 1 |
| `dust_nU` | 40 | U-grid size for the table path |

### 4. Dust emission — Mode 2 (Bjorkman & Wood 2001)

Set `dust_emission_method = 'bw01'`.  Approximate, equilibrium, mixture
mean-opacity, **no iteration**: fixed-energy packets scatter and
absorb+immediately-reemit, each absorption raising the local temperature and
resampling the wavelength from the temperature-correction spectrum.  Needs
only the mixture opacity, no stochastic solve.  No PAH features.  Writes
`<base>_bwdust` (equilibrium `Tdust` and absorbed-power maps); the emergent
dust emission lands in the observer `Scattered` SED image.

### 5. Multiple stellar populations and galaxy models

A catalog can contain one entry. With `nsource=1`, a positive
`src_lum(1)` or `src_tstar(1)`, a spectrum file, a non-default
`src_geometry(1)`, or a nonzero `src_x/y/z(1)` selects the
catalog. Otherwise the scalar source keys apply.

| Parameter | Default | Description |
|-----------|---------|-------------|
| `nsource` | 1 | Number of entries in the stellar source catalog |
| `src_geometry(i)` | `'point'` | Geometry of each source (see the list below) |
| `src_tstar(i)` | -999 | Planck temperature of each source [K] |
| `src_spectrum(i)` | `''` | Spectrum file of each source (overrides `src_tstar`) |
| `src_lum(i)` | -999 | Luminosity of each source [erg/s] (equal split if unset; derived from the file integral for an absolute `spectrum_type` file) |
| `src_x/y/z(i)` | 0 | Position of each source (`point`) |
| `src_zscale(i)` | -999 | Vertical scale height (`gaussian`/`exponential`/`sech`/`exp_spiral`) |
| `src_rscale(i)` | -999 | Radial scale length of the exponential disk (`exponential`/`sech`/`exp_spiral`) |
| `src_sersic_index(i)` | 4 | Sersic index n of a `sersic` bulge |
| `src_reff(i)` | -999 | Effective radius of a `sersic` bulge / scale of a `boxy`/`bar`/`xbar` bulge |
| `src_axial_ratio(i)` | 1 | Vertical flattening of a `sersic`/`boxy`/`bar`/`xbar` bulge |
| `src_boxiness(i)` | 2 | Boxiness exponent of a `boxy`/`bar`/`xbar` bulge (2 = ellipsoid, >2 = boxy) |

**Source geometries** (`src_geometry`, and the single-source `source_geometry`
with the `source_rscale`/`source_zscale` scalars):

- `point`, `uniform`, `gaussian` — as before.
- `exponential` — radially exponential disk (`r ~ r e^{-r/rscale}`, drawn with
  the alias-free `rand_r1exp`) times a vertical exponential.  Falls back to a
  plane-uniform disk when the radial scale is unset.
- `sech` — the same radial disk with a vertical `sech²` profile.
- `exp_spiral` — the exponential disk modulated by log-spiral arms (rejection on
  the azimuth; see the spiral parameters below).
- `sersic` — a 3-D deprojected Sersic bulge (index n, effective radius Re,
  oblate `axial_ratio`), the radius **alias-sampled** from the analytic
  cumulative (`random_sersic.f90`).
- `boxy` / `bar` / `xbar` — generalized-ellipsoid bulges with boxiness exponent
  `src_boxiness` (`random_bulge.f90`, Gibbs-sampled).

**Spiral arms and disk vertical profile** (shared by the `exp_spiral` sources
and the `cylinder` dust density):

| Parameter | Default | Description |
|-----------|---------|-------------|
| `spiral_m` | 0 | Number of log-spiral arms (0 = axisymmetric, no arms) |
| `spiral_pitch` | 15 | Pitch angle [deg] |
| `spiral_amp` | 0.5 | Arm amplitude in `1 + amp·sin(m(ln r/tan p − φ))` |
| `density_zprofile` | `'exp'` | Vertical dust profile: `'exp'` = `e^{-|z|/zscale}`, `'sech'` = `sech²(z/zscale)` |

Sources are sampled in proportion to their luminosity; `luminosity` becomes
`Σ src_lum`.  Examples: a hot young disk + a cool old bulge
(`examples/galaxy/galaxy_sed.in`), a face-on spiral galaxy with a Sersic bulge
(`examples/galaxy/spiral_faceon.in`), and the Milky-Way all-sky
(`examples/milkyway/mw_allsky.in`).

### 6. HEALPix all-sky interior observer (Milky Way)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `allsky` | `.false.` | Observer sits **inside** the medium; bin every event by sky direction |
| `allsky_x/y/z` | 0 | Interior observer position (code units) |
| `allsky_nside` | 64 | HEALPix resolution (power of 2); `npix = 12·nside²` |

Requires `use_sed = .true.`.  Writes `<base>_allsky`, a **HEALPix** `(npix, λ)`
surface-brightness map (RING scheme, equal-area pixels) of the light peeled
toward the interior observer: the scattered and direct starlight (the diffuse
Galactic light) and, with `dust_emission_method = 'bw01'`, the dust
reemission.  The Lucy method does not peel its dust-emission packets; its
thermal image is the ordinary observer image of `_dustsed`.  With `allsky` on,
every peel goes to the map and none to the tangent-plane images.  The file carries the standard HEALPix keywords
(`PIXTYPE`, `ORDERING='RING'`, `NSIDE`, `NPIX`, `OMEGAPIX`) plus a `PixelDir`
table of pixel-center unit vectors, so it reads directly with `healpy`
(1-based RING here maps to 0-based `healpy` with no offset — pixel *j* is at
array index *j*−1).  Works on **the Cartesian grid, the AMR octree and the
clumpy medium** (the event→observer optical depth uses the matching segment
walk); the observer may sit anywhere inside the domain (in the clumpy medium
also inside a clump or between clumps) or outside it.  See
`examples/milkyway/mw_allsky.in` (starlight, with the Lucy dust emission in
`_dustsed`), `examples/milkyway/mw_cirrus.in` (starlight and dust emission in the
map, `bw01`), and `examples/milkyway/plot_healpix.py`.

### 7. Modified Random Walk (high optical depth)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `use_mrw` | `.false.` | Diffusion step in optically thick cells (Min 2009; Robitaille 2010) |
| `mrw_gamma` | 2.0 | Trigger threshold on the nearest-wall optical depth (see below) |

Requires `use_dustemis`; not available with `xy_periodic`.  It acts in two
places:

* **Lucy energy passes** (monochromatic scattering walk).  The trigger is the
  transport scattering optical depth (1−g)σR₀ at the packet wavelength;
  absorption decays the packet weight along the diffusion path and is
  tallied in J_λ.  The Lucy transport also applies Russian roulette so
  high-albedo, high-τ clouds do not diffuse forever.  Its speedup is large
  only when cells are very thick and nearly pure-scattering.
* **Bjorkman & Wood transport** (thermal walk).  After a packet has had 30
  events, one of them a reemission, in its cell, absorptions, reemissions,
  and scatterings are replaced by one diffusion step to the surface of a
  sphere inside the cell.  The diffusion coefficient and the heating use
  the dB_λ/dT-weighted means of the transport extinction s_ext(1−a g) and of
  the absorption at the cell temperature.  The path is the first-passage
  diffusion path plus a boundary correction (17/24) R, from the Eddington
  approximation to the mean exit cosine.  The packet keeps its
  energy and leaves outward (p(μ) ∝ μ(1+3μ/2)) with a wavelength drawn from
  dB_λ/dT; the exit, not the event that started the step, is peeled to the
  observers.  The sphere never contains the all-sky observer.  A step is taken only if the sphere
  is thick (R₀ρχ̄ > `mrw_gamma`), at most 1% of the dB/dT weight sees
  optical depth below 1 across it, and at least 10 absorptions are
  expected.  The radius is reduced so that one step raises the cell
  temperature by more than 2% with probability at most 1% under the
  sampled path law.  In cold cells (small mean IR opacity) the walk seldom
  triggers.  For grey dust use `mrw_gamma` ≳ 10; a grey 3D test agreed with
  the run without MRW to 0.03% in total absorbed power.  For non-grey dust
  the step underestimates the deposit.  Resolved walks in a single
  astrodust sphere at fixed temperature give −36%/−23% at 144 K,
  −18%/−13% at 309 K, and −7%/−5.5% at 480 K for sphere optical radii
  10/30, and at 50–309 K their exit spectrum is redder than the dB/dT exit
  of the step.  For non-grey dust use `mrw_gamma` ≥ 30.  In a 3D test (an
  astrodust sphere of τ_V = 3×10⁴ with cells of 84–480 K, 4000 packets, two
  seeds) γ = 30 changed the total absorbed power by −1.4% and the
  radial-bin mean temperatures by at most 0.6%, in 52 min against 113 min
  without MRW on 32 ranks; γ = 10 gave −9.0% and about −2% in the
  temperatures at r ≈ 1–3 cells from the center.  The run log reports the
  steps taken, why attempts were declined, and the fraction of the total
  absorbed power deposited by MRW steps, including repeated absorption.
  To measure the change in total heating for a model, compare with a run
  using `use_mrw = .false.`.

### Minimal example

```fortran
&parameters
 par%no_photons  = 2.0e6
 par%use_sed     = .true.
 par%save_jlam   = .true.
 par%use_dustemis     = .true.
 par%dust_single_teq  = .true.      ! fast equilibrium solve
 par%luminosity  = 3.828e33         ! erg/s
 par%nlambda     = 100
 par%lambda_min  = 0.0912
 par%lambda_max  = 2000.0
 par%dust_model  = 'astrodust'      ! optics and emission from one model
 par%tstar       = 1.0e4
 par%taumax      = 5.0
 par%source_geometry = 'point'
 par%distance_unit   = 'pc'
 par%rmax = 1.0
 par%nx = 33
 par%ny = 33
 par%nz = 33
 par%distance = 1.0e5
/
```

See `examples/dustemis/`, `examples/multipop/`, `examples/galaxy/`,
`examples/milkyway/`, and the SEDust/mode benchmarks in `examples/benchmarks/`.

---

## Quasi-Random Photon Launching

`launch_sequence = 'sobol'` replaces the *launch* draws of every packet — the
compose origin, the source component, the wavelength (by inverting the
cumulative luminosity of the spectrum), the emission direction, and the
external-sphere entry point — by an Owen-scrambled Sobol point indexed by the
global photon number.  Every draw after launch (forced first scattering,
Henyey–Greenstein, free paths) stays on the Mersenne Twister, so the transport
estimator is unchanged and unbiased.  Benefits: near-proportional packet
counts in every wavelength bin (the count in a bin of probability `p` deviates
from `pN` by order one instead of binomially), lower noise in the
`Direct`/`Direct0` images, and a launch set that is **independent of the MPI
task count** (the `Direct0` cube is bit-identical for any `-np` for a point,
`uniform` or `uniform_xy` source and every external field; the spherical field
peels from a cloud-surface point placed by Sobol dimensions 8-9.  The
rejection-based or stateful position samplers, `gaussian`, `exponential`,
`sech`, `exp_spiral`, `sersic`, `boxy`, `bar`, `xbar`, keep the Mersenne
Twister, so those direct images depend on the rank count).  `qmc_seed`
selects the scramble; use several seeds as independent replicates for error
estimates.  All three external-illumination boundaries (`sph`, `rec`, `cyl`)
have quasi-random entry mappings, and the dust-emission packets are launched
from a second, decorrelated scramble stream (the same set is reused across the
Lucy iterations, which correlates them as common random numbers).
Restrictions: not combined with `use_stokes`, the `(a,g)`/tau scans, or
`radiation_angular_PDF_file`.  `python/qmc_replicates.py` runs a namelist over
several scrambles and reports the replicate RMS and the effective
photon-number gain.  Design and validation:
`docs/QUASI_RANDOM_LAUNCH_MOCAFE.md`.

---

## Single-Run Scans

One Monte-Carlo run yields the scattered image for a whole grid of parameters.
Both scans are restricted to the no-Stokes Henyey–Greenstein path
(`use_stokes = .false.`).  References:
[Seon 2010, PKAS, 25, 177](https://ui.adsabs.harvard.edu/abs/2010PKAS...25..177S/abstract)
and [Jonsson 2006, MNRAS, 372, 2](https://ui.adsabs.harvard.edu/abs/2006MNRAS.372....2J/abstract);
the algorithm memo is `docs/MoCafe_agtau_scan.pdf`.

### (albedo, asymmetry-factor) scan — Seon 2010

| Parameter | Default | Description |
|-----------|---------|-------------|
| `use_ag_list` | `.false.` | Enable the `(a,g)` scan → `scatt(x,y,albedo,hgg)` |
| `albedo_list` | NaN | Albedo grid (empty → 0.1 … 1.0) |
| `hgg_list` | NaN | Asymmetry grid (empty → 0.0 … 0.9) |

Photons are tracked at the single simulated `g0 = par%hgg` (use 0.4–0.5);
per-`(a,g)` reweighting fills the extra axes with no extra random numbers.  The
`Direct`/`Direct0` images stay 2-D.  The slice at `(a*, g0)` is bit-identical to
a single run.

### Polychromatic optical-depth (tau) scan — Jonsson 2006

| Parameter | Default | Description |
|-----------|---------|-------------|
| `use_tau_list` | `.false.` | Enable the `tau` scan → adds a `tau` axis |
| `tau_list` | NaN | Target `taumax` values (empty → √2-spaced `tau/taumax` in [0.5,2]; the reference `par%taumax` is auto-inserted) |

Photons are tracked at the reference `tau0 = par%taumax`; a closed-form
reweighting (Jonsson eq. 31) produces every `tau_list` slice.  Composes with the
`(a,g)` scan:

| | image |
|---|---|
| neither | `scatt(x,y)` |
| `use_ag_list` | `scatt(x,y,a,g)` |
| `use_tau_list` | `scatt(x,y,tau)` + `direc(x,y,tau)` |
| both | `scatt(x,y,a,g,tau)` + `direc(x,y,tau)` |

Unlike `(a,g)`, the **direct** beam is `tau`-dependent (it gains a `tau` axis;
`Direct0` stays 2-D).  Variance grows as `tau/taumax` departs from 1 — keep
`tau_list` within ~2–3× of `par%taumax` and put `par%taumax` near the middle.
The reference is the realized depth of the medium, set after it is built, in
the measure of the input target (`taumax`, else `tauhomo`; `taumax` without a
target).  It equals the target unless a direct clump opacity (`clump_tau0`,
`clump_ndust`, `clump_nH`) takes precedence over it.
Works with internal point/extended sources **and** external illumination
(`external_{sph,cyl,rec}`) — the external direct beam is tau-aware.

---

## Clumpy Medium

`par%grid_type = 'clump'` (or `use_clump_medium = .true.`).  A sphere of radius
`par%rmax` holds N discrete, non-overlapping spherical dust clumps; the
inter-clump space is vacuum.  Dust only (no velocity/temperature).  Algorithm
memo: `docs/MoCafe_clump.pdf`; examples in `examples/clump_sphere/`.

| Parameter | Default | Description |
|-----------|---------|-------------|
| `rmax` | -999 | Outer sphere radius (required) |
| `clump_radius` | -1 | Clump radius (required for a generated population) |
| `clump_f_cov` / `clump_f_vol` / `clump_N_clumps` | -1 | Clump count — specify exactly one |
| `clump_tau0` | -1 | Dust optical depth of one clump, center → surface (`κ = tau0/clump_radius`) |
| `clump_ndust` / `clump_nH` | -1 | Dust / H density of each clump (`κ = n·cext_dust·distance2cm`) |
| `rmin` | 0.0 | Inner cavity radius (with `clump_fully_inside = .false.` it bounds the centers only) |
| `clump_fully_inside` | `.true.` | Require each clump entirely inside the shell; with `.false.` only the centers, and the chords are cut at `rmax` (not available with `use_dustemis` or `save_jlam`) |
| `cone_opening` | 0.0 | Biconical placement half-angle [deg] (0 → full sphere) |
| `clump_input_file` | `''` | Load a clump population instead of generating one (see below) |
| `save_clump_info` | `.false.` | Write the generated clump table to `<base>_clumps.*` |
| `clump_sed_points` | 64 | Volume points of each emitting clump for the emergent dust SED and image (Lucy dust emission) |

If no clump opacity is given, `par%taumax` or `par%tauhomo` sets it: the
opacity of every clump is scaled by one factor so that the realized population
meets the target.  In a clump medium `taumax` is the radial optical depth from
the center to `rmax` averaged over all directions (computed exactly for each
clump), not the depth along the single `+z` ray used by the Cartesian and AMR
media.  `tauhomo` is the radial
depth of the same dust spread uniformly over the shell.

A loaded table (`clump_input_file`) fixes positions, radii and opacities;
`taumax`/`tauhomo` still rescale its opacities.  The generation keys
(`clump_radius`, `clump_N_clumps`, `clump_f_vol`, `clump_f_cov`, `clump_tau0`,
`clump_ndust`, `clump_nH`, `cone_opening`, the radial profiles and their
coefficients, `clump_profile_file`) stop the run when given with a table.  A table with
overlapping clumps stops the run (touching clumps are accepted), and with
`clump_fully_inside = .true.` so does a clump that crosses `rmax` or `rmin`
(tangent clumps are accepted).

**Dust emission in clumps** (`use_sed`, `save_jlam`, `use_dustemis` with
`dust_emission_method = 'lucy'`; `clump_fully_inside = .true.`): every clump
is one dust zone with one radiation field `J_λ` (path-length tally over its
chords), one absorbed power and one emission spectrum; the interclump medium
is vacuum.  A clump thick to its heating radiation is warmer on its heated side
than inside, which one zone does not resolve: the zone conserves the absorbed
and emitted power of the clump, not its internal temperature structure.  The
emergent dust SED and image trace `clump_sed_points` points uniform in each
clump, each from its own position with its full path, so the self-absorption
of the clump (the escape factor of a sphere) and a partial occultation by a
foreground clump are resolved.  Measured error of the flux of one isolated
clump against the escape factor of a uniform sphere, mean of 8 point sets:
64 points 3e-5, 3e-4, 3e-3, 2e-2 for radius depths 0.1, 1, 3, 10; 4096 points
1.3e-4 or better.  More points also resolve the image of a clump more
finely.  `_jlam` and `_dustsed` list the
clumps like AMR leaves (`J_lambda`, `Tdust`, `Ldust`, `LeafXYZ`).  BW01 writes the equilibrium temperature and absorbed power
of each clump to `_bwdust`. Both the Lucy scattering MRW and the BW01 thermal
MRW use the distance from the packet to the nearest clump surface,
`r_c - |x - c|`, as the maximum diffusion radius. As in the other media, the
thermal MRW step deposits less power than the resolved walk for non-grey dust
in cold, thick regions (the diffusion law assumes the wavelength occupancy of
an infinite medium); keep `mrw_gamma >= 30` there and compare with
`use_mrw = .false.` on a reduced run.  In a 50–90 K astrodust clump test the
thermal MRW deposited 55% of the absorbed power and the total was 5.6% lower
than with resolved transport (standard error 2.3%).  The HEALPix all-sky map (`allsky`) works in the clump
medium: each event-to-observer segment is walked through the clumps, so the
interior observer may sit inside a clump, between clumps or outside the sphere.

Each walk through the clumps has a step limit far above any physical path
(`4 N + 64` steps).  A walk that reaches it has met a geometry defect: the run
stops and prints the start point, direction and distance of that walk; this
does not happen in a valid run.  A table row needs finite coordinates, a radius
> 0 and an opacity >= 0 (0 is a transparent clump).
RSA placement is reliable for volume filling factor ≲ 0.35; MoCafe aborts with
guidance if it cannot place the requested clumps.

**Spatially-varying profiles** (geometry only): `clump_radius_profile`,
`clump_density_profile`, `clump_number_profile` ∈
`constant | powerlaw | gaussian | exponential | file`, each with `*_alpha`,
`*_r0`; tabulated input via `clump_profile_file`.

**Generate a clump file** with the Python tool:

```bash
python python/make_clumps.py --single --rmax 1.0 --clump-radius 1.0 \
       --tau0 1.0 --out clump.fits          # one centered giant clump
python python/make_clumps.py --rmax 1.0 --clump-radius 0.1 --f-cov 1.0 \
       --tau0 1.0 --out clumps.fits          # uniform random population
```

---

## AMR Mode

`par%grid_type = 'amr'` (or `use_amr_grid = .true.`).  An adaptive octree is
read from a generic AMR file produced by the converters or the builder.  Dust
only.  Algorithm memo: `docs/MoCafe_amr.pdf`; examples in `examples/amr_sphere/`,
`examples/amr_tng/`, `examples/amr_ramses/`.

The **dust-emission suite** (SED mode, `J_λ` tally, Lucy+SEDust, single-Teq,
table, B&W, MRW) runs on the AMR octree exactly as on the Cartesian grid — a
"cell" is an octree leaf.  Just add the emission parameters to an AMR input;
the `_jlam`/`_dustsed`/`_bwdust` outputs become arrays indexed by leaf plus a
`LeafXYZ` table of leaf centers.  See `examples/amr_sphere/amr_dustemis.in`.

| Parameter | Default | Description |
|-----------|---------|-------------|
| `amr_type` | `'generic'` | Only `'generic'`; `'ramses'` is rejected (convert first) |
| `amr_file` | `''` | Generic AMR file (`.h5`, `.hdf5`, `.fits`, `.fits.gz`, `.dat`) |
| `dust_density_law` | `'global_dgr'` | Dust opacity model for each leaf (below) |
| `relative_DGR` | 1 | Dust-to-gas ratio relative to that of the grain model of `cext_dust` (already an extinction per H), for `global_dgr` and `laursen09`; 1 keeps the model's own dust |
| `Z_global` | 0.0134 | Uniform metallicity for `laursen09` when no `metallicity` column |
| `Z_ref` | 0.0134 | Reference solar metallicity |
| `f_ion_dust` | 0.01 | Dust survival fraction in ionized gas (Laursen+09) |

The dust scale is set by normalizing to `par%taumax` (radial pole sightline) or
`par%tauhomo` (volume average); for an asymmetric model prefer `tauhomo`.

### Generic AMR file format

A binary table (FITS/HDF5) or text file with **mandatory** columns (read by
name; an index fallback handles legacy files):

| Column | Unit | Description |
|--------|------|-------------|
| x, y, z | distance_unit | Leaf-cell centers |
| level | — | Octree refinement level |
| nH | cm⁻³ | Hydrogen number density (alias `dens`/`gasDen`) |

**Optional** columns (by name): `metallicity` (Z), `xHI` (neutral fraction),
`ndust` (dust pseudo-density).  Header keywords: `BOXLEN`, `ORIGINX/Y/Z`,
`NAXIS2` (= number of leaves).  Any `T`/`vx`/`vy`/`vz` columns are ignored.

### AMR dust models

| `dust_density_law` | Needs (columns) | Opacity of each leaf |
|--------------|-----------------|------------------|
| `global_dgr` | `nH` | `nH·cext_dust·relative_DGR·distance2cm` |
| `from_file` | `ndust` | `ndust·cext_dust·distance2cm` |
| `laursen09` | `metallicity` **and** `xHI` | `(Z/Z_ref)(nHI + f_ion·nHII)·relative_DGR·cext_dust·distance2cm` |

`laursen09` requires an explicit `xHI` column (the `T→xHI` CIE path is deferred
with temperature).

---

## Converters and Tools (`python/AMR_grid/`)

All converters are **dust only**: gas velocity and temperature are not read or
written; the converters and the generic file format are described in
`docs/MoCafe_amr.pdf`.

### Octree builder / validation grid

| Tool | Description |
|------|-------------|
| `AMR_grid.py` | In-memory `AMRGrid` octree builder: uniform / density-gradient refinement, `set_density/metallicity/neutral_fraction/dust_density`, FITS/HDF5/text writers (module-level `write_leaves` for flat leaf arrays). |
| `make_amr_sphere.py` | Generic AMR dust sphere (uniform level or radially refined) for validation. |

### RAMSES converter

`convert_ramses_to_generic.py` parses a native RAMSES output
(`amr_*`/`hydro_*` Fortran-unformatted files, directly — no `yt`).

```bash
python python/AMR_grid/convert_ramses_to_generic.py output_00042 \
       -o sim.fits --output-unit kpc --metallicity-index 6 --emit-ndust
```

| Flag | Default | Description |
|------|---------|-------------|
| `repository` | (positional) | RAMSES dir or `.../output_00042` |
| `-o, --output` | (required) | Output file (`.fits`/`.fits.gz`/`.h5`/`.dat`) |
| `-s, --snapnum` | inferred | Snapshot number |
| `--output-unit` | `kpc` | `cm`/`kpc`/`pc`/`au` |
| `--density-index` | from descriptor | 1-based hydro var for density |
| `--metallicity-index` | from descriptor | 1-based hydro var for Z (or `--metallicity Z` uniform) |
| `--ionization-index` | — | 1-based hydro var for `xHI` |
| `--emit-ndust` | off | Precompute `ndust` via Laursen+09 (`--Z-ref`, `--f-ion`) |

### Illustris-TNG converter

`convert_illustris_to_generic.py` reads a local TNG gas cutout (HDF5,
`PartType0`) or downloads one via the TNG.org API, converts comoving+h units to
physical kpc and `nH`, builds an octree, and assigns `nH`, `metallicity`
(`GFM_Metallicity`), `xHI` (`NeutralHydrogenAbundance`) by Voronoi
nearest-neighbor.

```bash
# local cutout
python python/AMR_grid/convert_illustris_to_generic.py cutout.hdf5 \
       -o galaxy.h5 --grid-type amr --level-max 7 --boxsize 60 --emit-ndust
# or download + convert
python python/AMR_grid/convert_illustris_to_generic.py \
       --api-key YOUR_KEY --simulation TNG50-1 --snap 99 --subhalo-id 0 \
       -o galaxy.h5
```

| Flag | Default | Description |
|------|---------|-------------|
| `input_file` | (positional/optional) | Local cutout HDF5 (omit when using `--api-key`) |
| `-o, --output` | (required) | Output file |
| `--grid-type` | `amr` | `amr` (adaptive) or `uniform` |
| `--level-min` / `--level-max` | 3 / 7 | Octree levels |
| `--dens-threshold` | 0.3 | Density-gradient refinement criterion |
| `--match-resolution` | off | Refine to the local Voronoi cell size (`--resolution-factor`) |
| `--center X Y Z` | density peak | Recenter [physical kpc] |
| `--boxsize` | enclose all | Octree box side [kpc] |
| `--metallicity Z` | — | Uniform Z when `GFM_Metallicity` absent |
| `--emit-ndust` | off | Precompute `ndust` via Laursen+09 |
| `--sfr-mask {keep,drop}` | keep | Density-based handling of star-forming cells (no temperature) |
| `--api-key`, `--simulation`, `--snap`, `--subhalo-id` | — | TNG API download |

### Python analysis (`python/`)

| Tool | Description |
|------|-------------|
| `mocafe_io.py` | Format-agnostic reader/converter. CLI: `python mocafe_io.py {info,peek,convert} <file>`. API: `load_mocafe('out_obs.h5')` → `MoCafeFile` with `.scattered/.direct/.direct0/.total/.stokes('I')`, `.scattered_at(a=,g=,tau=)`, and dust-emission accessors `.dust_sed()`, `.dust_maps()`, `.allsky()`, `.jlambda()`; plus `find_mocafe_outputs(stem)`. |
| `plot_dust_sed.py <run>` | Dust-emission SED (λL_λ) from a `_dustsed` run (`--emergent` overlays the emergent shape). |
| `plot_dust_maps.py <run>` | Tdust and Ldust/Labs maps (Cartesian central slice or AMR leaf scatter) from `_dustsed`/`_bwdust`. |
| `plot_jlam.py <run>` | J_bol slice + the J_λ spectrum of the brightest cell, from `_jlam`. |
| `plot_allsky.py <run>` | HEALPix Mollweide of an `_allsky` map (`--lam`, `--band LO HI`, `--bol`, `--smooth FWHM`; needs `healpy`). |
| `plot_galaxy_sed.py <run>` | Panchromatic galaxy SED: stellar input (blackbody sum from the namelist) + dust emission. |
| `plot_model_compare.py` | Overlay the astrodust / DL07 / MRN / Zubko / THEMIS / G18D dust-emission SEDs of the `examples/dustemis/model_compare_*` runs. |
| `quickstart_dustemis.ipynb` | Build → run an example → plot, end-to-end. |

```python
import mocafe_io
mf  = mocafe_io.load_mocafe('out_obs.h5')
img = mf.scattered_at(a=0.5, g=0.3, tau=1.5)     # nearest scan slice
sed = mocafe_io.load_mocafe('run_dustsed.h5').dust_sed()   # dust SED + maps
```

---

## Output Formats

A directory in `par%out_file` must exist and receives the observer,
optical-depth, radiation-field, dust, and clump output files. Relative
output paths start in the launch directory. `par%file_format` is authoritative.  If `par%out_file`'s extension disagrees,
MoCafe rewrites it (and warns) so the main file and all derived files
(peel-off Stokes split, sight-line tau, images for each observer) stay in one format.

```
file_format='hdf5'  →  _obs.h5,        _obs_tau.h5,        _stokes.h5
file_format='fits'  →  _obs.fits.gz,   _obs_tau.fits.gz,   _stokes.fits.gz
```

The dust-emission modes (v2.00) add derived files with the same extension:

| Suffix | Written when | Contents |
|--------|--------------|----------|
| `_obs` | always | observer images; in SED mode `Scattered`/`Direct` become `(x,y,λ)` cubes plus the `Wavelength`/`Cext`/`Albedo`/`Hgg`/`Source_lum` tables |
| `_jlam` | `save_jlam` | `J_lambda(λ,x,y,z)`, `J_bol`, energy-conservation keywords |
| `_dustsed` | `use_dustemis` (`lucy`) | emergent + intrinsic dust SED, `DustEmis_image(x,y,λ)`, `Tdust`/`Ldust` maps |
| `_bwdust` | `dust_emission_method='bw01'` | equilibrium `Tdust` + absorbed-power maps |
| `_allsky` | `allsky` | HEALPix `(npix,λ)` all-sky surface-brightness map (RING) + `PixelDir` |

HDF5 mirrors the FITS HDU layout (each image HDU → a group named after
`EXTNAME` with a `data` dataset; FITS keywords → group attributes), in the same
section order.  Convert between them with:

```bash
python python/mocafe_io.py convert out_obs.h5 out_obs.fits.gz
```

---

## Examples

| Directory | Shows |
|-----------|-------|
| `examples/point_source/`, `uniform_source/`, `external_*/` | Cartesian grids, point/extended/external sources |
| `examples/mono_multi_source/` | Monochromatic scattering with two internal point sources (`nsource > 1`) |
| `examples/compose_int_ext/` | Internal source + external field composed in one run (`compose_mono.in`, `compose_sed.in`) |
| `examples/agtau_list/` | `(a,g)` and `tau` single-run scans (+ a notebook) |
| `examples/clump_sphere/` | Clumpy medium (uniform / profile / cone / file-loaded) + validation |
| `examples/amr_sphere/` | AMR octree sphere vs. the Cartesian reference |
| `examples/amr_tng/` | Illustris-TNG cutout → converter → MoCafe AMR |
| `examples/amr_ramses/` | RAMSES → converter → MoCafe AMR (template) |
| `examples/dustemis/` | Dust thermal emission: Lucy+SEDust, iteration, single-Teq, table, B&W, MRW |
| `examples/sed_external/` | External-field SED illumination (Planck shape + `ext_intensity`; absolute `per_um` J file) |
| `examples/sed_multi_source/` | Two point sources with luminosity derived from absolute `per_um` spectra |
| `examples/multipop/` | Two stellar populations (hot young + cool old) |
| `examples/galaxy/` | External galaxy SED (disk + bulge, edge-on/face-on) |
| `examples/milkyway/` | All-sky map from an interior observer |
| `examples/benchmarks/` | Camps 2015 SHG dust-emission benchmark + Mode 1/2 τ-sweep |

Each directory's `run.sh` shows the typical invocation
(`mpirun -np $(nproc) ../../MoCafe.x <input>.in`).

## MoCHII line images

Build MoCafe with HDF5 enabled. In `examples/mochii_line`, run `./run.sh`
and open [the executed Hβ notebook](examples/mochii_line/hbeta.ipynb).
The directory holds the MoCHII emission file `hei_high_density_emis.h5`
(MoCHII v1.00 `examples/hei_metastable`). The example uses the
48³ Cartesian high-density nebula and the hydrogen recombination block at
4862.7 Å. Its MoCHII solve is dust-free (`dust_density_law = 'none'`), and
so is the image: MoCafe writes only the unattenuated image `Direct0`. The
notebook checks the image luminosity against the emissivity integral and plots
the unattenuated intensity.

Set `mochii_emis_file` in the MoCafe namelist to image every line of the
file (see below). To image one line, also set `mochii_emis_block(i)` and
`mochii_emis_wavelength(i)`. Use vacuum Angstroms.
Supply the original distance unit and `grid_type` (`car`, `amr`, or `clump`).
MoCafe assigns the dust by the rules of the MoCHII solve. It uses the same
keys: `dust_density_law`, `relative_DGR`, `Z_global`, `Z_ref`, `f_ion_dust`, `f_pah`,
`f_ion_pah`, `xHI_init`, `amr_file`, `clump_input_file`, `taumax`, `tauhomo`
(targets at `lambda_ref`), `cext_dust`, `ion_add_dust`, `ion_dust_kext`, and
`dust_model`. Copy the values from the MoCHII input; the emission file holds
no dust information. `laursen09_live` uses the final `x_HI` and `x_HII` of the
emission file. The static laws use the start state of each original leaf.
Clump runs also need `rmax` and `rmin` of the solve. The
[User Guide](docs/MoCafe_v2.00_UserGuide.pdf) gives the formulas, the
normalization, and the optical-depth diagnostics. Use this mode for lines
optically thin to gas.

Without `mochii_emis_block` and `mochii_emis_wavelength`, MoCafe images every
line of the emission file in one run. Ly-alpha is skipped. The `Scattered` and
`Direct` images (and `Direct0` with `save_direc0`) gain a line axis, and
`LineWavelength` lists the vacuum wavelengths. Lines with similar dust cross sections share one transport. The
image of each line follows by reweighting the photons for its own cross
section, albedo, asymmetry factor, and emission map. The keys
`line_group_tau` (default 1), `line_group_smax` (default 2), and
`line_group_emin` (default 1) set the grouping. The log prints the groups
before the transport, and the User Guide gives the criteria. The example
`examples/mochii_all_lines/` images the 32 lines of a dusty MoCHII clump
model (the emission file `fcov1_dust_emis.h5` of the MoCHII v1.20 example
`clump_escape/fcov1_dust`, supplied there) for three observers (along +z, +x,
and the diagonal) and shows them in an executed notebook; `./run.sh` makes the
images.

A MoCHII model without dust (`ion_add_dust = .false.`, `dust_density_law =
'none'`, or a zero dust abundance) scatters nothing. MoCafe then writes only
the unattenuated image `Direct0`, with a line axis when all lines are imaged.

Transfer the original scalar values and paths with the standard-library helper:

```bash
python3 python/MoCHII/dust_inputs.py /path/to/original.in \
  --mochii-root /path/to/MoCHII_v1.20 \
  --run-dir /path/to/original/run > /tmp/mochii_dust_inputs.inc
```

Review the fragment and replace the corresponding assignments inside the
MoCafe `&parameters` group; set the emission selection and observer separately.
The helper reads missing values from the original checkout's `src/define.f90`,
which must match the executable used for that solve. It resolves relative
paths from `--run-dir`; when omitted, it assumes the original namelist's
directory was the launch directory. An empty original `sed_data_dir` resolves
to `SEDust/data` under `--mochii-root`, which must also be the original
executable directory. Comments, quoted paths, and repeated assignments are
supported; the last assignment wins. Unsupported scalar expressions or
missing input paths stop the transfer. The fragment writes `cext_dust` only
when the original input sets it, because an explicit `cext_dust` replaces the
table value.

Check the gas optical depth of the selected line. The example
uses Hβ because the 10833 Å helium line is optically thick in this nebula.
The archived emissivity and its separately dated sibling line list give
different Hβ luminosities. The notebook uses the emissivity integral.

For a source computed with evolving dust, open the [live-dust Hβ
notebook](examples/mochii_live/hbeta_live.ipynb). This example adapts the
MoCHII dusty-nebula sphere and its live-dust test to a 16³ grid. The
MoCHII run updates the dust with each ionization iteration. MoCafe uses
the initial neutral fraction to image the resulting recombination emission.
The notebook compares the two dust distributions and the observed direct
and scattered components.
