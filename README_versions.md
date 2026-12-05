# MoCafe v1.20 and v2.00

Both versions are Monte-Carlo radiative-transfer codes for dust, built on the
same transport core. v1.20 computes scattered light at one wavelength; v2.00
adds multi-wavelength transport and dust thermal emission.

## Common to both versions

- Dust scattering with the Henyey-Greenstein phase function or a tabulated
  Mueller matrix (Stokes polarization), forced first scattering and peel-off
  images for each observer.
- Three media: a Cartesian grid (analytic geometries or a density file), an
  adaptive octree read from a generic AMR file (RAMSES and Illustris-TNG
  converters), and a clumpy medium of non-overlapping spherical clumps in a
  sphere (random sequential placement or a table; real128-guarded ray walk).
  In the clumpy medium `taumax` is the radial depth averaged over all
  directions.
- Single-run scans: the (albedo, asymmetry) scan and the polychromatic
  optical-depth scan, separately or composed.
- Sources: one or several internal sources, an external isotropic field, or
  both in one run.
- Quasi-random (Owen-scrambled Sobol) launching, MPI parallelism with shared
  memory for read-only arrays, FITS and HDF5 input and output.

## Only in v2.00

- **Panchromatic transport.** A wavelength grid (`use_sed`, `nlambda`,
  `lambda_min`, `lambda_max`, reference wavelength `lambda_ref`); each packet
  carries a wavelength, and optical depths scale from the reference
  wavelength with the extinction of the grain model. Source spectra as a
  blackbody or a tabulated shape, or as an absolute spectrum that sets the
  luminosity; a spectrum for the external field as well.
- **Grain models.** Extinction, albedo and asymmetry from SEDust (astrodust,
  DL07, MRN, Zubko, THEMIS, Draine & Hensley G18 Model D) or from an
  extinction table.
- **Mean intensity tally.** J_lambda in every cell, leaf or clump from the
  path lengths of the packets, with the first flight tallied analytically.
- **Dust thermal emission**, two methods:
  - Lucy (1999) with SEDust: equilibrium grains, stochastically heated grains
    and PAHs, iterable for dust self-absorption; a single equilibrium
    temperature and a table option for speed.
  - Bjorkman & Wood (2001): immediate re-emission with temperature
    correction, no iteration.
  The emergent dust SED and dust images follow from rays launched from each
  cell; in the clumpy medium each clump is one dust zone and its emission is
  traced from points distributed over its volume.
- **Modified Random Walk** in optically thick cells, leaves and clumps, for
  both emission methods.
- **Galaxy models.** Several stellar populations with their own spectra;
  exponential and sech^2 disks with logarithmic spiral arms; Sersic and
  boxy or barred bulges; a sech^2 option for the vertical dust profile.
- **All-sky interior observer.** HEALPix maps of an observer inside the
  medium (the Milky-Way case), in every medium.
- **Line emission from MoCHII.** Line emissivities of a MoCHII
  photoionization model as sources, with the dust of that model.
- **Analysis tools** for SEDs, temperature and luminosity maps, J_lambda and
  all-sky maps.

## Only in v1.20

Nothing beyond the common features: v1.20 is the monochromatic
scattered-light version.
