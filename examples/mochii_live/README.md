# Hbeta imaging of a MoCHII live-dust source

This is a newly executed, compact adaptation of MoCHII v1.00's
`examples/dusty_nebula` geometry and `tests/d_dusty/d_dust_l09` live-dust
settings. The original inputs are preserved in `original/`. The original
live test saved a convergence log and line luminosities, but no leaf
emissivities; this example runs the gas calculation with emissivity output.

MoCHII includes genuine EUV dust absorption and scattering with
`dust_density_law='laursen09_live'`. `hbeta.in` now gives MoCafe the same
dust keys, so the image uses the live-law dust of the final ionization state
saved in the emission file.

**The supplied products in `results/` and the notebook predate this change.**
They were made with the earlier static Laursen assignment (initial neutral
fraction 0.001 everywhere). Rerun the example to replace them.
`results/live_emis.h5` carries the parsec 3.0856776e18 cm of MoCHII v1.00 in
`DIST_CM`; MoCafe accepts it (tolerance 1e-6 against the IAU value). The description below refers to
those supplied products.

Open [hbeta_live.ipynb](hbeta_live.ipynb) for the executed analysis. It checks
the line luminosity and image normalization, plots the full gas and dust
profiles, and displays the direct and scattered images. The two PDF figures
are also saved under `results/figures/`. Plain-text numerical summaries are
`results/summary.txt` and `results/hbeta_optical_depths.txt`.

## Repeat the example

Build MoCafe v2.00 and use a working MoCHII v1.00 installation with its
atomic and SEDust data. Initialize the runtime required by that installation.
Python needs NumPy, h5py, Matplotlib, nbformat, nbclient, and a Python 3
Jupyter kernel. From this directory:

```sh
python run_example.py --mochii-root /path/to/MoCHII_v1.00
```

The default MoCafe executable is `../../MoCafe.x`. Override it with
`--mocafe /path/to/MoCafe.x`. MoCHII uses `mpirun` with four ranks; select
its compatible launcher with `--mochii-launcher /path/to/mpirun` and its
rank count with `--ranks`. MoCafe runs directly in a single MPI process by
default. An explicit `--mocafe-launcher` is available if the installation
requires a launcher.

The script saves resolved input files, logs, simulation products, figures,
and an executed notebook in `run_results/`. It refuses to replace an
existing directory. Choose another destination with `--output new_results`.
The supplied reference products in `results/` remain available. The maximum
run times are 600 seconds for MoCHII and 180 seconds for MoCafe; the gas
iteration limit is 80. Failure stops the script and preserves its files.

`original/kext_D03.dat` is a verbatim copy of the grain table supplied with
MoCHII; its header retains the attribution and units. Both calculations use
this table, including albedo and scattering asymmetry, and the explicit
reference extinction cross section 4.868e-22 cm^2/H at 0.55 micron.
MoCHII retains Astrodust for grain heating and IR emission, so the source
setup combines D03 transport optics with Astrodust thermal properties. It
is not one fully matched optical and thermal grain model.
There are no host-specific paths in the supplied input decks. MoCHII finds
its atomic and grain-emission data relative to its executable.

## Supplied calculation

| Quantity | Value |
| --- | --- |
| Grid | 16 x 16 x 16; box from -4 to 4 pc |
| Gas sphere | Radius 3.8 pc; nH = 100 cm^-3 |
| Source | 40000 K blackbody; ionizing-band luminosity 3.177837e38 erg/s |
| Packets per gas iteration | 262144 ionizing + 65536 FUV |
| Gas temperature | Fixed at 10000 K |
| Gas composition | Hydrogen and helium; metals off |
| Initial neutral fraction | 0.001 |
| Dust parameters | Z = Z_ref = 0.0134; f_ion_dust = 0.01; relative_DGR = 1; f_pah = 0 |
| Gas convergence | 25 iterations; volume criterion with drift test, tolerance 0.005 |
| Hbeta wavelength | 4862.7 Angstrom, hydrogen recombination block |
| Hbeta luminosity | 4.55838417e36 erg/s |
| Observer | +z direction, distance 1000 pc |
| Image packets | 262144, scrambled Sobol |
| Unattenuated flux / L/(4 pi D^2) | 1.00000172 |
| Direct / unattenuated flux | 0.99369433 |
| Scattered / observed flux | 0.41845% |

The final consistency solve changes the volume-averaged hydrogen fraction
by 8.93e-4. The maximum hydrogen-balance residual is about 2.0e-10.
These are measured convergence diagnostics, not spatial-resolution or
cell-by-cell acceptance tests.

The gas calculation uses on-the-spot recombination radiation and retains
the historical live test's gas-physics choices, explicitly listed in
`mochii_live.in`. It computes dust IR emission but does not transport that
radiation back onto the grains. The fixed gas temperature excludes a
self-consistent thermal response. No velocity field is modeled.

The static dust abundance used in the image is 0.01099 times nH. In
contrast, the final live-law abundance reconstructed from the saved gas
fractions ranges from 0.0100124 to 0.997150 times nH. The notebook plots
this difference explicitly. The notebook also directly integrates Hbeta optical depth through the
reconstructed final live distribution and the static distribution along
the same six rays, starting at the same luminosity-weighted emission center:

| Ray | Static optical depth | Reconstructed final live optical depth |
| --- | --- | --- |
| -x | 0.00774563449 | 0.164774245 |
| +x | 0.00774567831 | 0.165004989 |
| -y | 0.00774563506 | 0.164733465 |
| +y | 0.00774567775 | 0.164827748 |
| -z | 0.00774553842 | 0.165245753 |
| +z | 0.00774577439 | 0.165390000 |

The live/static ratio is 21.27--21.35. These are direct ray calculations,
not a second transfer calculation or a prediction of a live-dust Hbeta image.
The live columns are reconstructed from saved gas fractions; no final dust
opacity field was saved. The largest static 912 Angstrom optical depth to
the ionized-region edge is 0.02373. They sample six rays rather than every
possible path. The original gas solve already included its own live dust.

The source log's preliminary `tau_homo (dust): 4.000` belongs to a
vestigial observer box created inside MoCHII `grid_mod_amr`. The subsequent
`AMR derived` pole and volume-average values, about 0.00660327 at 0.55
micron, describe its physical initial dust. Neither input sets an
optical-depth target. The notebook explains the distinction.

Line transport includes dust only: no gas absorption, resonance scattering,
Doppler shifts, or gas response to the new static dust assignment. This
small fixed-temperature example demonstrates the data transfer and imaging;
it is not a precision nebular model.
