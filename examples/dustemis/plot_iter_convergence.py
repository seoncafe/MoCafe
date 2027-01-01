#!/usr/bin/env python3
"""Dust self-absorption iteration (par%dust_niter) in an optically thick sphere.

Overlays the dust emission of iter_thick_n1.in (one pass: the reabsorbed
infrared is lost) and iter_thick_n12.in (iterated to par%dust_tol), tau_V = 100
to the edge, and gives for each the fraction of the absorbed starlight that
leaves the sphere as dust emission, 4 pi d^2 F / L_abs, with the flux F at
observer 1 and the starlight L_abs absorbed in the first pass.

    for f in iter_thick_n1 iter_thick_n12; do
        mpirun -np 8 ../../MoCafe.x $f.in
    done

then run this script.
"""
import os

import h5py
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))


def load(run):
    """Return lambda [um], lambda*L_lambda [erg/s], absorbed and escaping L [erg/s]."""
    with h5py.File(os.path.join(HERE, f"{run}.h5"), "r") as f:
        attrs = f["Scattered"].attrs
        distance = float(attrs["DISTANCE"][0]) * float(attrs["DIST_CM"][0])   # [cm]
    with h5py.File(os.path.join(HERE, f"{run}_dustsed.h5"), "r") as f:
        lam = f["/Wavelength/data"][:]                   # bin centers [um]
        dlam = f["/Dwavelength/data"][:]                 # bin widths [um]
        sed = f["/SED_intrinsic/data"][:]                # erg/s in each bin
        flux = np.atleast_2d(f["/SED_emergent/data"][:])[0].sum()   # [erg/s/cm^2]
    escaped = 4.0 * np.pi * distance**2 * flux
    return lam, lam * sed / dlam, sed.sum(), escaped


# -----------------------------------------------------------------------------
lam, one_pass, absorbed, escaped_one = load("iter_thick_n1")
_, converged, emitted, escaped_all = load("iter_thick_n12")
frac_one = 100.0 * escaped_one / absorbed
frac_all = 100.0 * escaped_all / absorbed

fig, ax = plt.subplots(figsize=(7.0, 4.6))
ax.plot(lam, one_pass, color="#1f77b4", lw=1.8,
        label=rf"$n_{{\rm iter}}=1$: escapes {frac_one:.0f}\% (energy lost)")
ax.plot(lam, converged, color="#d62728", lw=1.8,
        label=rf"converged: escapes {frac_all:.1f}\% (conserved)")
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(1.0, 2.0e3)
ymax = 1.5 * converged.max()
ax.set_ylim(1.0e-3 * ymax, ymax)
ax.set_xlabel(r"$\lambda\ [\mu\mathrm{m}]$")
ax.set_ylabel(r"$\lambda L_\lambda$ (intrinsic) $[\mathrm{erg\,s^{-1}}]$")
ax.set_title(r"Dust self-absorption iteration at $\tau_V=100$")
ax.legend(frameon=False, loc="lower center")
ax.grid(True, which="both", ls=":", lw=0.4, alpha=0.5)

out = os.path.join(HERE, "iter_convergence.pdf")
fig.savefig(out, bbox_inches="tight")
print("wrote", out)
print(f"absorbed starlight {absorbed:.3e} erg/s, converged emission {emitted:.3e} erg/s")
print(f"escaping fraction: one pass {frac_one:.1f}%, converged {frac_all:.2f}%")
