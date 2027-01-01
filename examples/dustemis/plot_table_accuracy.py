#!/usr/bin/env python3
"""Compare par%dust_fast_table with the exact stochastic solve.

Overlays lambda*L_lambda of the dust emission of one model (point source,
tau_V = 5 to the edge of a uniform sphere, astrodust) computed in three ways,
and plots the deviation of the table below:

    exact17         every cell solved (no table, the default)
    dustemis_table  par%dust_fast_table = .true.
    steq17          par%dust_single_teq = .true.

Only dustemis_table.in is kept; the other two inputs follow from it:

    sed -e 's/dust_fast_table = .true./dust_fast_table = .false./' \\
        -e 's/dustemis_table.h5/exact17.h5/' dustemis_table.in > exact17.in
    sed -e 's/dust_fast_table = .true./dust_single_teq = .true./' \\
        -e 's/dustemis_table.h5/steq17.h5/'  dustemis_table.in > steq17.in
    for f in exact17 dustemis_table steq17; do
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


def load_sed(run):
    """Return (lambda [um], lambda*L_lambda [erg/s]) from a _dustsed file."""
    with h5py.File(os.path.join(HERE, f"{run}_dustsed.h5"), "r") as f:
        lam = f["/Wavelength/data"][:]         # bin centers [um]
        dlam = f["/Dwavelength/data"][:]       # bin widths [um]
        sed = f["/SED_intrinsic/data"][:]      # erg/s in each bin
    return lam, lam * sed / dlam


# -----------------------------------------------------------------------------
lam, exact = load_sed("exact17")
_, table = load_sed("dustemis_table")
_, single = load_sed("steq17")
deviation = 100.0 * (table / exact - 1.0)

fig, (ax, ax2) = plt.subplots(2, 1, figsize=(6.2, 5.6), sharex=True,
                              gridspec_kw={"height_ratios": [3, 1], "hspace": 0.06})

ax.plot(lam, exact, color="black", lw=2.2, label="exact stochastic solve")
ax.plot(lam, table, color="#d62728", lw=1.3, label=r"fast table (\texttt{dust\_fast\_table})")
ax.plot(lam, single, color="#1f77b4", lw=1.3, ls="--",
        label=r"single $T_{\rm eq}$ (\texttt{dust\_single\_teq})")
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(1.0, 2.0e3)
in_range = lam >= 1.0
ax.set_ylim(0.5 * exact[in_range].min(), 2.0 * max(exact.max(), single.max()))
ax.set_ylabel(r"$\lambda L_\lambda\ [\mathrm{erg\,s^{-1}}]$")
ax.legend(frameon=False, loc="lower right")
ax.grid(True, which="both", ls=":", lw=0.4, alpha=0.5)

ax2.axhline(0.0, color="black", lw=0.8)
ax2.plot(lam, deviation, color="#d62728", lw=1.3)
ax2.set_ylim(-20.0, 20.0)
ax2.set_xlabel(r"$\lambda\ [\mu\mathrm{m}]$")
ax2.set_ylabel(r"table$-$exact [\%]")
ax2.grid(True, which="both", ls=":", lw=0.4, alpha=0.5)

out = os.path.join(HERE, "table_accuracy.pdf")
fig.savefig(out, bbox_inches="tight")
print("wrote", out)

# -----------------------------------------------------------------------------
# the numbers quoted in the documents
print(f"total luminosity, table/exact - 1 = "
      f"{(table / lam * np.gradient(lam)).sum() / (exact / lam * np.gradient(lam)).sum() - 1:+.1e}")
for lo, hi in ((1, 2000), (3, 20), (20, 60), (60, 200), (200, 1000), (1000, 2000)):
    sel = (lam > lo) & (lam < hi)
    dev = deviation[sel]
    k = np.argmax(np.abs(dev))
    print(f"{lo:5d}-{hi:<5d} um: median |deviation| {np.median(np.abs(dev)):5.2f}%, "
          f"largest {dev[k]:+6.2f}% at {lam[sel][k]:.0f} um")
