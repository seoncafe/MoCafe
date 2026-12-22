#!/usr/bin/env python3
"""Inspect and validate the MoCafe clump examples.

  * Prints a validation table comparing the single-centered-giant-clump run
    (clump_giant) against the homogeneous-sphere reference (smooth_ref):
    a correct clump ray-tracer reproduces the smooth result to MC noise.
  * Saves a montage (clump_montage.png) of the scattered-light images for all
    available cases, and one of the three clump populations alone
    (clump_populations.pdf), with the same figure for the runs with clumps of
    half the radius and twice (clump_populations_half.pdf) or eight times
    (clump_populations_half_n8.pdf) the number.
  * Saves the original populations and those of half the radius and eight times
    the number in one figure with one color scale (clump_populations_compare.pdf).

Run after run.sh.  Usage:  python3 plot_clumps.py
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy.io import fits
from matplotlib.colors import LogNorm

CASES = [
    ("smooth_ref",     "smooth sphere (ref)"),
    ("clump_giant",    "giant clump (= ref)"),
    ("clump_basic",    r"$\rho_{\rm cl}(r) = {\rm constant}$"),
    ("clump_powerlaw", r"$\rho_{\rm cl}(r) \propto r^{-1}$"),
    ("clump_cone",     r"$\rho_{\rm cl}(r) = {\rm constant}$, bicone ($45^{\circ}$)"),
]


def load_section(stem, section):
    fn = stem + ".fits.gz"
    if not os.path.exists(fn):
        return None
    with fits.open(fn) as h:
        for hdu in h:
            if hdu.name == section and hdu.data is not None:
                return np.array(hdu.data, dtype=float)
    return None


def validate():
    a = {s: load_section("smooth_ref", s) for s in ("Scattered", "Direct", "Direct0")}
    b = {s: load_section("clump_giant", s) for s in ("Scattered", "Direct", "Direct0")}
    if a["Scattered"] is None or b["Scattered"] is None:
        print("validate: need smooth_ref and clump_giant outputs; skipping.")
        return
    print("=== Validation: centered giant clump vs homogeneous sphere ===")
    print(f"{'section':12s} {'smooth':>14s} {'giant':>14s} {'rel diff':>10s}")
    for s in ("Scattered", "Direct", "Direct0"):
        sa, sb = a[s].sum(), b[s].sum()
        rel = (sb - sa) / sa * 100 if sa != 0 else 0.0
        print(f"{s:12s} {sa:14.6e} {sb:14.6e} {rel:+9.3f}%")


def logimg(ax, img, title):
    m = img > 0
    # 99.9th percentile: a source inside a clump makes a few central pixels
    # brighter than the rest by orders of magnitude
    vmax = np.percentile(img[m], 99.9) if m.any() else 1.0
    vmin = vmax * 1e-4
    data = np.ma.masked_where(~m, img)
    cmap = plt.cm.inferno.copy()
    cmap.set_bad("white")
    ax.imshow(np.log10(np.clip(data, vmin, vmax)), origin="lower",
              cmap=cmap, interpolation="none")   # PDF keeps every pixel
    ax.set_title(title, fontsize=10)
    ax.set_xticks([]); ax.set_yticks([])


def montage(cases, filename):
    avail = [(s, t) for s, t in cases if load_section(s, "Scattered") is not None]
    if not avail:
        print("montage: no outputs found; run run.sh first.")
        return
    n = len(avail)
    fig, axes = plt.subplots(1, n, figsize=(3.0 * n, 3.2))
    if n == 1:
        axes = [axes]
    for ax, (stem, title) in zip(axes, avail):
        logimg(ax, load_section(stem, "Scattered"), title)
    fig.suptitle("Scattered light (log scale)", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(filename, dpi=120)
    print(f"montage: wrote {filename}")


def compare(tags, filename):
    """The three populations (columns) for each tag (rows), one color scale."""
    rows = [[load_section(s + tag, "Scattered") for s, _ in CASES[2:]] for tag in tags]
    if any(img is None for row in rows for img in row):
        print(f"compare: missing outputs for {filename}; skipping.")
        return
    vmax = np.percentile(np.concatenate([img[img > 0] for row in rows for img in row]), 99.9)
    norm = LogNorm(vmax * 1e-4, vmax)
    cmap = plt.cm.inferno.copy()
    cmap.set_bad("white")
    fig, axes = plt.subplots(len(tags), 3, figsize=(10.0, 3.3 * len(tags)),
                             layout="constrained", squeeze=False)
    for i, (tag, row) in enumerate(zip(tags, rows)):
        for ax, (stem, title), img in zip(axes[i], CASES[2:], row):
            h = fits.getheader(stem + tag + "_clumps.fits.gz", 1)
            im = ax.imshow(np.ma.masked_where(img <= 0, img), origin="lower",
                           norm=norm, cmap=cmap, interpolation="none")
            ax.set_title(title + "\n" + r"$R_{\rm cl} = " + f"{h['CL_RAD']:.2f}"
                         + r",\ N_{\rm cl} = " + f"{h['N_CLUMPS']}" + r"$", fontsize=10, linespacing=1.5)
            ax.set_xticks([]); ax.set_yticks([])
    fig.colorbar(im, ax=axes, shrink=0.8, extend="both",
                 label="scattered surface brightness")
    fig.savefig(filename)
    print(f"compare: wrote {filename}  (color range {norm.vmin:.3e} - {norm.vmax:.3e})")


if __name__ == "__main__":
    validate()
    montage(CASES, "clump_montage.png")
    for tag in ("", "_half", "_half_n8"):
        montage([(s + tag, t) for s, t in CASES[2:]], f"clump_populations{tag}.pdf")
    compare(("", "_half_n8"), "clump_populations_compare.pdf")
