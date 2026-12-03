#!/usr/bin/env python
"""Plot the Gibbs-sweep results in results/.

Writes to the results folder:
- probes_vs_length.png: probes per gene vs constitutive length, one panel per window.
  Genes with 50 <= blood CPM <= 2000 are highlighted; each panel gives the number of
  genes with more than 150 probes.
- probes_gt150_<window>.png: zoom on the genes with more than 150 probes, every gene named.
- genes_gt150_probes.csv: those genes, with their probe count in each window.
- probes_per_gene_density.png: density of probes per gene, all windows in one plot.

    ~/miniforge3/envs/probedesign/bin/python docs/plans/full_genome_test/plot_results.py [results_dir]
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

RESULTS = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent / "results"
CPM_LO, CPM_HI = 50, 2000
GREY, HIGHLIGHT = "#b5b5b5", "#f47230"
MANY = 150  # genes with more than this many probes are counted and named
# Ordinal blue ramp: lighter = less negative window
WINDOW_COLOURS = ["#0e3d7e", "#1b64be", "#519ced", "#9dc8f7"]
TEXT = "#333333"

plt.rcParams.update({
    "font.size": 10, "axes.edgecolor": "#999999", "axes.labelcolor": TEXT,
    "xtick.color": TEXT, "ytick.color": TEXT, "axes.spines.top": False,
    "axes.spines.right": False, "grid.color": "#e6e6e6", "grid.linewidth": 0.6,
})


def label(rng: str) -> str:
    lo, hi = rng.split("_")
    return f"ΔG {lo} to {hi}"


s = pd.read_csv(RESULTS / "summary.csv", keep_default_na=False, dtype={"blood_marker": str})
s["blood_cpm"] = pd.to_numeric(s["blood_cpm"], errors="coerce")
cols = sorted((c for c in s if c.startswith("n_probes_-")),
              key=lambda c: tuple(map(float, c[len("n_probes_"):].split("_"))))
ranges = [c[len("n_probes_"):] for c in cols]
hi_mask = s["blood_cpm"].between(CPM_LO, CPM_HI)
L = s["constitutive_length"]

# --- Scatter: probes vs constitutive length --------------------------------
fig, axes = plt.subplots(2, 2, figsize=(11, 9), sharex=True, sharey=True)
xfit = np.logspace(np.log10(L.min()), np.log10(L.max()), 200)
for ax, col, rng in zip(axes.flat, cols, ranges):
    y = s[col]
    ax.scatter(L[~hi_mask], y[~hi_mask], s=6, c=GREY, alpha=0.5, lw=0, rasterized=True,
               label=f"other genes (n={int((~hi_mask).sum()):,})")
    ax.scatter(L[hi_mask], y[hi_mask], s=9, c=HIGHLIGHT, alpha=0.8, lw=0, rasterized=True,
               label=f"{CPM_LO} ≤ blood CPM ≤ {CPM_HI} (n={int(hi_mask.sum()):,})")
    ax.plot(xfit, xfit // 23 + 1, color=TEXT, lw=1, ls="--", label="max that fit (L // 23 + 1)")
    for h in (24, 48):
        ax.axhline(h, color="#999999", lw=0.8, ls=":")
    n_many = int((y > MANY).sum())
    ax.axhline(MANY, color=TEXT, lw=0.8, ls="-.")
    ax.text(0.02, 0.62, f"{n_many:,} genes > {MANY} probes\n"
            f"({int((y[hi_mask] > MANY).sum())} highlighted)",
            transform=ax.transAxes, fontsize=9, color=TEXT, va="bottom")
    ax.set_xscale("log")
    ax.set_yscale("symlog", linthresh=1)
    ax.grid(True, which="major")
    sub = s.loc[hi_mask, col]
    ax.set_title(f"{label(rng)} kcal/mol   ·   {int(y.sum()):,} probes; "
                 f"highlighted ≥48: {(sub >= 48).mean():.0%}", fontsize=10, color=TEXT, loc="left")
for ax in axes[1]:
    ax.set_xlabel("Constitutive length (nt)")
for ax in axes[:, 0]:
    ax.set_ylabel("Probes per gene")
axes[0, 0].legend(loc="upper left", fontsize=8, frameon=False, markerscale=2)
fig.suptitle(f"Dmel smFISH probes per gene vs constitutive length (dotted: 24 and 48 probes; dash-dot: {MANY})",
             color=TEXT, x=0.01, ha="left")
fig.tight_layout()
fig.savefig(RESULTS / "probes_vs_length.png", dpi=200)
plt.close(fig)

# --- Zoom: genes with more than MANY probes, all named ---------------------
def place_labels(ax, xs, ys, names, fontsize=5.5):
    """Greedy label placement: try offsets on growing rings around each point and take the
    first spot that overlaps no placed label and no point; draw a leader line if moved."""
    fig = ax.figure
    fig.canvas.draw()
    to_px = ax.transData.transform
    pts = to_px(np.column_stack([xs, ys]))
    bbox = ax.get_window_extent()
    px_per_pt = fig.dpi / 72
    h = fontsize * 1.25 * px_per_pt
    placed: list[tuple[float, float, float, float]] = []
    r_pt = 3 * px_per_pt  # point radius to keep clear

    def clear(b):
        x0, y0, x1, y1 = b
        if x0 < bbox.x0 or x1 > bbox.x1 or y0 < bbox.y0 or y1 > bbox.y1:
            return False
        if any(x0 < q[2] and q[0] < x1 and y0 < q[3] and q[1] < y1 for q in placed):
            return False
        inside = ((pts[:, 0] > x0 - r_pt) & (pts[:, 0] < x1 + r_pt)
                  & (pts[:, 1] > y0 - r_pt) & (pts[:, 1] < y1 + r_pt))
        return not inside.any()

    missed: list[str] = []
    order = np.argsort(-pts[:, 1])
    for i in order:
        w = 0.58 * fontsize * len(names[i]) * px_per_pt
        px, py = pts[i]
        spot = None
        for r in np.arange(4, 400, 4) * px_per_pt:
            for a in np.linspace(0, 2 * np.pi, 24, endpoint=False):
                cx, cy = px + r * np.cos(a), py + r * np.sin(a)
                x0 = cx if np.cos(a) >= 0 else cx - w  # grow away from the point
                b = (x0, cy - h / 2, x0 + w, cy + h / 2)
                if clear(b):
                    spot = b
                    break
            if spot:
                break
        if spot is None:
            missed.append(names[i])
            continue
        placed.append(spot)
        lx, ly = ax.transData.inverted().transform(((spot[0] + spot[2]) / 2, (spot[1] + spot[3]) / 2))
        far = np.hypot((spot[0] + spot[2]) / 2 - px, (spot[1] + spot[3]) / 2 - py) > w / 2 + 8 * px_per_pt
        ax.annotate(names[i], (xs[i], ys[i]), (lx, ly), fontsize=fontsize, color=TEXT,
                    ha="center", va="center",
                    arrowprops=dict(arrowstyle="-", color="#999999", lw=0.4) if far else None)
    return missed


many_any = (s[cols] > MANY).any(axis=1)
(s.loc[many_any, ["gene_id", "gene_name", "constitutive_length", "blood_cpm", "blood_marker", *cols]]
   .sort_values(cols[0], ascending=False)
   .to_csv(RESULTS / f"genes_gt{MANY}_probes.csv", index=False))
for col, rng in zip(cols, ranges):
    d = s[s[col] > MANY].reset_index(drop=True)
    hm = d["blood_cpm"].between(CPM_LO, CPM_HI).to_numpy()
    fig, ax = plt.subplots(figsize=(18, 12))
    ax.scatter(d.loc[~hm, "constitutive_length"], d.loc[~hm, col], s=14, c=GREY, lw=0, zorder=3,
               label=f"other genes (n={int((~hm).sum())})")
    ax.scatter(d.loc[hm, "constitutive_length"], d.loc[hm, col], s=18, c=HIGHLIGHT, lw=0, zorder=3,
               label=f"{CPM_LO} ≤ blood CPM ≤ {CPM_HI} (n={int(hm.sum())})")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(d["constitutive_length"].min() / 1.15, d["constitutive_length"].max() * 1.15)
    ax.set_ylim(MANY / 1.08, d[col].max() * 1.15)
    ax.grid(True, which="major")
    ax.set_xlabel("Constitutive length (nt)")
    ax.set_ylabel("Probes per gene")
    ax.set_title(f"{label(rng)} kcal/mol: {len(d)} genes with > {MANY} probes", color=TEXT, loc="left")
    ax.legend(loc="upper left", frameon=False, fontsize=9, markerscale=1.5)
    missed = place_labels(ax, d["constitutive_length"].to_numpy(float), d[col].to_numpy(float),
                 d["gene_name"].tolist())
    if missed:
        print(f"{rng}: no room to label {len(missed)} genes: {', '.join(missed)}")
    fig.tight_layout()
    fig.savefig(RESULTS / f"probes_gt{MANY}_{rng}.png", dpi=200)
    plt.close(fig)

# --- Density: probes per gene, all windows ---------------------------------
def kde(x: np.ndarray, grid: np.ndarray) -> np.ndarray:
    bw = 1.06 * x.std() * len(x) ** -0.2  # Silverman
    z = (grid[:, None] - x[None, :]) / bw
    return np.exp(-0.5 * z ** 2).sum(1) / (len(x) * bw * np.sqrt(2 * np.pi))


fig, ax = plt.subplots(figsize=(8, 5))
grid = np.linspace(0, np.log10(s[cols].to_numpy().max() + 1) + 0.1, 400)
for col, rng, colour in zip(cols, ranges, WINDOW_COLOURS):
    x = np.log10(s[col].to_numpy() + 1)
    ax.plot(10 ** grid - 1, kde(x, grid), color=colour, lw=2,
            label=f"{label(rng)}  (median {int(s[col].median())})")
for h in (24, 48):
    ax.axvline(h, color="#999999", lw=0.8, ls=":")
ax.set_xscale("symlog", linthresh=1)
ax.set_xlim(0, 10 ** grid[-1])
ax.set_ylim(bottom=0)
ax.grid(True, axis="x")
ax.set_xlabel("Probes per gene")
ax.set_ylabel("Density (per log10 unit of probes + 1)")
ax.set_title(f"Probes per gene, all {len(s):,} Dmel genes (dotted: 24 and 48 probes)",
             color=TEXT, loc="left")
ax.legend(frameon=False, fontsize=9, title="Gibbs window (kcal/mol)", title_fontsize=9)
fig.tight_layout()
fig.savefig(RESULTS / "probes_per_gene_density.png", dpi=200)
plt.close(fig)
print("wrote plots and", f"genes_gt{MANY}_probes.csv", "to", RESULTS)
