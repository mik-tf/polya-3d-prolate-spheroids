#!/usr/bin/env python3
"""Regenerate the four figures of the article and its companion introduction.

The two data figures (fig1_regimes, fig2_margins) and the regime figure of the
introduction (fig2_seven_regimes) are drawn directly from the certificate files
in results/. The schematic fig1_2d_vs_3d carries no data.

Usage:
    python3 code/make_figures.py                 # public repository layout
    python3 code/make_figures.py --paper-dir DIR # write into DIR/figures and DIR/intro/figures
"""
import argparse
import json
from fractions import Fraction
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Ellipse, Circle, PathPatch, FancyArrowPatch  # noqa: E402
from matplotlib.path import Path as MPath  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = ROOT / "results"

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Latin Modern Roman", "CMU Serif", "DejaVu Serif"],
    "mathtext.fontset": "cm",
    "font.size": 8,
    "axes.titlesize": 8,
    "axes.labelsize": 8,
    "legend.fontsize": 7,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
})

RED = "#d62728"
GREEN = "#2ca02c"


def load(name):
    return json.loads((RESULTS_DIR / name).read_text())


def frac(s):
    return float(Fraction(s))


def step_xy(strips, lo, hi, val):
    xs, ys = [], []
    for s in strips:
        xs += [lo(s), hi(s)]
        ys += [val(s), val(s)]
    return xs, ys


def effective_ceiling(strips):
    """Per-strip compact-grid ceiling: the archived lam_max extended by the delta band lam_hi."""
    delta = load("polya_3d_prolate_compact_grid_delta.json")["bands"]
    hi = {b["strip"]: b["lam_hi"] for b in delta}
    return [max(s["lam_max"], hi.get(i, 0.0)) for i, s in enumerate(strips)]


def regimes_axes(ax, title):
    cg = load("polya_3d_prolate_compact_grid_cert.json")
    hf = load("polya_3d_prolate_hf_iv_cert.json")
    ep = load("polya_3d_prolate_endpoints_iv_cert.json")
    fk = ep["small_e_3d_ball"]["faber_krahn_lb"]
    rho_thin = ep["thin_needle_cylinder_stack"]["rho_thin"]
    rho_ball = ep["small_e_3d_ball"]["rho_min"]
    hf1 = hf["hf1_bulk_continuum"]
    lam_tail = hf1["lam_tail"]
    top = 1e7

    ceil = effective_ceiling(cg["strips"])
    cx, cy = step_xy(list(zip(cg["strips"], ceil)), lambda t: frac(t[0]["rho_lo_frac"]),
                     lambda t: frac(t[0]["rho_hi_frac"]), lambda t: t[1])
    hx, hy = step_xy(hf1["strips"], lambda s: frac(s["rho_lo_frac"]), lambda s: frac(s["rho_hi_frac"]),
                     lambda s: s["lam_start"])

    ax.axhspan(1.0, fk, color="#dddddd", lw=0)
    ax.fill_between(cx, fk, cy, color="#c7e9c0", lw=0)
    ax.fill_between(hx, hy, lam_tail, color="#fdd0a2", lw=0, alpha=0.9)
    ax.axhspan(lam_tail, top, xmin=rho_thin, xmax=1.0, color="#dadaeb", lw=0)
    ax.axvspan(0.0, rho_thin, color="#9ecae1", lw=0)
    ax.axvspan(rho_ball, 1.0, color="#fdae6b", lw=0)
    ax.plot(hx, hy, color=RED, lw=0.9)
    ax.plot(cx, cy, color=GREEN, lw=0.9)
    ax.axhline(lam_tail, color="#3f3fbf", lw=0.8)
    ax.axvline(rho_thin, color="k", lw=0.5)
    ax.axvline(rho_ball, color="k", lw=0.5)

    ax.set_yscale("log")
    ax.set_xlim(0, 1)
    ax.set_ylim(1.0, top)
    ax.set_xlabel(r"$\rho=\sqrt{1-e^2}$")
    ax.set_ylabel(r"$\lambda$ (log scale)")
    ax.set_title(title)
    ax.text(0.5, 3.0, "1  Faber-Krahn floor", ha="center", va="center")
    ax.annotate("2  ball transfer", xy=(0.99, 2.0e3), xytext=(0.74, 4.0e3), fontsize=7,
                arrowprops=dict(arrowstyle="->", lw=0.6))
    ax.annotate("3  needle stack", xy=(0.01, 2.0e3), xytext=(0.06, 2.3e3), fontsize=7,
                arrowprops=dict(arrowstyle="->", lw=0.6))
    ax.annotate("4  HF3", xy=(0.01, 3.0e5), xytext=(0.06, 3.5e5), fontsize=7,
                arrowprops=dict(arrowstyle="->", lw=0.6))
    ax.text(0.3, 1.5e2, "5  compact grid", ha="center", va="center")
    ax.text(0.5, 3.0e4, "6  HF1", ha="center", va="center")
    ax.text(0.5, 2.0e6, "7  HF2", ha="center", va="center")


def fig_regimes(path, title, size):
    fig, ax = plt.subplots(figsize=size)
    regimes_axes(ax, title)
    fig.tight_layout()
    fig.savefig(path, metadata={"CreationDate": None})
    plt.close(fig)


def fig_margins(path):
    cg = load("polya_3d_prolate_compact_grid_cert.json")
    hf = load("polya_3d_prolate_hf_iv_cert.json")
    tv = load("polya_3d_prolate_tv_cert.json")
    ep = load("polya_3d_prolate_endpoints_iv_cert.json")
    ball_ceil = ep["small_e_3d_ball"]["lam_pro_ceil_lb"]

    fig, axs = plt.subplots(3, 1, figsize=(4.6, 5.2), sharex=True)
    ax = axs[0]
    hx, hy = step_xy(hf["hf1_bulk_continuum"]["strips"], lambda s: frac(s["rho_lo_frac"]),
                     lambda s: frac(s["rho_hi_frac"]), lambda s: s["lam_start"])
    ceil = effective_ceiling(cg["strips"])
    cx, cy = step_xy(list(zip(cg["strips"], ceil)), lambda t: frac(t[0]["rho_lo_frac"]),
                     lambda t: frac(t[0]["rho_hi_frac"]), lambda t: t[1])
    ax.plot(hx, hy, color=RED, lw=0.9, label=r"HF1 start $\lambda_{\rm start}$")
    ax.plot(cx, cy, color=GREEN, lw=0.9, label="compact grid ceiling (with delta bands)")
    rb = ep["small_e_3d_ball"]["rho_min"]
    ax.plot([rb, 1.0], [ball_ceil, ball_ceil], color="#1f77b4", lw=2.4, solid_capstyle="butt",
            label="ball transfer ceiling %d (rho from %.2f)" % (int(ball_ceil), rb))
    ax.annotate("ball transfer", xy=(0.99, ball_ceil), xytext=(0.74, 3900), fontsize=6,
                arrowprops=dict(arrowstyle="->", lw=0.6, color="#1f77b4"))
    ax.set_ylabel(r"$\lambda$")
    ax.set_title("Compact grid ceiling (delta bands included) against HF1 start")
    ax.set_ylim(3500, 1.3 * max(max(hy), max(cy)))
    ax.legend(loc="upper center", frameon=True, fontsize=6)

    ax = axs[1]
    st = hf["hf2_large_R_tail"]["strips"]
    lo = [frac(s["rho_lo_frac"]) for s in st]
    w = [frac(s["rho_hi_frac"]) - frac(s["rho_lo_frac"]) for s in st]
    v = [s["min_net_over_R2_lb"] for s in st]
    m = hf["hf2_large_R_tail"]["min_net_over_R2_lb"]
    ax.bar(lo, v, width=w, align="edge", color="#9e9ac8", edgecolor="#54278f", lw=0.6)
    ax.axhline(m, color="k", ls=":", lw=0.8)
    ax.annotate("minimum %.5f" % m, xy=(0.55, m), xytext=(0.55, 0.22), ha="center", fontsize=7,
                arrowprops=dict(arrowstyle="->", lw=0.7))
    ax.set_ylabel(r"HF2 smallest net margin$/R^2$")

    ax = axs[2]
    st = tv["hf_strips"]
    lo = [frac(s["rho_lo"]) for s in st]
    w = [frac(s["rho_hi"]) - frac(s["rho_lo"]) for s in st]
    v = [s["I_ub"] for s in st]
    ax.bar(lo, v, width=w, align="edge", color="#fdae6b", edgecolor="#d94801", lw=0.6)
    ax.set_ylabel(r"TV bound $I_{\rm ub}$")
    ax.set_xlabel(r"$\rho$")
    ax.set_xlim(0, 1)
    fig.tight_layout()
    fig.savefig(path, metadata={"CreationDate": None})
    plt.close(fig)


def fig_2d_vs_3d(path):
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.8))
    blue_e, blue_f = "#1f5f9f", "#e6eff8"
    red_e, red_f = "#b2182b", "#fbe9e9"

    ax = axs[0]
    verts = [(0.10, 0.50), (0.05, 0.75), (0.25, 0.80), (0.35, 0.92), (0.45, 0.80), (0.48, 0.65),
             (0.42, 0.45), (0.40, 0.30), (0.25, 0.25), (0.15, 0.30), (0.08, 0.38), (0.10, 0.50)]
    codes = [MPath.MOVETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4,
             MPath.CURVE4, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4, MPath.LINETO, MPath.CLOSEPOLY]
    ax.add_patch(PathPatch(MPath(verts, codes), fc=blue_f, ec=blue_e, lw=1.2))
    ax.add_patch(Circle((0.80, 0.55), 0.17, fc=blue_f, ec=blue_e, lw=1.2))
    ax.add_patch(FancyArrowPatch((0.62, 0.55), (0.50, 0.55), arrowstyle="-|>", mutation_scale=11,
                                 color=blue_e, lw=1.2))
    ax.text(0.565, 0.43, "conformal\nmap", ha="center", va="top", fontsize=8)
    ax.text(0.5, 1.02, "Plane (Riemann mapping)", ha="center", fontsize=10)
    ax.text(0.5, 0.02, "2D: the disk maps onto every simply\nconnected domain", ha="center", fontsize=8.5)

    ax = axs[1]
    ax.add_patch(Ellipse((0.22, 0.55), 0.17, 0.48, fc=red_f, ec=red_e, lw=1.2))
    ax.add_patch(Ellipse((0.22, 0.55), 0.17, 0.06, fill=False, ec=red_e, lw=0.6, ls="--"))
    ax.add_patch(Circle((0.80, 0.55), 0.17, fc=red_f, ec=red_e, lw=1.2))
    ax.add_patch(Ellipse((0.80, 0.55), 0.34, 0.07, fill=False, ec=red_e, lw=0.6, ls="--"))
    ax.add_patch(FancyArrowPatch((0.62, 0.55), (0.36, 0.55), arrowstyle="-|>", mutation_scale=11,
                                 color="#555555", lw=1.2))
    ax.plot([0.45, 0.53], [0.45, 0.65], color="#d62728", lw=2.0)
    ax.plot([0.45, 0.53], [0.65, 0.45], color="#d62728", lw=2.0)
    ax.text(0.56, 0.78, "no conformal map", ha="center", va="bottom", fontsize=8.5)
    ax.text(0.5, 1.02, "Space (Liouville rigidity)", ha="center", fontsize=10)
    ax.text(0.5, 0.02, "3D: Liouville restricts conformal maps\nto Möbius maps (balls to balls)",
            ha="center", fontsize=8.5)

    for ax in axs:
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1.1)
        ax.set_aspect("equal")
        ax.axis("off")
    fig.tight_layout()
    fig.savefig(path, metadata={"CreationDate": None})
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--paper-dir", type=Path, default=ROOT,
                    help="directory holding figures/ and intro/figures/ (default: repository root)")
    args = ap.parse_args()
    fig_dir = args.paper_dir / "figures"
    intro_dir = args.paper_dir / "intro" / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    intro_dir.mkdir(parents=True, exist_ok=True)
    fig_regimes(fig_dir / "fig1_regimes.pdf", r"Seven regimes covering the $(\rho,\lambda)$ quarter plane",
                (4.6, 3.3))
    fig_margins(fig_dir / "fig2_margins.pdf")
    fig_2d_vs_3d(intro_dir / "fig1_2d_vs_3d.pdf")
    fig_regimes(intro_dir / "fig2_seven_regimes.pdf",
                r"Who closes which part of the $(\rho,\lambda)$ plane", (4.6, 3.3))
    print("wrote 4 figures to", fig_dir, "and", intro_dir)


if __name__ == "__main__":
    main()
