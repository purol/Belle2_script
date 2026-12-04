"""BR-only Z' comparison for thesis Sec. 12.1.2.

Adapted from C:/Users/purol/OneDrive/Desktop/YU_lab/thesis_2.py.
The original file is not modified. All parameters are real and g'_V^nu=1.
No efficiency, q^2-shape, or polarization corrections are applied.
The three regions are individual comparisons, not a combined confidence region.

Inputs:
  Xs: thesis Eq. (11.18), 3.27e-4 at 90% CL (original code: rounded 3.3e-4).
  K+: Belle II, https://arxiv.org/abs/2311.14647, (2.3 +/- 0.7)e-5.
  K*0: Belle, https://arxiv.org/abs/1702.03224, 1.8e-5 at 90% CL.
  SM rates: central values adopted in the thesis.
  K/K* relations and kappa_eta: https://arxiv.org/abs/1409.4557, Eq. (20).

Run: python thesis_2_Ushiroda.py --output-dir PATH
Requires numpy and matplotlib. Writes PNG, vector PDF, and an input JSON.
The fixed canvas width matches 0.6 * 15.92 cm in body.tex; do not tight-crop
the export, since that would change the font sizes after LaTeX scaling.
"""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np


BR_XS_UL = 3.27e-4
BR_XS_SM = 2.9e-5
BR_K_SM = 5.044e-6
BR_KSTAR_SM = 9.19e-6
BR_K_MEASURED = 2.3e-5
BR_K_SIGMA = 0.7e-5
BR_KSTAR_UL = 1.8e-5
C_L_SM = -6.38
G_V_NU = 1.0
KAPPA_ETA = 1.34
XS_INTERFERENCE = 0.09
N_GRID = 1201
BLUE, ORANGE, GREEN = "#2468A2", "#C86623", "#218A65"
FIGURE_WIDTH_CM = 0.6 * 15.92


def branching_ratios(zl, zr):
    """Return BR(Xs nu nu), BR(K+ nu nu), BR(K*0 nu nu)."""
    cl = C_L_SM - 0.5 * G_V_NU * np.asarray(zl)
    cr = -0.5 * G_V_NU * np.asarray(zr)
    norm = abs(C_L_SM) ** 2
    diagonal, interference = cl**2 + cr**2, cl * cr
    return (
        BR_XS_SM * (diagonal - XS_INTERFERENCE * interference) / norm,
        BR_K_SM * (cl + cr) ** 2 / norm,
        BR_KSTAR_SM * (diagonal - KAPPA_ETA * interference) / norm,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path,
                        default=Path(__file__).resolve().parent / "ushiroda_figures")
    parser.add_argument("--xs-ul", type=float, default=BR_XS_UL)
    args = parser.parse_args()
    if not np.isfinite(args.xs_ul) or args.xs_ul <= 0:
        parser.error("--xs-ul must be finite and positive")
    args.output_dir.mkdir(parents=True, exist_ok=True)

    plt.rcParams.update({
        "font.size": 8.2, "axes.labelsize": 12, "axes.linewidth": 0.9,
        "xtick.labelsize": 8.2, "ytick.labelsize": 8.2,
        "mathtext.fontset": "dejavusans", "pdf.fonttype": 42,
    })
    grid = np.linspace(-60, 60, N_GRID)
    zl, zr = np.meshgrid(grid, grid)
    br_xs, br_k, br_kstar = branching_ratios(zl, zr)
    k_band = [BR_K_MEASURED - BR_K_SIGMA, BR_K_MEASURED + BR_K_SIGMA]

    width_inches = FIGURE_WIDTH_CM / 2.54
    fig = plt.figure(figsize=(width_inches, width_inches))
    ax = fig.add_axes([0.18, 0.16, 0.77, 0.77])
    ax.contourf(zl, zr, br_xs, levels=[0, args.xs_ul], colors=[BLUE], alpha=0.14)
    ax.contourf(zl, zr, br_kstar, levels=[0, BR_KSTAR_UL], colors=[ORANGE], alpha=0.17)
    ax.contourf(zl, zr, br_k, levels=k_band, colors=[GREEN], alpha=0.20)
    ax.contour(zl, zr, br_xs, levels=[args.xs_ul], colors=[BLUE], linewidths=1.2)
    ax.contour(zl, zr, br_kstar, levels=[BR_KSTAR_UL], colors=[ORANGE], linewidths=1.2)
    ax.contour(zl, zr, br_k, levels=k_band, colors=[GREEN], linewidths=0.9, linestyles="--")
    ax.scatter(0, 0, marker="*", s=45, color="black", zorder=10)
    ax.annotate("SM", (0, 0), xytext=(6, -11), textcoords="offset points", fontsize=8.2)
    ax.axhline(0, color="0.6", linestyle=":", linewidth=0.8, zorder=0)
    ax.axvline(0, color="0.6", linestyle=":", linewidth=0.8, zorder=0)
    ax.set(xlim=(-60, 60), ylim=(-60, 60), xlabel=r"$Z'_L$", ylabel=r"$Z'_R$")
    ax.set_aspect("equal")
    ax.set_xticks(np.arange(-60, 61, 20))
    ax.set_yticks(np.arange(-60, 61, 20))
    ax.tick_params(direction="in", top=True, right=True)

    handles = [
        Patch(facecolor="#E2EBF3", edgecolor=BLUE, linewidth=1.8,
              label=r"$B\to X_s\nu\bar{\nu}$"),
        Patch(facecolor="#F6E5DA", edgecolor=ORANGE, linewidth=1.8,
              label=r"$B^0\to K^{*0}\nu\bar{\nu}$"),
        Patch(facecolor="#D3E8DF", edgecolor=GREEN, linestyle="--", linewidth=1.4,
              label=r"$B^+\to K^+\nu\bar{\nu}$"),
    ]
    ax.legend(handles=handles, loc="upper right", fontsize=8.2,
              labelspacing=0.0, handlelength=1.5, borderaxespad=0.15, borderpad=0.1,
              frameon=True, facecolor="white", edgecolor="none", framealpha=0.95)

    stem = args.output_dir / "model_Zprime_Ushiroda"
    for suffix in ("png", "pdf"):
        fig.savefig(stem.with_suffix("." + suffix), dpi=300, bbox_inches=None)
        print(stem.with_suffix("." + suffix))
    plt.close(fig)
    settings = {
        "original_code": "C:/Users/purol/OneDrive/Desktop/YU_lab/thesis_2.py",
        "xs_ul_90cl": args.xs_ul, "xs_sm": BR_XS_SM,
        "k_sm": BR_K_SM, "kstar_sm": BR_KSTAR_SM,
        "k_measurement": BR_K_MEASURED, "k_sigma": BR_K_SIGMA,
        "kstar_ul_90cl": BR_KSTAR_UL, "cl_sm": C_L_SM,
        "g_v_nu": G_V_NU, "kappa_eta": KAPPA_ETA,
        "xs_interference_coefficient": XS_INTERFERENCE,
        "efficiency_corrections": False, "theory_uncertainties_propagated": False,
        "combined_fit": False,
        "references": ["https://arxiv.org/abs/2311.14647",
                       "https://arxiv.org/abs/1702.03224",
                       "https://arxiv.org/abs/1409.4557"],
    }
    stem.with_suffix(".json").write_text(json.dumps(settings, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
