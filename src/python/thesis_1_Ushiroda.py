"""Model-independent epsilon-eta constraint for thesis Figure 12.1.

Adapted from C:/Users/purol/OneDrive/Desktop/YU_lab/thesis_1.py.
Retains the original BR upper limit 3.3e-4, SM rate 2.9e-5, interference
coefficient 0.09, and plotting ranges. The filled region has no legend entry.

The fixed canvas width matches 0.6 * 15.92 cm in body.tex. Legend and tick
fonts are 8.2 pt at that insertion width; axis labels are 12 pt. No tight
cropping is applied, so LaTeX does not rescale these font sizes.

Run: python thesis_1_Ushiroda.py --output-dir PATH
An explicit output directory is required. Saves PNG, PDF, and input JSON.
"""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


BR_UL = 3.3e-4
BR_SM = 2.9e-5
XS_INTERFERENCE = 0.09
FIGURE_WIDTH_CM = 0.6 * 15.92
FONT_SIZE_PT = 8.2


def epsilon_boundary(eta, xs_ul=BR_UL):
    """Boundary of BR_SM * (1 + 0.09 eta) * epsilon**2 <= xs_ul."""
    return np.sqrt(xs_ul / BR_SM / (1.0 + XS_INTERFERENCE * np.asarray(eta)))


def make_figure(xs_ul=BR_UL):
    plt.rcParams.update({
        "font.size": FONT_SIZE_PT, "axes.labelsize": 12,
        "xtick.labelsize": FONT_SIZE_PT, "ytick.labelsize": FONT_SIZE_PT,
        "axes.linewidth": 0.9, "mathtext.fontset": "dejavusans",
        "pdf.fonttype": 42, "savefig.bbox": None,
    })
    eta = np.linspace(-0.5, 0.5, 1000)
    boundary = epsilon_boundary(eta, xs_ul)
    epsilon_max_plot = max(2.0, 1.25 * np.max(boundary))

    width_inches = FIGURE_WIDTH_CM / 2.54
    fig = plt.figure(figsize=(width_inches, 0.8 * width_inches))
    ax = fig.add_axes([0.17, 0.18, 0.79, 0.75])
    ax.fill_betweenx(eta, 0.0, boundary, color="C0", alpha=0.25)
    ax.plot(boundary, eta, color="C0", linewidth=1.2,
            label=r"$B\to X_s\nu\bar{\nu}$")
    ax.scatter(1.0, 0.0, marker="*", s=45, color="black", zorder=10, label="SM")
    ax.axvline(1.0, color="0.6", linestyle=":", linewidth=0.7)
    ax.axhline(0.0, color="0.6", linestyle=":", linewidth=0.7)
    ax.set(xlim=(0.0, epsilon_max_plot), ylim=(-0.5, 0.5),
           xlabel=r"$\epsilon$", ylabel=r"$\eta$")
    ax.set_xticks(np.arange(0.0, epsilon_max_plot + 1e-10, 0.5))
    ax.set_yticks(np.linspace(-0.4, 0.4, 5))
    ax.tick_params(direction="in", top=True, right=True)
    ax.legend(loc="lower center", frameon=False, fontsize=FONT_SIZE_PT,
              labelspacing=0.3, handlelength=1.8)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--xs-ul", type=float, default=BR_UL)
    args = parser.parse_args()
    if not np.isfinite(args.xs_ul) or args.xs_ul <= 0:
        parser.error("--xs-ul must be finite and positive")
    args.output_dir.mkdir(parents=True, exist_ok=True)

    fig = make_figure(args.xs_ul)
    stem = args.output_dir / "model_indep_plot_Ushiroda"
    for suffix in ("png", "pdf"):
        path = stem.with_suffix("." + suffix)
        fig.savefig(path, dpi=300, bbox_inches=None)
        print(path)
    plt.close(fig)
    settings = {
        "original_code": "C:/Users/purol/OneDrive/Desktop/YU_lab/thesis_1.py",
        "xs_ul_90cl": args.xs_ul, "xs_sm": BR_SM,
        "xs_interference_coefficient": XS_INTERFERENCE,
        "figure_width_cm": FIGURE_WIDTH_CM,
        "legend_font_pt": FONT_SIZE_PT, "tick_font_pt": FONT_SIZE_PT,
        "axis_label_font_pt": 12,
    }
    stem.with_suffix(".json").write_text(json.dumps(settings, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
