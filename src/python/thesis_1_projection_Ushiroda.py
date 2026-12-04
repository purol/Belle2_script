"""Current and projected epsilon-eta constraints for the thesis.

Based on thesis_1_Ushiroda.py. The shaded regions satisfy
    BR_SM * (1 + 0.09 * eta) * epsilon**2 < BR_upper_limit.

Inputs from body.tex:
  - 365 fb^-1 observed 90% CL upper limit: 3.27e-4.
  - 50 ab^-1 expected 90% CL upper limit: 5.53e-5.
    This projection uses the SM (mu=1) Asimov dataset.
  - SM branching ratio: 2.9e-5.

The PDF width is 0.6 * 15.92 cm, matching Figure 12.1 in body.tex.
Labels, tick numbers, and legend text use 8.2 pt. Keep the insertion
width at 0.6 textwidth to retain these sizes; do not crop the PDF.

An explicit output directory is required. The script writes only the
new projection PNG, PDF, and input JSON to that directory.
Example:
    python thesis_1_projection_Ushiroda.py --output-dir PATH
"""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


BR_UL_OBSERVED = 3.27e-4
BR_UL_EXPECTED = 5.53e-5
BR_SM = 2.9e-5
XS_INTERFERENCE = 0.09
FIGURE_WIDTH_CM = 0.6 * 15.92
FONT_SIZE_PT = 8.2


def epsilon_boundary(eta, xs_ul):
    """Return epsilon at the branching-ratio upper-limit boundary."""
    return np.sqrt(xs_ul / BR_SM /
                   (1.0 + XS_INTERFERENCE * np.asarray(eta)))


def make_figure(observed_ul=BR_UL_OBSERVED, expected_ul=BR_UL_EXPECTED):
    plt.rcParams.update({
        "font.size": FONT_SIZE_PT, "axes.labelsize": FONT_SIZE_PT,
        "xtick.labelsize": FONT_SIZE_PT, "ytick.labelsize": FONT_SIZE_PT,
        "legend.fontsize": FONT_SIZE_PT,
        "legend.title_fontsize": FONT_SIZE_PT,
        "axes.linewidth": 0.9, "mathtext.fontset": "dejavusans",
        "pdf.fonttype": 42, "savefig.bbox": None,
    })
    eta = np.linspace(-0.5, 0.5, 1000)
    observed = epsilon_boundary(eta, observed_ul)
    expected = epsilon_boundary(eta, expected_ul)
    epsilon_max = max(2.0, 1.25 * max(observed.max(), expected.max()))

    width_inches = FIGURE_WIDTH_CM / 2.54
    fig = plt.figure(figsize=(width_inches, 0.8 * width_inches))
    ax = fig.add_axes([0.15, 0.16, 0.82, 0.81])

    # Draw the larger region first so the smaller one remains visible.
    regions = [
        (observed, "C0", 0.18),
        (expected, "C1", 0.35),
    ]
    for boundary, color, alpha in sorted(
            regions, key=lambda item: item[0].max(), reverse=True):
        ax.fill_betweenx(eta, 0.0, boundary, color=color, alpha=alpha)

    ax.plot(observed, eta, color="C0", linewidth=1.2,
            label=r"$365\,\mathrm{fb}^{-1}$ (observed)")
    ax.plot(expected, eta, color="C1", linewidth=1.2, linestyle="--",
            label=r"$50\,\mathrm{ab}^{-1}$ (expected)")
    ax.scatter(1.0, 0.0, marker="*", s=45, color="black",
               zorder=10, label="SM")
    ax.axvline(1.0, color="0.6", linestyle=":", linewidth=0.7)
    ax.axhline(0.0, color="0.6", linestyle=":", linewidth=0.7)

    ax.set(xlim=(0.0, epsilon_max), ylim=(-0.5, 0.5),
           xlabel=r"$\epsilon$", ylabel=r"$\eta$")
    ax.set_xticks(np.arange(0.0, epsilon_max + 1e-10, 0.5))
    ax.set_yticks(np.linspace(-0.4, 0.4, 5))
    ax.tick_params(direction="in", top=True, right=True)
    ax.legend(title=r"$B\to X_s\nu\bar{\nu}$",
              loc="lower center", bbox_to_anchor=(0.555, 0.02),
              frameon=False, borderpad=0.0, labelspacing=0.3, handlelength=1.2)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--observed-ul", type=float, default=BR_UL_OBSERVED)
    parser.add_argument("--expected-ul", type=float, default=BR_UL_EXPECTED)
    args = parser.parse_args()
    for name in ("observed_ul", "expected_ul"):
        value = getattr(args, name)
        if not np.isfinite(value) or value <= 0:
            parser.error("--" + name.replace("_", "-") +
                         " must be finite and positive")

    args.output_dir.mkdir(parents=True, exist_ok=True)
    fig = make_figure(args.observed_ul, args.expected_ul)
    stem = args.output_dir / "model_indep_projection_Ushiroda"
    for suffix in ("png", "pdf"):
        path = stem.with_suffix("." + suffix)
        fig.savefig(path, dpi=300, bbox_inches=None)
        print(path)
    plt.close(fig)

    settings = {
        "observed_luminosity_fb_inverse": 365,
        "observed_xs_ul_90cl": args.observed_ul,
        "expected_luminosity_ab_inverse": 50,
        "expected_asimov_mu": 1.0,
        "expected_xs_ul_90cl": args.expected_ul,
        "xs_sm": BR_SM,
        "xs_interference_coefficient": XS_INTERFERENCE,
        "eta_range": [-0.5, 0.5],
        "epsilon_boundary_eta0_observed":
            float(epsilon_boundary(0.0, args.observed_ul)),
        "epsilon_boundary_eta0_expected":
            float(epsilon_boundary(0.0, args.expected_ul)),
        "figure_width_cm": FIGURE_WIDTH_CM,
        "latex_width_fraction": 0.6,
        "legend_font_pt": FONT_SIZE_PT,
        "tick_font_pt": FONT_SIZE_PT,
        "axis_label_font_pt": FONT_SIZE_PT,
    }
    stem.with_suffix(".json").write_text(
        json.dumps(settings, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
