"""BR-only invisible-scalar comparison for thesis Sec. 12.1.3.

Adapted from C:/Users/purol/OneDrive/Desktop/YU_lab/thesis_3.py.
Retains its inclusive formula, mb=4.68, ms=0.096, and tau_Xs=1.519 ps.
All coefficients are real and Lambda=1 TeV. The default Xs upper limit
is the unrounded thesis value 3.27e-4; use --xs-ul 3.3e-4 for the original.

Scalar differential rates: Calcuttawala et al., Eq. (37), published version:
https://doi.org/10.1140/epjc/s10052-017-5227-5
f0 and A0: Eqs. (21)-(29) of the same paper, central values only.
The K* expression is integrated over cos(theta), giving 2/3 for cos^2(theta).
We use tau(B+)=1.638 ps for K+, and tau(B0)=1.519 ps for K*0.

Experimental inputs:
  K+: https://arxiv.org/abs/2311.14647, (2.3 +/- 0.7)e-5.
  K*0: https://arxiv.org/abs/1702.03224, 1.8e-5 at 90% CL.
For each channel BR_total = BR_SM(nu nu) + BR(SS); the distinct invisible
final states do not interfere. Published nu nu BR results are used directly
as total-invisible rate constraints, as requested. No mass/q^2 efficiency
corrections, polarization acceptance corrections, or template refits are made.
Scalar mass is retained in the physical phase space and integration bounds.

Run: python thesis_3_Ushiroda.py --output-dir PATH
Requires numpy, scipy, matplotlib. Saves four individual PNG/PDF pairs,
a four-panel PNG/PDF pair, and a JSON with inputs and integrated coefficients.
Individual canvases match 0.47 * 15.92 cm in body.tex, with a shared legend
in the first panel. The combined canvas is intended for 1.0 * textwidth.
Fixed canvas widths preserve the stated font sizes when inserted in LaTeX.
"""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FormatStrFormatter
import numpy as np
from scipy.integrate import quad


BR_UL = 3.27e-4
BR_SM_NUNU = 2.9e-5
BR_K_SM = 5.044e-6
BR_KSTAR_SM = 9.19e-6
BR_K_MEASURED = 2.3e-5
BR_K_SIGMA = 0.7e-5
BR_KSTAR_UL = 1.8e-5
MASSES = (0.5, 0.8, 1.1, 1.4)
LAMBDA = 1.0e3
mb, ms = 4.68, 0.096
tau_B_ps = 1.519  # Same inclusive lifetime as the original code.
tau_Bplus_ps, tau_Bzero_ps = 1.638, 1.519
hbar_GeVs = 6.582119569e-25
M_BPLUS, M_BZERO = 5.27934, 5.27965
M_KPLUS, M_KSTAR_ZERO = 0.493677, 0.89555
F0_COEFFICIENTS = (0.550, -1.89, 1.98, -0.02)
A0_COEFFICIENTS = (0.37, -1.37, 0.13)
A0_POLE_MASS = 5.366
CS_MAX, N_GRID = 0.10, 1001
BLUE, ORANGE, GREEN = "#2468A2", "#C86623", "#218A65"
TEXT_WIDTH_CM = 15.92
PANEL_WIDTH_CM = 0.47 * TEXT_WIDTH_CM


def kallen(a, b, c):
    return a**2 + b**2 + c**2 - 2.0 * (a*b + a*c + b*c)


def z_variable(q2, parent, daughter):
    t_plus, t_minus = (parent + daughter)**2, (parent - daughter)**2
    t_zero = t_plus * (1.0 - np.sqrt(1.0 - t_minus / t_plus))
    a, b = np.sqrt(t_plus - q2), np.sqrt(t_plus - t_zero)
    return (a - b) / (a + b)


def f0(q2):
    z = z_variable(q2, M_BPLUS, M_KPLUS)
    return sum(a * z**i for i, a in enumerate(F0_COEFFICIENTS))


def a0(q2):
    dz = z_variable(q2, M_BZERO, M_KSTAR_ZERO) - z_variable(0, M_BZERO, M_KSTAR_ZERO)
    return sum(a * dz**i for i, a in enumerate(A0_COEFFICIENTS)) / (1 - q2/A0_POLE_MASS**2)


def scalar_coefficients(mass):
    """Return A_Xs, B_Xs, I_K, I_Kstar, including lifetime/hbar conversion.

    BR_Xs_SS = A_Xs*(CS1^2+CS2^2) + B_Xs*CS1*CS2.
    BR_K_SS = I_K*(CS1+CS2)^2; BR_Kstar_SS = I_Kstar*(CS1-CS2)^2.
    Closed channels have zero scalar rate.
    """
    if not np.isfinite(mass) or mass < 0:
        raise ValueError("Scalar mass must be finite and nonnegative.")
    q2_min = 4 * mass**2

    def phase_space(q2):
        return 1.0 if mass == 0 else np.sqrt(max(0.0, 1 - q2_min/q2))

    def integrate(integrand, upper):
        if q2_min >= upper:
            return 0.0
        return quad(integrand, q2_min, upper, epsabs=0.0, epsrel=1e-10)[0]

    def common_xs(q2):
        return (phase_space(q2) * np.sqrt(max(0.0, kallen(mb**2, ms**2, q2)))
                / (128 * np.pi**3 * mb * LAMBDA**4))

    def integrand_k(q2):
        return (f0(q2)**2 * (M_BPLUS**2 - M_KPLUS**2)**2 * phase_space(q2)
                * np.sqrt(max(0.0, kallen(M_BPLUS**2, M_KPLUS**2, q2)))
                / (512 * np.pi**3 * M_BPLUS**3 * LAMBDA**4))

    def integrand_kstar(q2):
        # (3/1024) * integral_{-1}^{1} cos(theta)^2 dcos(theta) = 1/512.
        return (a0(q2)**2 * phase_space(q2)
                * max(0.0, kallen(M_BZERO**2, M_KSTAR_ZERO**2, q2))**1.5
                / (512 * np.pi**3 * M_BZERO**3 * LAMBDA**4))

    xs_scale = tau_B_ps * 1e-12 / hbar_GeVs
    coefficients = {
        "mS_GeV": float(mass),
        "A_Xs": xs_scale * integrate(lambda q: common_xs(q)*(mb**2+ms**2-q), (mb-ms)**2),
        "B_Xs": xs_scale * integrate(lambda q: common_xs(q)*(-4*ms*mb), (mb-ms)**2),
        "I_K": tau_Bplus_ps * 1e-12 / hbar_GeVs * integrate(integrand_k, (M_BPLUS-M_KPLUS)**2),
        "I_Kstar": tau_Bzero_ps * 1e-12 / hbar_GeVs * integrate(integrand_kstar, (M_BZERO-M_KSTAR_ZERO)**2),
    }
    return coefficients


def branching_ratios(cs1, cs2, coefficients):
    cs1, cs2 = np.asarray(cs1), np.asarray(cs2)
    c = coefficients
    return (
        BR_SM_NUNU + c["A_Xs"]*(cs1**2+cs2**2) + c["B_Xs"]*cs1*cs2,
        BR_K_SM + c["I_K"]*(cs1+cs2)**2,
        BR_KSTAR_SM + c["I_Kstar"]*(cs1-cs2)**2,
    )


def legend_handles():
    # Labels name the experimental nu-nu channels used as rate constraints.
    return [
        Patch(facecolor="#E2EBF3", edgecolor=BLUE, linewidth=1.8,
              label=r"$B\to X_s\nu\bar{\nu}$"),
        Patch(facecolor="#F6E5DA", edgecolor=ORANGE, linewidth=1.5, linestyle="--",
              label=r"$B^0\to K^{*0}\nu\bar{\nu}$"),
        Patch(facecolor="#D3E8DF", edgecolor=GREEN, linewidth=1.4, linestyle="--",
              label=r"$B^+\to K^+\nu\bar{\nu}$"),
        Line2D([0], [0], marker="*", color="black", linestyle="none",
               markersize=8, label="SM"),
    ]


def draw_panel(ax, coefficients, xs_ul):
    grid = np.linspace(-CS_MAX, CS_MAX, N_GRID)
    cs1, cs2 = np.meshgrid(grid, grid)
    br_xs, br_k, br_kstar = branching_ratios(cs1, cs2, coefficients)
    band = [BR_K_MEASURED-BR_K_SIGMA, BR_K_MEASURED+BR_K_SIGMA]
    for values, levels, color, alpha, style in (
        (br_xs, [0, xs_ul], BLUE, 0.14, "-"),
        (br_kstar, [0, BR_KSTAR_UL], ORANGE, 0.17, "--"),
        (br_k, band, GREEN, 0.20, "--"),
    ):
        ax.contourf(cs1, cs2, values, levels=levels, colors=[color], alpha=alpha)
        boundaries = levels if color == GREEN else levels[1:]
        visible = [v for v in boundaries if values.min() < v < values.max()]
        if visible:
            ax.contour(cs1, cs2, values, levels=visible, colors=[color],
                       linewidths=1.1 if color == BLUE else 0.8, linestyles=style)
    ax.scatter(0, 0, marker="*", s=35, color="black", zorder=10)
    ax.axhline(0, color="0.6", linestyle=":", linewidth=0.7, zorder=0)
    ax.axvline(0, color="0.6", linestyle=":", linewidth=0.7, zorder=0)
    ax.set(xlim=(-CS_MAX, CS_MAX), ylim=(-CS_MAX, CS_MAX),
           xlabel=r"$C_{S1}$", ylabel=r"$C_{S2}$")
    ticks = np.linspace(-CS_MAX, CS_MAX, 5)
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    ax.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    ax.set_aspect("equal")
    ax.tick_params(direction="in", top=True, right=True)


def save_figure(fig, stem):
    for suffix in ("png", "pdf"):
        path = stem.with_suffix("." + suffix)
        fig.savefig(path, dpi=300, bbox_inches=None)
        print(path)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path,
                        default=Path(__file__).resolve().parent / "ushiroda_figures")
    parser.add_argument("--xs-ul", type=float, default=BR_UL)
    args = parser.parse_args()
    if not np.isfinite(args.xs_ul) or args.xs_ul <= BR_SM_NUNU:
        parser.error("--xs-ul must exceed the SM branching fraction")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.size": 8.2, "axes.labelsize": 12,
        "xtick.labelsize": 8.2, "ytick.labelsize": 8.2,
        "axes.linewidth": 0.9, "mathtext.fontset": "dejavusans", "pdf.fonttype": 42,
    })
    coefficients = [scalar_coefficients(mass) for mass in MASSES]
    for index, c in enumerate(coefficients):
        print(json.dumps(c))
        width_inches = PANEL_WIDTH_CM / 2.54
        fig = plt.figure(figsize=(width_inches, width_inches))
        ax = fig.add_axes([0.23, 0.20, 0.70, 0.70])
        draw_panel(ax, c, args.xs_ul)
        if index == 0:
            ax.legend(handles=legend_handles(), loc="upper center", fontsize=8.2,
                      labelspacing=0.1, handlelength=1.2, handletextpad=0.4,
                      borderaxespad=0.3, borderpad=0.2,
                      frameon=True, facecolor="white", edgecolor="none", framealpha=0.95)
        tag = f"{int(round(c['mS_GeV']*10)):02d}"
        save_figure(fig, args.output_dir / f"CS1_CS2_Xs_constraint_{tag}_Ushiroda")

    fig, axes = plt.subplots(2, 2, figsize=(TEXT_WIDTH_CM / 2.54, TEXT_WIDTH_CM / 2.54))
    fig.subplots_adjust(left=0.11, right=0.98, bottom=0.10, top=0.94, wspace=0.40, hspace=0.42)
    for ax, c in zip(axes.flat, coefficients):
        draw_panel(ax, c, args.xs_ul)
    # A shared legend inside the first panel keeps the four-panel figure compact.
    axes[0, 0].legend(handles=legend_handles(), loc="upper center", fontsize=8.2,
                      labelspacing=0.1, handlelength=1.2, handletextpad=0.4,
                      borderaxespad=0.3, borderpad=0.2,
                      frameon=True, facecolor="white", edgecolor="none", framealpha=0.95)
    save_figure(fig, args.output_dir / "model_invisible_Ushiroda")

    settings = {
        "original_code": "C:/Users/purol/OneDrive/Desktop/YU_lab/thesis_3.py",
        "xs_ul_90cl": args.xs_ul, "xs_sm": BR_SM_NUNU,
        "k_sm": BR_K_SM, "kstar_sm": BR_KSTAR_SM,
        "k_measurement": BR_K_MEASURED, "k_sigma": BR_K_SIGMA,
        "kstar_ul_90cl": BR_KSTAR_UL,
        "Lambda_GeV": LAMBDA, "mb_GeV": mb, "ms_GeV": ms,
        "tau_Xs_ps": tau_B_ps, "tau_K_ps": tau_Bplus_ps, "tau_Kstar_ps": tau_Bzero_ps,
        "m_Bplus_GeV": M_BPLUS, "m_Bzero_GeV": M_BZERO,
        "m_Kplus_GeV": M_KPLUS, "m_Kstar_zero_GeV": M_KSTAR_ZERO,
        "hbar_GeV_s": hbar_GeVs, "f0_coefficients": F0_COEFFICIENTS,
        "A0_coefficients": A0_COEFFICIENTS, "A0_pole_mass_GeV": A0_POLE_MASS,
        "integrated_coefficients": coefficients,
        "efficiency_corrections": False, "theory_uncertainties_propagated": False,
        "combined_fit": False,
        "references": ["https://doi.org/10.1140/epjc/s10052-017-5227-5",
                       "https://arxiv.org/abs/2311.14647", "https://arxiv.org/abs/1702.03224"],
    }
    (args.output_dir / "model_invisible_Ushiroda.json").write_text(
        json.dumps(settings, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
