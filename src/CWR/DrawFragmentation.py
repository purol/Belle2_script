import numpy as np
import matplotlib.pyplot as plt
from matplotlib.transforms import ScaledTranslation

# Define a function to plot and save a dataset
def plot_and_save_data(x, y1, yerr1, y2, yerr2, filename, y1_label, y2_label, title):
    # Keep the existing 8 x 7 inch canvas at 300 dpi: exactly 2400 x 2100 px.
    # At the thesis width of 0.49 textwidth (~221.13 pt), 21.4 pt here
    # becomes ~8.2 pt on the printed page. Math scripts remain smaller.
    font_size = 21.4
    # 19.5 pt here becomes ~7.5 pt for the longer labels and legend.
    compact_font_size = 19.5
    with plt.rc_context({'figure.autolayout': False,
                         'figure.constrained_layout.use': False}):
        fig, ax = plt.subplots(figsize=(8, 7), dpi=300)
    # Reclaim bottom space with single-line labels rotated by 30 degrees.
    fig.subplots_adjust(left=0.16, right=0.99, bottom=0.27, top=0.97)

    trans1 = ax.transData + ScaledTranslation(-5/72, 0, fig.dpi_scale_trans)
    trans2 = ax.transData + ScaledTranslation(+5/72, 0, fig.dpi_scale_trans)
    er1 = ax.errorbar(x, y1, yerr=yerr1, marker="o", linestyle="none", transform=trans1, label=y1_label)
    # Keep both legend labels verbatim, with no inserted line breaks.
    er2 = ax.errorbar(x, y2, yerr=yerr2, marker="v", linestyle="none", transform=trans2, label=y2_label)

    y1_top = [y + err for y, err in zip(y1, yerr1)]
    y2_top = [y + err for y, err in zip(y2, yerr2)]
    y_max = max(max(y1_top), max(y2_top))
    # The taller plot needs less relative headroom for the in-plot legend.
    # Include error bars, then round the upper limit up to a 5% tick boundary.
    y_upper = 5.0 * np.ceil(1.5 * y_max / 5.0)
    ax.set_ylim(-1, y_upper)
    ax.set_xlim(-0.5, len(x) - 0.5)

    # Keep every decay-mode name on a single line, as in the original.
    ax.set_xticks(x)
    ax.set_xticklabels(x, rotation=30, ha='right',
                       rotation_mode='anchor', fontsize=compact_font_size)
    ax.tick_params(axis='y', labelsize=font_size)
    ax.set_xlabel('Decay Mode', fontsize=font_size, labelpad=8)
    ax.set_ylabel('Fraction among seven decay modes [%]', fontsize=compact_font_size)
    # Recenter the long title on the taller plot, with clearance at the top.
    ax.yaxis.set_label_coords(-0.14, 0.48)

    ax.legend(loc='upper right', bbox_to_anchor=(0.99, 0.88),
              bbox_transform=ax.transAxes, fontsize=compact_font_size,
              handlelength=0.8, handletextpad=0.3, borderpad=0.2,
              labelspacing=0.35)
    ax.text(0.02, 0.98, title, transform=ax.transAxes, color='black',
            fontsize=font_size, ha='left', va='top')

    # Never use a tight bounding box: cropping would change the PNG size.
    with plt.rc_context({'savefig.bbox': None}):
        fig.savefig(filename, dpi=300, bbox_inches=None)
    plt.close(fig)


def print_ratio(y1, yerr1, y2, filename):
    ratios = [y1_value / y2_value for y1_value, y2_value in zip(y1, y2)]
    relative_uncertainties = [yerr1_value / y1_value if y1_value != 0 else 0 for yerr1_value, y1_value in zip(yerr1, y1)]
    with open(filename, "w") as file:
        file.write("%d\n"%len(y1))
        for y1_value, y2_value, ratio, relative_uncertainty in zip(y1, y2, ratios, relative_uncertainties):
            file.write(f"{y1_value} {y2_value} {ratio} {relative_uncertainty}\n")

x = [r'$K 1\pi$ w/o $\pi^{0}$', r'$K 1\pi$ w/ $1\pi^{0}$', r'$K 2\pi$ w/o $\pi^{0}$', r'$K 2\pi$ w/ $1\pi^{0}$', r'$K 3\pi$ w/o $\pi^{0}$', r'$K 3\pi$ w/ $1\pi^{0}$', r'$K 4\pi$ at most $1\pi^{0}$']

y1_1 = [11.2, 6.18, 24.4, 46.7, 0.49, 10.5, 0.55] # bn1480_v4 [1.15, 1.5]
yerr1_1 = [0.73, 0.61, 1.35, 1.87, 0.31, 1.23, 0.39]
y1_2 = [3.79, 1.4, 19.1, 25.1, 11.5, 32.7, 6.43] # bn1480_v4 [1.5, 2.0]
yerr1_2 = [0.40, 0.4, 1.31, 1.86, 1.09, 2.40, 1.78]


y2_1 = [12.5, 7.4, 29.5, 29.7, 4.7, 14.5, 1.5] # Xs Jpsi MC + correction [1.15, 1.5]
yerr2_1 = [0.5, 0.7, 1.0, 2.4, 0.6, 2.6, 0.0]
y2_2 = [5.5, 3.3, 17.9, 19.0, 12.6, 27.0, 12.5] # Xs Jpsi MC + correction [1.5, 2.0]
yerr2_2 = [0.20, 0.31, 0.61, 1.5, 1.5, 4.9, 0.0]


plot_and_save_data(x, y1_1, yerr1_1, y2_1, yerr2_1, "fragmentation_compare_1.15_1.5.png", r'$B \rightarrow X_{s} \gamma$ [bn1480_v4]', r'$B \rightarrow X_{s} J/\psi$ MC + correction [bn1290_v4.2]' , r'$1.15 < M_{X_{s}} < 1.5$ GeV/$c^{2}$')
plot_and_save_data(x, y1_2, yerr1_2, y2_2, yerr2_2, "fragmentation_compare_1.5_2.0.png", r'$B \rightarrow X_{s} \gamma$ [bn1480_v4]', r'$B \rightarrow X_{s} J/\psi$ MC + correction [bn1290_v4.2]', r'$1.5 < M_{X_{s}} < 2.0$ GeV/$c^{2}$')

print_ratio(y1_1, yerr1_1, y2_1, "weight_fragmentation_1.15_1.5.txt")
print_ratio(y1_2, yerr1_2, y2_2, "weight_fragmentation_1.5_2.0.txt")
