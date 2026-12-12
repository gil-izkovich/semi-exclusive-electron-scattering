"""2x3 panel decomposing one channel by interaction mode (QE, MEC, RES, DIS)."""

import matplotlib.pyplot as plt

from config import FIGURE_DPI
from plotting.plot_common import VARIABLE_LABELS, histogram_range

PANEL_VARIABLES = ("E_cal", "E_qe", "p_e", "theta_e", "p_N", "theta_N")
MODE_STYLE = (("qel", "tab:blue", "QE"), ("mec", "tab:red", "MEC"),
              ("res", "tab:green", "RES"), ("dis", "tab:orange", "DIS"))


def plot_interaction_composition(events, title, beam_energy, output_path):
    """Unnormalized total distribution and the contribution of each interaction mode."""
    fig, axes = plt.subplots(2, 3, figsize=(18, 10))
    bins = 160

    for ax, variable in zip(axes.flat, PANEL_VARIABLES):
        values = events[variable]
        valid = values > -0.5
        if not valid.any():
            continue
        name, xlabel = VARIABLE_LABELS[variable]
        hist_range = histogram_range(variable, beam_energy, values[valid])

        ax.hist(values[valid], bins=bins, range=hist_range, histtype="step", linewidth=2.3,
                color="black", label=f"Total ({valid.sum():,})")
        for mode, color, mode_label in MODE_STYLE:
            subset = values[valid & events[mode]]
            if len(subset) > 0:
                ax.hist(subset, bins=bins, range=hist_range, histtype="step", linewidth=1.8,
                        color=color, label=f"{mode_label} ({len(subset):,})")

        ax.set_title(name, fontsize=12, fontweight="bold")
        ax.set_xlabel(xlabel, fontsize=11)
        ax.set_ylabel("Counts", fontsize=11)
        ax.legend(fontsize=9)
        ax.grid(True, linestyle=":", alpha=0.6)

    fig.suptitle(title, fontsize=15, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(output_path, dpi=FIGURE_DPI)
    plt.close(fig)
