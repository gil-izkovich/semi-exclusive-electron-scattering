"""Direct before/after comparison of the photon veto for one channel."""

import matplotlib.pyplot as plt

from config import FIGURE_DPI
from plotting.plot_common import VARIABLE_LABELS, histogram_range

PANEL_VARIABLES = ("E_cal", "p_e", "theta_N")


def plot_photon_veto_comparison(events_before, events_after, channel_name, title,
                                beam_energy, output_path):
    """Normalized distributions of the channel without and with the photon veto."""
    fig, axes = plt.subplots(1, 3, figsize=(18, 5.5))
    style = dict(bins=180, histtype="step", linewidth=2.2, density=True)

    for ax, variable in zip(axes.flat, PANEL_VARIABLES):
        name, xlabel = VARIABLE_LABELS[variable]
        hist_range = histogram_range(variable, beam_energy, events_before[variable], events_after[variable])
        ax.hist(events_before[variable], range=hist_range, color="tab:red", linestyle="--",
                label=f"Before Veto ({channel_name}0$\\pi$)", **style)
        ax.hist(events_after[variable], range=hist_range, color="tab:blue",
                label=f"After Veto ({channel_name}0$\\pi$0$\\gamma$)", **style)
        ax.set_title(name, fontsize=12, fontweight="bold")
        ax.set_xlabel(xlabel, fontsize=11)
        ax.set_ylabel("Normalized Density", fontsize=11)
        ax.legend(fontsize=10)
        ax.grid(True, linestyle=":", alpha=0.6)

    fig.suptitle(title, fontsize=14, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    fig.savefig(output_path, dpi=FIGURE_DPI)
    plt.close(fig)
