"""1x2 panel comparing E_cal and E_QE of two channels."""

import matplotlib.pyplot as plt

from config import FIGURE_DPI
from plotting.plot_common import ENERGY_VARIABLES, VARIABLE_LABELS, histogram_range


def plot_reconstructed_energy_panel(events_blue, events_red, label_blue, label_red,
                                    title, beam_energy, output_path):
    """Normalized E_cal and E_QE distributions with the beam energy marked."""
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.5))
    style = dict(bins=200, histtype="step", linewidth=2.2, density=True)

    for ax, variable in zip(axes.flat, ENERGY_VARIABLES):
        name, xlabel = VARIABLE_LABELS[variable]
        hist_range = histogram_range(variable, beam_energy)
        blue = events_blue[variable][events_blue[variable] > 0]
        red = events_red[variable][events_red[variable] > 0]
        ax.hist(blue, range=hist_range, color="tab:blue", label=label_blue, **style)
        ax.hist(red, range=hist_range, color="tab:red", label=label_red, **style)
        ax.axvline(beam_energy, color="black", linestyle="--", linewidth=1.3,
                   label=f"$E_{{beam}}$ ({beam_energy:.2f} GeV)")
        ax.set_title(name, fontsize=13, fontweight="bold")
        ax.set_xlabel(xlabel, fontsize=11)
        ax.set_ylabel("Normalized Density", fontsize=11)
        ax.legend(fontsize=10)
        ax.grid(True, linestyle=":", alpha=0.6)

    fig.suptitle(title, fontsize=15, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(output_path, dpi=FIGURE_DPI)
    plt.close(fig)
