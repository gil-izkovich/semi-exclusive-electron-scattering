"""2x3 panel comparing the kinematic distributions of two channels."""


import matplotlib.pyplot as plt

from config import FIGURE_DPI
from plotting.plot_common import VARIABLE_LABELS, histogram_range

PANEL_VARIABLES = ("p_e", "theta_e", "p_N", "theta_N", "Q2", "nu")


def plot_kinematics_panel(events_blue, events_red, label_blue, label_red,
                          title, beam_energy, output_path):
    """Normalized distributions of the electron and leading-nucleon variables."""
    fig, axes = plt.subplots(2, 3, figsize=(18, 10))
    style = dict(bins=180, histtype="step", linewidth=2.2, density=True)

    for ax, variable in zip(axes.flat, PANEL_VARIABLES):
        name, xlabel = VARIABLE_LABELS[variable]
        hist_range = histogram_range(variable, beam_energy, events_blue[variable], events_red[variable])
        ax.hist(events_blue[variable], range=hist_range, color="tab:blue", label=label_blue, **style)
        ax.hist(events_red[variable], range=hist_range, color="tab:red", label=label_red, **style)
        ax.set_title(name, fontsize=12, fontweight="bold")
        ax.set_xlabel(xlabel, fontsize=11)
        ax.set_ylabel("Normalized Density", fontsize=11)
        ax.legend(fontsize=10)
        ax.grid(True, linestyle=":", alpha=0.6)

    fig.suptitle(title, fontsize=15, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(output_path, dpi=FIGURE_DPI)
    plt.close(fig)
