"""Produce the full set of figures for one beam energy and photon threshold."""

import os

from plotting.interaction_composition_panel import plot_interaction_composition
from plotting.kinematics_panel import plot_kinematics_panel
from plotting.photon_veto_comparison_panel import plot_photon_veto_comparison
from plotting.reconstructed_energy_panel import plot_reconstructed_energy_panel

PI = "$\\pi$"
GAMMA = "$\\gamma$"

# (kinematics title, energy title, file tag, blue channel, red channel, blue label, red label)
_COMPARISONS = (
    ("Single Nucleon Kinematics without Photon Veto",
     "Single Nucleon Reconstructed Energies without Photon Veto",
     "NoVeto", "nv_1p", "nv_1n", f"1p0n0{PI}", f"1n0p0{PI}"),
    ("Single Nucleon Kinematics with Photon Veto",
     "Single Nucleon Reconstructed Energies with Photon Veto",
     "StrictVeto", "s1p", "s1n", f"1p0n0{PI}0{GAMMA}", f"1n0p0{PI}0{GAMMA}"),
    ("Multi-Neutron Kinematics with Photon Veto",
     "Multi-Neutron Reconstructed Energies with Photon Veto",
     "XnVeto", "x1p", "x0p", f"1pXn0{PI}0{GAMMA}", f"0pXn0{PI}0{GAMMA}"),
)
_COMPOSITION_FILES = (
    ("nv_1p", "Comp_NoVeto_1p"), ("nv_1n", "Comp_NoVeto_1n"),
    ("s1p", "Comp_Strict_1p"), ("s1n", "Comp_Strict_1n"),
    ("x1p", "Comp_Xn_1p"), ("x0p", "Comp_Xn_0p"),
)
_VETO_COMPARISONS = (("nv_1p", "s1p", "1p0n", "VetoEffect_1p"),
                     ("nv_1n", "s1n", "1n0p", "VetoEffect_1n"))


def make_all_figures(channel_events, channels_by_key, beam_label, beam_energy,
                     photon_mev, output_dir):
    """Save the kinematic, energy, veto-comparison and composition figures."""
    suffix = f"{beam_label}_g{photon_mev}"
    setup = f"{beam_label}, $\\gamma > {photon_mev}$ MeV"

    for kin_title, energy_title, tag, key_blue, key_red, label_blue, label_red in _COMPARISONS:
        blue, red = channel_events[key_blue], channel_events[key_red]
        plot_kinematics_panel(
            blue, red, label_blue, label_red,
            f"{kin_title} ({setup})", beam_energy,
            os.path.join(output_dir, f"Kinematics_{tag}_{suffix}.png"))
        plot_reconstructed_energy_panel(
            blue, red, label_blue, label_red,
            f"{energy_title} ({setup})", beam_energy,
            os.path.join(output_dir, f"Energies_{tag}_{suffix}.png"))

    for key_before, key_after, channel_name, file_prefix in _VETO_COMPARISONS:
        plot_photon_veto_comparison(
            channel_events[key_before], channel_events[key_after], channel_name,
            f"Photon Veto Effect ($E_\\gamma > {photon_mev}$ MeV) on {channel_name} Channel ({beam_label})",
            beam_energy, os.path.join(output_dir, f"{file_prefix}_{suffix}.png"))

    for key, file_prefix in _COMPOSITION_FILES:
        plot_interaction_composition(
            channel_events[key],
            f"Interaction Composition: {channels_by_key[key].label} ({setup})", beam_energy,
            os.path.join(output_dir, f"{file_prefix}_{suffix}.png"))
