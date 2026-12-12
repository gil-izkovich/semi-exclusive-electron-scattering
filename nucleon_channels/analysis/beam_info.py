"""Beam energy detection from the e-GENIE output tree."""

import uproot

from config import BEAM_ENERGIES, BEAM_ENERGY_TOLERANCE, TREE_NAME


def read_beam_energy(file_path):
    """Return (label, beam energy in GeV) read from the first events of the tree."""
    with uproot.open(f"{file_path}:{TREE_NAME}") as tree:
        beam_energy = float(tree["Ev"].array(entry_stop=10, library="np")[0])

    for label, nominal in BEAM_ENERGIES.items():
        if abs(beam_energy - nominal) < BEAM_ENERGY_TOLERANCE:
            return label, beam_energy
    return f"{beam_energy:.2f}GeV", beam_energy
