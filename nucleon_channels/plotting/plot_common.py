"""Shared plot metadata and helpers."""

import numpy as np

from config import (ENERGY_RANGE_ABOVE_BEAM, ENERGY_RANGE_BELOW_BEAM)

# variable -> (title, x label)
VARIABLE_LABELS = {
    "E_cal": ("Calorimetric Energy $E_{cal}$", "$E_{cal}$ [GeV]"),
    "E_qe": ("Quasielastic Energy $E_{QE}$", "$E_{QE}$ [GeV]"),
    "Q2": ("Momentum Transfer Squared $Q^2$", "$Q^2$ [(GeV/c)$^2$]"),
    "nu": ("Energy Transfer $\\nu$", "$\\nu$ [GeV]"),
    "p_e": ("Electron Momentum $p_e$", "$p_e$ [GeV/c]"),
    "theta_e": ("Electron Scattering Angle $\\theta_e$", "$\\theta_e$ [deg]"),
    "p_N": ("Leading Nucleon Momentum $p_N$", "$p_N$ [GeV/c]"),
    "theta_N": ("Leading Nucleon Angle $\\theta_N$", "$\\theta_N$ [deg]"),
}
ENERGY_VARIABLES = ("E_cal", "E_qe")


def histogram_range(variable, beam_energy, *samples):
    """Fixed range for the reconstructed energies, data-driven range otherwise."""
    if variable in ENERGY_VARIABLES:
        return (max(0.0, beam_energy - ENERGY_RANGE_BELOW_BEAM), beam_energy + ENERGY_RANGE_ABOVE_BEAM)
    return data_range(*samples)


def data_range(*samples, fallback=(0.0, 1.0)):
    """Range from slightly below the minimum to the 99.5th percentile of the valid entries."""
    values = [sample[sample > -0.5] for sample in samples if len(sample) > 0]
    values = np.concatenate(values) if values else np.array([])
    if len(values) == 0:
        return fallback
    return (max(0.0, np.min(values) * 0.95), np.percentile(values, 99.5))
