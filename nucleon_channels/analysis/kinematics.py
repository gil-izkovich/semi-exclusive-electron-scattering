"""Kinematic variables built from the scattered electron and the final-state hadrons."""

import awkward as ak
import numpy as np

from config import NUCLEON_MASS

# Sentinel for events where the quasielastic energy is not defined
UNDEFINED = -1.0
_MIN_QE_DENOMINATOR = 0.05


def electron_kinematics(beam_energy, electron_energy, cos_theta):
    """Return the energy transfer, electron angle [deg] and E_QE for each event."""
    cos_theta = np.clip(cos_theta, -1.0, 1.0)
    energy_transfer = beam_energy - electron_energy
    theta_deg = np.degrees(np.arccos(cos_theta))

    denominator = NUCLEON_MASS - electron_energy * (1.0 - cos_theta)
    valid = denominator > _MIN_QE_DENOMINATOR
    e_qe = np.where(valid, NUCLEON_MASS * electron_energy / np.where(valid, denominator, 1.0), UNDEFINED)
    return energy_transfer, theta_deg, e_qe


def nucleon_kinetic_energy(momentum):
    """Kinetic energy of a nucleon from its momentum magnitude."""
    return np.sqrt(momentum**2 + NUCLEON_MASS**2) - NUCLEON_MASS


def calorimetric_energy(electron_energy, kinetic_energies):
    """E_cal = electron energy + summed kinetic energy of the detected nucleons."""
    return electron_energy + ak.sum(kinetic_energies, axis=1)


def polar_angle_deg(pz, momentum):
    """Polar angle with respect to the beam axis [deg]."""
    safe_momentum = np.where(momentum == 0, 1e-9, momentum)
    return np.degrees(np.arccos(np.clip(pz / safe_momentum, -1.0, 1.0)))
