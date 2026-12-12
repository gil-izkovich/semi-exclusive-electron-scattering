"""pi0 reconstruction from pairs of detected photons."""

import awkward as ak
import numpy as np

from config import PI0_MASS_WINDOW


def count_reconstructed_pi0(px, py, pz, momentum, is_photon):
    """Number of photon pairs per event whose invariant mass lies in the pi0 window."""
    photon_e = momentum[is_photon]
    photon_px, photon_py, photon_pz = px[is_photon], py[is_photon], pz[is_photon]

    pairs = ak.argcombinations(photon_e, 2, axis=1)
    first, second = pairs["0"], pairs["1"]

    pair_e = photon_e[first] + photon_e[second]
    pair_px = photon_px[first] + photon_px[second]
    pair_py = photon_py[first] + photon_py[second]
    pair_pz = photon_pz[first] + photon_pz[second]

    mass_squared = np.maximum(0.0, pair_e**2 - (pair_px**2 + pair_py**2 + pair_pz**2))
    mass = np.sqrt(mass_squared)
    in_window = (mass >= PI0_MASS_WINDOW[0]) & (mass <= PI0_MASS_WINDOW[1])
    return ak.sum(in_window, axis=1)
