"""Detection thresholds applied to the final-state particles."""

import awkward as ak

from config import CHARGED_PION_MOMENTUM_THRESHOLD, NUCLEON_MOMENTUM_THRESHOLD

PDG_PROTON = 2212
PDG_NEUTRON = 2112
PDG_PHOTON = 22
PDG_CHARGED_PION = 211


class DetectedParticles:
    """Boolean masks and multiplicities of detected particles for a chunk of events."""

    def __init__(self, pdg, momentum, photon_threshold):
        self.is_proton = (pdg == PDG_PROTON) & (momentum > NUCLEON_MOMENTUM_THRESHOLD)
        self.is_neutron = (pdg == PDG_NEUTRON) & (momentum > NUCLEON_MOMENTUM_THRESHOLD)
        self.is_charged_pion = (abs(pdg) == PDG_CHARGED_PION) & (momentum > CHARGED_PION_MOMENTUM_THRESHOLD)
        # A photon has E = |p|, so the energy threshold is applied to the momentum
        self.is_photon = (pdg == PDG_PHOTON) & (momentum > photon_threshold)

        self.n_protons = ak.sum(self.is_proton, axis=1)
        self.n_neutrons = ak.sum(self.is_neutron, axis=1)
        self.n_charged_pions = ak.sum(self.is_charged_pion, axis=1)
        self.n_photons = ak.sum(self.is_photon, axis=1)
