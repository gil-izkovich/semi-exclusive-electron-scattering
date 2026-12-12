"""Nucleon channel definitions.

Every channel requires no detected charged pion and no reconstructed pi0.
The no-veto channels allow unpaired photons, the other channels reject them.
X denotes any number of detected neutrons.
"""

from dataclasses import dataclass
from typing import Callable


@dataclass(frozen=True)
class Channel:
    key: str                 # internal identifier
    label: str               # plain-text name, used in the yield table
    selection: Callable      # (multiplicities) -> boolean event mask
    leading_nucleon: str     # "proton" or "neutron"
    leading_by_momentum: bool = False  # pick the highest-momentum nucleon


@dataclass(frozen=True)
class Multiplicities:
    n_protons: object
    n_neutrons: object
    n_photons: object
    zero_pion: object        # no charged pion and no reconstructed pi0


CHANNELS = (
    Channel("nv_1p", "1p0n0pi (No Veto)",
            lambda m: (m.n_protons == 1) & (m.n_neutrons == 0) & m.zero_pion,
            "proton"),
    Channel("nv_1n", "1n0p0pi (No Veto)",
            lambda m: (m.n_protons == 0) & (m.n_neutrons == 1) & m.zero_pion,
            "neutron"),
    Channel("s1p", "1p0n0pi0g (Strict Veto)",
            lambda m: (m.n_protons == 1) & (m.n_neutrons == 0) & m.zero_pion & (m.n_photons == 0),
            "proton"),
    Channel("s1n", "1n0p0pi0g (Strict Veto)",
            lambda m: (m.n_protons == 0) & (m.n_neutrons == 1) & m.zero_pion & (m.n_photons == 0),
            "neutron"),
    Channel("x1p", "1pXn0pi0g (Multi-n Veto)",
            lambda m: (m.n_protons == 1) & m.zero_pion & (m.n_photons == 0),
            "proton"),
    Channel("x0p", "0pXn0pi0g (Multi-n Veto)",
            lambda m: (m.n_protons == 0) & (m.n_neutrons >= 1) & m.zero_pion & (m.n_photons == 0),
            "neutron", leading_by_momentum=True),
)

CHANNELS_BY_KEY = {channel.key: channel for channel in CHANNELS}
