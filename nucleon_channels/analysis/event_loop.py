"""Event loop: read the tree in chunks and collect the events of every channel."""

import gc

import awkward as ak
import numpy as np
import uproot

from analysis.channel_definitions import CHANNELS, Multiplicities
from analysis.kinematics import (calorimetric_energy, electron_kinematics,
                                 nucleon_kinetic_energy, polar_angle_deg)
from analysis.particle_detection import DetectedParticles
from analysis.pi0_reconstruction import count_reconstructed_pi0
from config import BRANCHES, CHUNK_SIZE, TREE_NAME

EVENT_VARIABLES = ("E_cal", "E_qe", "Q2", "nu", "p_e", "theta_e",
                   "p_N", "theta_N", "qel", "mec", "res", "dis")
_PROGRESS_INTERVAL = 2_000_000


def collect_channel_events(file_path, photon_threshold):
    """Return {channel key: {variable: numpy array}} for one photon threshold."""
    store = {ch.key: {var: [] for var in EVENT_VARIABLES} for ch in CHANNELS}
    n_processed = 0
    last_report = 0

    for chunk in uproot.iterate(f"{file_path}:{TREE_NAME}", BRANCHES, step_size=CHUNK_SIZE):
        _process_chunk(chunk, photon_threshold, store)

        n_processed += len(chunk)
        if n_processed - last_report >= _PROGRESS_INTERVAL:
            print(f"  processed {n_processed / 1e6:.1f}M events")
            last_report = n_processed
        del chunk
        gc.collect()

    return {key: {var: np.concatenate(parts) if parts else np.array([])
                  for var, parts in variables.items()}
            for key, variables in store.items()}


def _process_chunk(chunk, photon_threshold, store):
    beam_energy = chunk["Ev"].to_numpy()
    electron_energy = chunk["El"].to_numpy()
    cos_theta = chunk["cthl"].to_numpy()
    energy_transfer, theta_e, e_qe = electron_kinematics(beam_energy, electron_energy, cos_theta)

    pdg = chunk["pdgf"]
    px, py, pz = chunk["pxf"], chunk["pyf"], chunk["pzf"]
    momentum = np.sqrt(px**2 + py**2 + pz**2)

    detected = DetectedParticles(pdg, momentum, photon_threshold)
    n_pi0 = count_reconstructed_pi0(px, py, pz, momentum, detected.is_photon)
    multiplicities = Multiplicities(
        n_protons=detected.n_protons,
        n_neutrons=detected.n_neutrons,
        n_photons=detected.n_photons,
        zero_pion=(detected.n_charged_pions == 0) & (n_pi0 == 0),
    )

    kinetic = nucleon_kinetic_energy(momentum)
    e_cal = calorimetric_energy(
        electron_energy,
        ak.concatenate([kinetic[detected.is_proton], kinetic[detected.is_neutron]], axis=1),
    )

    event_level = {
        "E_cal": e_cal, "E_qe": e_qe, "Q2": chunk["Q2"].to_numpy(),
        "nu": energy_transfer, "p_e": electron_energy, "theta_e": theta_e,
        **{mode: chunk[mode].to_numpy().astype(bool) for mode in ("qel", "mec", "res", "dis")},
    }
    nucleon_momentum = {"proton": momentum[detected.is_proton], "neutron": momentum[detected.is_neutron]}
    nucleon_pz = {"proton": pz[detected.is_proton], "neutron": pz[detected.is_neutron]}

    for channel in CHANNELS:
        mask = channel.selection(multiplicities)
        if ak.sum(mask) == 0:
            continue
        p_lead, pz_lead = _leading_nucleon(nucleon_momentum[channel.leading_nucleon][mask],
                                           nucleon_pz[channel.leading_nucleon][mask],
                                           channel.leading_by_momentum)
        target = store[channel.key]
        for name, values in event_level.items():
            target[name].append(np.asarray(ak.to_numpy(values[mask])))
        target["p_N"].append(p_lead)
        target["theta_N"].append(polar_angle_deg(pz_lead, p_lead))


def _leading_nucleon(momentum, pz, by_momentum):
    """Momentum and pz of the leading nucleon (single nucleon, or the highest momentum one)."""
    if by_momentum:
        index = ak.argmax(momentum, axis=1, keepdims=True)
        momentum, pz = momentum[index], pz[index]
    return np.asarray(ak.flatten(momentum).to_numpy()), np.asarray(ak.flatten(pz).to_numpy())
