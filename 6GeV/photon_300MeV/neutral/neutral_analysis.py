import uproot
import awkward as ak
import numpy as np
import hist

input_file_name = "../../../data/11_1000060120_EM_5_98636GeV_G18_02a_00_000_Q2_0_4.gst.root"
out_file_name = "neutral_histograms.root"

# Photon detection threshold [GeV] in our electron experiments
PHOTON_THRESHOLD = 0.3

# Histogram upper edges for this beam: momentum and nu [GeV], Q2 [GeV2]
P_MAX = 6.0
Q2_MAX = 14.0

# Upper edge of the reconstructed energy histogram [GeV]: twice the beam energy
E_REC_MAX = 12.0

# Masses for the reconstructed energy [GeV], from PDG
M_E = 0.00051099895
M_PI0 = 0.1349768
# Average of the proton and neutron masses
M_N = 0.93891875434


def reconstructed_energy(E_e, px_e, py_e, pz_e, E_pi, px_pi, py_pi, pz_pi, m_pi):
    # Beam energy from the electron and pion, assuming a nucleon at rest and one
    # unmeasured outgoing nucleon (equation 2 in arXiv:1011.3572)
    dot = E_e * E_pi - (px_e * px_pi + py_e * py_pi + pz_e * pz_pi)
    numerator = M_E**2 + m_pi**2 - 2 * M_N * (E_e + E_pi) + 2 * dot
    denominator = 2 * (E_e + E_pi - pz_e - pz_pi - M_N)
    # A zero denominator gives inf or nan, which the histogram counts outside its range
    with np.errstate(divide="ignore", invalid="ignore"):
        return numerator / denominator


# 1. Histogram Setup

# Uproot automatically converts these hist objects into standard ROOT TH1D format
# when saving them to the final output file.
def create_hists(title_prefix):
    return {
        "p_meson": hist.Hist(hist.axis.Regular(120, 0.0, P_MAX, name="p", label=f"{title_prefix} - Meson Momentum [GeV/c]")),
        "theta_meson": hist.Hist(hist.axis.Regular(180, 0.0, 180.0, name="theta", label=f"{title_prefix} - Meson Angle [deg]")),
        "p_elec": hist.Hist(hist.axis.Regular(120, 0.0, P_MAX, name="pe", label=f"{title_prefix} - Electron Momentum [GeV/c]")),
        "theta_elec": hist.Hist(hist.axis.Regular(180, 0.0, 180.0, name="theta_e", label=f"{title_prefix} - Electron Angle [deg]")),
        "nu": hist.Hist(hist.axis.Regular(120, 0.0, P_MAX, name="nu", label=f"{title_prefix} - Energy Transfer (#nu) [GeV]")),
        "q2": hist.Hist(hist.axis.Regular(280, 0.0, Q2_MAX, name="q2", label=f"{title_prefix} - Q2 [GeV2]")),
        "modes": hist.Hist(hist.axis.Regular(5, 0.5, 5.5, name="modes", label=f"{title_prefix} - Interaction Modes (1=QE, 2=MEC, 3=RES, 4=DIS, 5=Other)"))
    }

hists = {"pi0": create_hists("1#pi^{0} X"), "k0":  create_hists("1K^{0} X")}

# The reconstructed energy assumes one unmeasured nucleon, so it is only for the pi0
hists["pi0"]["E_rec"] = hist.Hist(hist.axis.Regular(240, 0.0, E_REC_MAX, name="E_rec", label="Reconstructed Energy [GeV]"))


# 2. Iterate Over the File in Chunks to Prevent Memory Overload

branches = ['cthl', 'pl', 'Ev', 'El', 'qel', 'mec', 'res', 'dis', 'cthf', 'pf', 'pdgf', 'Q2', 'pxf', 'pyf', 'pzf', 'Ef', 'pxl', 'pyl', 'pzl']

print("Starting vectorized processing in chunks...")
chunk_count = 0

# step_size="100 MB" ensures that the RAM usage remains low and stable.
# The script loads a 100MB chunk, processes it, clears the memory, and moves on.
for chunk in uproot.iterate(f"{input_file_name}:gst", expressions=branches, step_size="100 MB", library="ak"):
    chunk_count += 1

    # Event Variables
    # Computed simultaneously for all events in the chunk (vectorized operations)
    theta_e_deg = np.arccos(chunk['cthl']) * 180.0 / np.pi
    nu = chunk['Ev'] - chunk['El']
    p_elec = chunk['pl']
    q2 = chunk['Q2']

    # Determine the interaction mode (1 to 5) using vectorized np.where conditions
    # np.where(condition, value_if_true, value_if_false)
    mode_bin = np.where(chunk['qel'], 1.0,
                 np.where(chunk['mec'], 2.0,
                   np.where(chunk['res'], 3.0,
                     np.where(chunk['dis'], 4.0, 5.0))))

    # Particle Filtering 
    # Apply the angular sanity check and the 150 MeV/c momentum threshold
    valid = (np.abs(chunk['cthf']) <= 1.0) & (chunk['pf'] > 0.15)
    pdg = chunk['pdgf']

    # Create boolean masks for each particle type based on their PDG codes
    is_k0 = valid & (np.abs(pdg) == 311)
    is_photon = (np.abs(chunk['cthf']) <= 1.0) & (chunk['pf'] > PHOTON_THRESHOLD) & (pdg == 22)

    # Invariant Mass Reconstruction for pi0

    photons = ak.zip({
        "px": chunk['pxf'][is_photon],
        "py": chunk['pyf'][is_photon],
        "pz": chunk['pzf'][is_photon],
        "E": chunk['Ef'][is_photon]
    })

    photon_pairs = ak.combinations(photons, 2, axis=1)
    ph1, ph2 = ak.unzip(photon_pairs)

    E_tot = ph1.E + ph2.E
    px_tot = ph1.px + ph2.px
    py_tot = ph1.py + ph2.py
    pz_tot = ph1.pz + ph2.pz

    # M^2 = E^2 - p^2
    p2_tot = px_tot**2 + py_tot**2 + pz_tot**2
    M2 = E_tot**2 - p2_tot
    M = np.sqrt(ak.where(M2 > 0, M2, 0)) 
    p_tot = np.sqrt(p2_tot)

    # pi0 Mass window (134.9-135.1 MeV): in this file every real pi0 photon pair
    # has a mass of 134.98 MeV, so a narrow window keeps them and little background
    in_window = (M > 0.1349) & (M < 0.1351)

    # Kinematics of every photon pair inside the window.
    # with 2 or more pairs the event is not counted
    all_pi0_p = p_tot[in_window]
    all_pi0_theta = np.arccos(pz_tot[in_window] / p_tot[in_window]) * 180.0 / np.pi

    # Count the number of specific particles in each event
    n_reco_pi0 = ak.sum(in_window, axis=1)
    n_k0  = ak.sum(is_k0, axis=1)

    # Gathering Kinematics for Neutral Kaons
    all_k0_p = chunk['pf'][is_k0]
    all_k0_theta = np.arccos(chunk['cthf'][is_k0]) * 180.0 / np.pi

    # Topology Definition and Histogram Filling
    # Exactly one meson of the selected type, any other particles are allowed
    topologies = {
        "pi0": {
            "mask": (n_reco_pi0 == 1),
            "p": all_pi0_p,
            "theta": all_pi0_theta,
            "E": E_tot[in_window],
            "px": px_tot[in_window],
            "py": py_tot[in_window],
            "pz": pz_tot[in_window]
        },
        "k0": {
            "mask": (n_k0 == 1),
            "p": all_k0_p,
            "theta": all_k0_theta
        }
    }

    for topo_name, rules in topologies.items():
        event_mask = rules["mask"]         # Which events passed the topology cut

        # Filter the arrays to keep only the relevant events
        q2_filtered = q2[event_mask]
        nu_filtered = nu[event_mask]
        pe_filtered = p_elec[event_mask]
        theta_e_filtered = theta_e_deg[event_mask]
        modes_filtered = mode_bin[event_mask]

        # Extract the kinematics directly from the prepared arrays in the rules dictionary
        p_meson = ak.flatten(rules["p"][event_mask])
        theta_meson = ak.flatten(rules["theta"][event_mask])

        # Fill the histograms for the current chunk (fully vectorized)
        hists[topo_name]["q2"].fill(q2_filtered)
        hists[topo_name]["nu"].fill(nu_filtered)
        hists[topo_name]["p_elec"].fill(pe_filtered)
        hists[topo_name]["theta_elec"].fill(theta_e_filtered)
        hists[topo_name]["modes"].fill(modes_filtered)
        hists[topo_name]["p_meson"].fill(p_meson)
        hists[topo_name]["theta_meson"].fill(theta_meson)

        if "E_rec" in hists[topo_name]:
            e_rec = reconstructed_energy(
                chunk['El'][event_mask], chunk['pxl'][event_mask], chunk['pyl'][event_mask], chunk['pzl'][event_mask],
                ak.flatten(rules["E"][event_mask]), ak.flatten(rules["px"][event_mask]),
                ak.flatten(rules["py"][event_mask]), ak.flatten(rules["pz"][event_mask]),
                M_PI0)
            hists[topo_name]["E_rec"].fill(e_rec)

# 3. Write Everything to a ROOT File

# Every selected event must be in the reconstructed energy histogram, in or out of range
for topo_name, topo_hists in hists.items():
    if "E_rec" in topo_hists and topo_hists["E_rec"].sum(flow=True) != topo_hists["q2"].sum(flow=True):
        raise ValueError(f"{topo_name}: E_rec does not contain every selected event")

print(f"Finished processing all chunks. Writing to '{out_file_name}'...")

# uproot.recreate opens the file and converts our 'hist' objects into ROOT TH1D histograms
with uproot.recreate(out_file_name) as out_file:
    for topo_name, topo_hists in hists.items():
        for hist_key, h in topo_hists.items():
            out_file[f"{topo_name}_{hist_key}"] = h

print("Done!")