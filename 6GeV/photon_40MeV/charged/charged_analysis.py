import uproot
import awkward as ak
import numpy as np
import hist

input_file_name = "../../../data/11_1000060120_EM_5_98636GeV_G18_02a_00_000_Q2_0_4.gst.root"
out_file_name = "charged_histograms.root"

# Photon detection threshold [GeV] 
PHOTON_THRESHOLD = 0.04

# Histogram upper edges for this beam: momentum and nu [GeV], Q2 [GeV2]
P_MAX = 6.0
Q2_MAX = 14.0

# Upper edge of the reconstructed energy histogram [GeV]: twice the beam energy
E_REC_MAX = 12.0

# Masses for the reconstructed energy [GeV], from PDG
M_E = 0.00051099895
M_PI = 0.13957039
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

hists = {
    "pip": create_hists("1#pi^{+} X"),
    "pim": create_hists("1#pi^{-} X"),
    "kp":  create_hists("1K^{+} X"),
    "km":  create_hists("1K^{-} X")
}

# The reconstructed energy assumes one unmeasured nucleon, so it is only for the pions
hists["pip"]["E_rec"] = hist.Hist(hist.axis.Regular(240, 0.0, E_REC_MAX, name="E_rec", label="Reconstructed Energy [GeV]"))
hists["pim"]["E_rec"] = hist.Hist(hist.axis.Regular(240, 0.0, E_REC_MAX, name="E_rec", label="Reconstructed Energy [GeV]"))


# 2. Iterate Over the File in Chunks to Prevent Memory Overload

branches = ['cthl', 'pl', 'Ev', 'El', 'qel', 'mec', 'res', 'dis', 'cthf', 'pf', 'pdgf', 'Q2', 'pxl', 'pyl', 'pzl', 'pxf', 'pyf', 'pzf', 'Ef']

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
    mode_bin = np.where(chunk['qel'], 1.0,
                 np.where(chunk['mec'], 2.0,
                   np.where(chunk['res'], 3.0,
                     np.where(chunk['dis'], 4.0, 5.0))))

    # Particle Filtering 
    # Apply the angular sanity check and the 150 MeV/c momentum threshold
    valid = (np.abs(chunk['cthf']) <= 1.0) & (chunk['pf'] > 0.15)
    pdg = chunk['pdgf']

    # Create boolean masks for each particle type based on their PDG codes
    is_pip = valid & (pdg == 211)
    is_pim = valid & (pdg == -211)
    is_kp  = valid & (pdg == 321)
    is_km  = valid & (pdg == -321)
    # Photons use their own detection threshold instead of the 150 MeV/c meson cut
    is_photon = (np.abs(chunk['cthf']) <= 1.0) & (chunk['pf'] > PHOTON_THRESHOLD) & (pdg == 22)

    # Count the number of specific particles in each event
    # axis=1 tells Awkward to sum the booleans within each individual event
    n_pip = ak.sum(is_pip, axis=1)
    n_pim = ak.sum(is_pim, axis=1)
    n_kp  = ak.sum(is_kp, axis=1)
    n_km  = ak.sum(is_km, axis=1)
    n_photon = ak.sum(is_photon, axis=1)

    # Topology Definition and Histogram Filling
    # Exactly one meson of the selected type, any other particles are allowed
    # (opposite charge meson, K0...).
    # Charged pions also require no photons above the photon threshold
    topologies = {
        "pip": {"mask": (n_pip == 1) & (n_photon == 0), "particle_mask": is_pip},
        "pim": {"mask": (n_pim == 1) & (n_photon == 0), "particle_mask": is_pim},
        "kp":  {"mask": (n_kp == 1),  "particle_mask": is_kp},
        "km":  {"mask": (n_km == 1),  "particle_mask": is_km}
    }

    for topo_name, rules in topologies.items():
        event_mask = rules["mask"]  # Which events passed the topology cut
        part_mask = rules["particle_mask"] 

        # Filter the arrays to keep only the relevant events
        q2_filtered = q2[event_mask]
        nu_filtered = nu[event_mask]
        pe_filtered = p_elec[event_mask]
        theta_e_filtered = theta_e_deg[event_mask]
        modes_filtered = mode_bin[event_mask]

        # Extract the kinematics of the specific meson
        # ak.flatten converts the jagged array structure into one list
        p_meson = ak.flatten(chunk['pf'][event_mask][part_mask[event_mask]])
        theta_meson = ak.flatten(np.arccos(chunk['cthf'][event_mask][part_mask[event_mask]]) * 180.0 / np.pi)

        # Fill the histograms for the current chunk (fully vectorized)
        hists[topo_name]["q2"].fill(q2_filtered)
        hists[topo_name]["nu"].fill(nu_filtered)
        hists[topo_name]["p_elec"].fill(pe_filtered)
        hists[topo_name]["theta_elec"].fill(theta_e_filtered)
        hists[topo_name]["modes"].fill(modes_filtered)
        hists[topo_name]["p_meson"].fill(p_meson)
        hists[topo_name]["theta_meson"].fill(theta_meson)

        if "E_rec" in hists[topo_name]:
            pion_mask = part_mask[event_mask]
            e_rec = reconstructed_energy(
                chunk['El'][event_mask], chunk['pxl'][event_mask], chunk['pyl'][event_mask], chunk['pzl'][event_mask],
                ak.flatten(chunk['Ef'][event_mask][pion_mask]), ak.flatten(chunk['pxf'][event_mask][pion_mask]),
                ak.flatten(chunk['pyf'][event_mask][pion_mask]), ak.flatten(chunk['pzf'][event_mask][pion_mask]),
                M_PI)
            hists[topo_name]["E_rec"].fill(e_rec)

# ==============================================================================
# 3. Write Everything to a ROOT File
# ==============================================================================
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