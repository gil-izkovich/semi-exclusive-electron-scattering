import uproot
import awkward as ak
import numpy as np
import hist

input_file_name = "../../../data/11_1000060120_EM_2_07052GeV_G18_02a_00_000_Q2_0_02.gst.root"
out_file_name = "mass_zoom_histograms.root"

# Photon detection threshold [GeV] in our electron experiments
PHOTON_THRESHOLD = 0.3


# 1. Histogram Setup

# Zoom on the pi0 mass: 133 to 137 MeV in 80 bins (0.05 MeV per bin)
h_mass_zoom = hist.Hist(
    hist.axis.Regular(80, 0.133, 0.137, name="mass", label="Two-Photon Invariant Mass M_{#gamma#gamma} [GeV/c^{2}]")
)


# 2. Iterate Over the File in Chunks (Vectorized Processing)

branches = ['cthf', 'pf', 'pdgf', 'pxf', 'pyf', 'pzf', 'Ef']

print("Starting vectorized processing in chunks for zoomed invariant mass...")

for chunk in uproot.iterate(f"{input_file_name}:gst", expressions=branches, step_size="100 MB", library="ak"):

    # Same photon selection as neutral_analysis.py: valid angle and the photon threshold
    is_photon = (np.abs(chunk['cthf']) <= 1.0) & (chunk['pf'] > PHOTON_THRESHOLD) & (chunk['pdgf'] == 22)

    photons = ak.zip({
        "px": chunk['pxf'][is_photon],
        "py": chunk['pyf'][is_photon],
        "pz": chunk['pzf'][is_photon],
        "E":  chunk['Ef'][is_photon]
    })

    # All photon pairs in each event
    ph1, ph2 = ak.unzip(ak.combinations(photons, 2, axis=1))

    # M^2 = E^2 - p^2
    M2 = (ph1.E + ph2.E)**2 - (ph1.px + ph2.px)**2 - (ph1.py + ph2.py)**2 - (ph1.pz + ph2.pz)**2
    M = np.sqrt(ak.where(M2 > 0, M2, 0))

    h_mass_zoom.fill(ak.flatten(M))


# 3. Write Everything to a ROOT File

print(f"Finished processing all chunks. Writing to '{out_file_name}'...")

with uproot.recreate(out_file_name) as out_file:
    out_file["h_mass_zoom"] = h_mass_zoom

print("Done!")
