import uproot
import awkward as ak
import numpy as np
import hist

input_file_name = "../../../data/11_1000060120_EM_2_07052GeV_G18_02a_00_000_Q2_0_02.gst.root"
out_file_name = "mass_histograms.root"

# Photon detection threshold [GeV] in our electron experiments
PHOTON_THRESHOLD = 0.3


# 1. Histogram Setup 

# Creating the Two-Photon Invariant Mass histogram (100 bins, 0.0 to 0.4 GeV/c^2)
h_mass_gg = hist.Hist(
    hist.axis.Regular(100, 0.0, 0.4, name="mass", label="Two-Photon Invariant Mass M_{#gamma#gamma} [GeV/c^{2}]")
)


# 2. Iterate Over the File in Chunks (Vectorized Processing)

# Loading only the branches required for photon identification and kinematics
branches = ['cthf', 'pf', 'pdgf', 'pxf', 'pyf', 'pzf', 'Ef']

print("Starting vectorized processing in chunks for invariant mass...")
chunk_count = 0

for chunk in uproot.iterate(f"{input_file_name}:gst", expressions=branches, step_size="100 MB", library="ak"):
    chunk_count += 1
    
    # Particle Filtering 
    # Angular sanity check (must be <= 1.0), photon threshold and PDG code for photons (22)
    valid_angle = np.abs(chunk['cthf']) <= 1.0
    is_photon = valid_angle & (chunk['pf'] > PHOTON_THRESHOLD) & (chunk['pdgf'] == 22)

    # Gathering Photon Kinematics
    # Create a 3D awkward array containing only the photons for each event
    photons = ak.zip({
        "px": chunk['pxf'][is_photon],
        "py": chunk['pyf'][is_photon],
        "pz": chunk['pzf'][is_photon],
        "E":  chunk['Ef'][is_photon]
    })

    # Invariant Mass Reconstruction 
    # Create all possible pairs of photons within each event
    photon_pairs = ak.combinations(photons, 2, axis=1)
    
    # Split the pairs into photon 1 and photon 2
    ph1, ph2 = ak.unzip(photon_pairs)

    # Sum the energy and momentum components for each pair
    E_tot = ph1.E + ph2.E
    px_tot = ph1.px + ph2.px
    py_tot = ph1.py + ph2.py
    pz_tot = ph1.pz + ph2.pz

    # Calculate M^2 = E^2 - p^2
    p2_tot = px_tot**2 + py_tot**2 + pz_tot**2
    M2 = E_tot**2 - p2_tot

    # Filter out unphysical negative masses (M2 > 0)
    valid_mass = M2 > 0
    
    # Calculate the actual invariant mass M
    M = np.sqrt(M2[valid_mass])

    # Fill Histogram 
    # Flatten the array into a 1D list of valid masses and fill the histogram
    h_mass_gg.fill(ak.flatten(M))


# 3. Write Everything to a ROOT File

print(f"Finished processing all chunks. Writing to '{out_file_name}'...")

with uproot.recreate(out_file_name) as out_file:
    out_file["h_mass_gg"] = h_mass_gg

print("Done!")