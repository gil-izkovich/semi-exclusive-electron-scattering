"""Analysis configuration: detection thresholds, constants and file layout."""

# Detection thresholds
NUCLEON_MOMENTUM_THRESHOLD = 0.250        # GeV/c, protons and neutrons
CHARGED_PION_MOMENTUM_THRESHOLD = 0.150   # GeV/c
PHOTON_ENERGY_THRESHOLDS = (0.300, 0.040) # GeV, analysis is repeated for each

# pi0 reconstruction: invariant-mass window of a photon pair
PI0_MASS_WINDOW = (0.1349, 0.1351)        # GeV/c^2

# Constants
NUCLEON_MASS = 0.93827                    # GeV/c^2

# Beam energies of the e-GENIE samples: label -> energy [GeV]
BEAM_ENERGIES = {"2GeV": 2.07, "4GeV": 4.03, "6GeV": 5.99}
BEAM_ENERGY_TOLERANCE = 0.15              # GeV

# Input
TREE_NAME = "gst"
CHUNK_SIZE = 200_000                      # events per chunk
BRANCHES = [
    "Ev", "El", "Q2", "cthl",
    "pdgf", "pxf", "pyf", "pzf",
    "qel", "mec", "res", "dis",
]

# Energy axis range of the reconstructed-energy plots [GeV]
ENERGY_RANGE_BELOW_BEAM = 1.5
ENERGY_RANGE_ABOVE_BEAM = 0.25

# Plot resolution
FIGURE_DPI = 300
