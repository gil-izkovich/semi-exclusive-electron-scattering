# Semi-Exclusive Channels in Electron–Carbon Scattering with GENIE

Analysis code and results for a simulation study of electron scattering on carbon-12.

We used events simulated with the electron-scattering mode of the GENIE event generator (tune `G18_02a_00_000`) at beam energies of 2.07, 4.03 and 5.99 GeV. A particle is counted only if it passes a detection threshold, and every analysis is done with a photon threshold of 300 MeV (electron experiments) and of 40 MeV (neutrino experiments). The meson part compares channels with one detected π⁺, π⁻, π⁰, K⁺, K⁻ or K⁰ and reconstructs the beam energy in the pion channels. The nucleon part compares pionless channels with one proton or one neutron, with and without a photon veto, and reconstructs the beam energy from the electron and the nucleons. The code makes the histograms and all the figures of the paper.

## Requirements

Python 3 with uproot, awkward, numpy, hist and matplotlib (versions in `requirements.txt`). The meson plot scripts also need PyROOT. We used ROOT from the `root-framework` snap and ran these scripts with `root-framework.pyroot <script>`.

The three GENIE input files (about 19 GB) are not in the repository.

Meson part: every run folder has its own copy of the scripts, with the input file, photon threshold and axis ranges of that run written at the top. Run them from inside the folder, for example:

```
cd 4GeV/photon_300MeV/charged
python3 charged_analysis.py
root-framework.pyroot charged_plot.py
```

Nucleon part: run once from the `nucleon_channels` folder. It reads all three files and runs both photon thresholds:

```
cd nucleon_channels
python3 run_all.py <folder with the GENIE files> --output-dir results
```

## Folders

| Folder | Content |
|---|---|
| `<beam>GeV/photon_<threshold>MeV/` | Meson part, one folder per beam energy (2, 4, 6 GeV) and photon threshold (300, 40 MeV) |
| `<beam>GeV/photon_<threshold>MeV/charged/` | π⁺, π⁻, K⁺ and K⁻ channels |
| `<beam>GeV/photon_<threshold>MeV/neutral/` | π⁰ and K⁰ channels |
| `<beam>GeV/photon_<threshold>MeV/photon_mass/` | Invariant mass of photon pairs |
| `<beam>GeV/erec_comparison/` | Reconstructed energy of the pion channels at both thresholds |
| `nucleon_channels/` | Nucleon part: code in `analysis/` and `plotting/`, results in `results/` |
| `checks/pi0_check/` | Check that the input files have no final-state π⁰ |

## Scripts

### Meson part

The scripts are the same in every run folder, only the settings at the top change.

| Script | What it does | Input | Output | In the paper |
|---|---|---|---|---|
| `charged_analysis.py` | Applies the detection thresholds, selects events with exactly one detected π⁺, π⁻, K⁺ or K⁻ (photon veto for π⁺ and π⁻) and fills histograms of the meson and electron momentum and angle, ν, Q², interaction mode and reconstructed energy (pions only) | GENIE file | `charged_histograms.root` | |
| `charged_plot.py` | Draws π⁺ vs K⁺ and π⁻ vs K⁻ | `charged_histograms.root` | `charged_positive_mesons.png`, `charged_negative_mesons.png`, `charged_erec.png`, and the four-panel `*_report.png` versions | Figs. 3-5 |
| `neutral_analysis.py` | Reconstructs π⁰ from pairs of detected photons (mass 134.9–135.1 MeV/c²), selects events with exactly one π⁰ or one K⁰ and fills the same histograms | GENIE file | `neutral_histograms.root` | |
| `neutral_plot.py` | Draws π⁰ vs K⁰ | `neutral_histograms.root` | `neutral_mesons.png`, `neutral_erec.png`, `neutral_mesons_report.png` | Figs. 6-7 |
| `mass_analysis.py` | Invariant mass of every pair of detected photons | GENIE file | `mass_histograms.root` | |
| `mass_plot.py` | Draws the invariant mass | `mass_histograms.root` | `mass.png`, `mass_report.png` | Fig. 2 |
| `mass_zoom_analysis.py`, `mass_zoom_plot.py` | Same, zoomed on 133–137 MeV/c² | GENIE file | `mass_zoom_histograms.root`, `mass_zoom.png` | |
| `erec_comparison_plot.py` | Reconstructed energy of π± and π⁰ at 300 and 40 MeV in one row of four panels | `charged_histograms.root` and `neutral_histograms.root` of both thresholds of that beam | `erec_comparison.png` | Fig. 8 |
| `check_pi0.py` | Counts final-state π⁰ in the 5.99 GeV file (the answer is zero) | GENIE file | printed count | |

### Nucleon part (`nucleon_channels/`)

| Script | What it does | Input | Output | In the paper |
|---|---|---|---|---|
| `run_all.py` | Runs the whole nucleon analysis on one file or on every `.root` file in a folder, for both photon thresholds | GENIE files | `results/results_<beam>_gamma<threshold>MeV/` | Figs. 9-15 |
| `run_nucleon_analysis.py` | The same for a list of files, with the option `--no-plots` to write only the tables | GENIE files | same | |
| `config.py` | Detection thresholds, π⁰ mass window, nucleon mass and input branches | | | |
| `analysis/particle_detection.py` | Detection thresholds and number of detected protons, neutrons, charged pions and photons | | | |
| `analysis/pi0_reconstruction.py` | Counts π⁰ from pairs of detected photons | | | |
| `analysis/channel_definitions.py` | The six nucleon channels: 1p0n0π, 1n0p0π, 1p0n0π0γ, 1n0p0π0γ, 1pXn0π0γ, 0pXn0π0γ | | | |
| `analysis/kinematics.py` | ν, electron angle, E_QE, nucleon kinetic energy, E_cal | | | |
| `analysis/event_loop.py` | Reads the file in chunks and keeps the variables of every selected event | | | |
| `analysis/beam_info.py` | Reads the beam energy from the file | | | |
| `analysis/yield_summary.py` | Number of events per channel and QE, MEC, RES and DIS fractions | | `yields_summary_*.csv` | |
| `plotting/kinematics_panel.py` | Electron and leading nucleon variables of two channels | | `Kinematics_*.png` | Figs. 9, 11, 13 |
| `plotting/reconstructed_energy_panel.py` | E_cal and E_QE of two channels | | `Energies_*.png` | Figs. 10, 12, 14 |
| `plotting/interaction_composition_panel.py` | One channel split by interaction mode | | `Comp_*.png` | Fig. 15 |
| `plotting/photon_veto_comparison_panel.py` | One channel before and after the photon veto | | `VetoEffect_*.png` | |
| `plotting/figure_set.py`, `plotting/plot_common.py` | List of figures, file names, labels and ranges | | | |

The nucleon figures in the paper are the 4.03 GeV, 300 MeV files in `results/results_4GeV_gamma300MeV/`, with the title line cut off: `Kinematics_NoVeto`, `Energies_NoVeto` (Figs. 9-10), `Kinematics_StrictVeto`, `Energies_StrictVeto` (Figs. 11-12), `Kinematics_XnVeto`, `Energies_XnVeto` (Figs. 13-14) and `Comp_Xn_1p` (Fig. 15).

## Order

1. In every run folder: the `*_analysis.py` scripts, then the `*_plot.py` scripts.
2. `erec_comparison_plot.py` in each `<beam>GeV/erec_comparison/` (needs the charged and neutral histograms of both thresholds).
3. `run_all.py` in `nucleon_channels/`.
