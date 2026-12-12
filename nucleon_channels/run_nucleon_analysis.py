"""Nucleon channel analysis of e-GENIE electron-scattering samples.

Usage:
    python run_nucleon_analysis.py sample_4GeV.gst.root [more files ...] [--output-dir DIR] [--no-plots]

For every input file and photon threshold, writes to
<output-dir>/results_<beam>_gamma<threshold>MeV/ the yield table (CSV) and the figures.
"""

import argparse
import os

from analysis.beam_info import read_beam_energy
from analysis.channel_definitions import CHANNELS_BY_KEY
from analysis.event_loop import collect_channel_events
from analysis.yield_summary import write_yield_summary
from config import PHOTON_ENERGY_THRESHOLDS
from plotting.figure_set import make_all_figures


def analyze_file(file_path, output_root, make_plots):
    beam_label, beam_energy = read_beam_energy(file_path)

    for photon_threshold in PHOTON_ENERGY_THRESHOLDS:
        photon_mev = int(round(photon_threshold * 1000))
        output_dir = os.path.join(output_root, f"results_{beam_label}_gamma{photon_mev}MeV")
        os.makedirs(output_dir, exist_ok=True)

        print(f"\n{beam_label} (E_beam = {beam_energy:.5f} GeV), photon threshold {photon_mev} MeV")
        channel_events = collect_channel_events(file_path, photon_threshold)
        write_yield_summary(channel_events, beam_label, photon_mev, output_dir)
        if make_plots:
            make_all_figures(channel_events, CHANNELS_BY_KEY, beam_label, beam_energy,
                                photon_mev, output_dir)
        print(f"Results saved in {output_dir}/")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("files", nargs="+", help="e-GENIE .gst.root files")
    parser.add_argument("--output-dir", default=".", help="parent directory of the results folders")
    parser.add_argument("--no-plots", action="store_true", help="write only the yield tables")
    args = parser.parse_args()

    for file_path in args.files:
        if not os.path.exists(file_path):
            print(f"File not found: {file_path}")
            continue
        analyze_file(file_path, args.output_dir, make_plots=not args.no_plots)


if __name__ == "__main__":
    main()
