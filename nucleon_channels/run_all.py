"""Run the complete analysis on a data file, or on every .root file in a directory.

Produces, for each beam energy and both photon thresholds, the yield tables, the
kinematic and reconstructed-energy comparisons, the photon-veto comparisons and the
interaction-mode decompositions.

Usage:
    python run_all.py <file.root | directory> [--output-dir results]
"""

import argparse
import glob
import os

from run_nucleon_analysis import analyze_file


def find_input_files(path):
    if os.path.isdir(path):
        return sorted(glob.glob(os.path.join(path, "*.root")))
    return [path] if os.path.exists(path) else []


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("input", help="e-GENIE .gst.root file or a directory containing such files")
    parser.add_argument("--output-dir", default="results", help="output directory (default: results)")
    args = parser.parse_args()

    files = find_input_files(args.input)
    if not files:
        raise SystemExit(f"No input files found: {args.input}")

    for file_path in files:
        print(f"\nInput: {file_path}")
        analyze_file(file_path, args.output_dir, make_plots=True)


if __name__ == "__main__":
    main()
