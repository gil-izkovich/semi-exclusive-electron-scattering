"""Event yields and interaction-mode fractions per channel."""

import os

import numpy as np

from analysis.channel_definitions import CHANNELS

MODES = ("qel", "mec", "res", "dis")
_MODE_NAMES = {"qel": "QE", "mec": "MEC", "res": "RES", "dis": "DIS"}


def write_yield_summary(channel_events, beam_label, photon_mev, output_dir):
    """Print the yield table and save it as a CSV file. Return the CSV path."""
    csv_path = os.path.join(output_dir, f"yields_summary_{beam_label}_gamma{photon_mev}MeV.csv")
    header = ["Beam", "GammaThresh_MeV", "Topology", "Total"]
    for mode in MODES:
        header += [_MODE_NAMES[mode], f"{_MODE_NAMES[mode]}_pct"]

    print(f"\nYields ({beam_label}, photon threshold {photon_mev} MeV)")
    with open(csv_path, "w", encoding="utf-8") as csv_file:
        csv_file.write(",".join(header) + "\n")
        for channel in CHANNELS:
            events = channel_events[channel.key]
            total = len(events["E_cal"])
            row = [beam_label, str(photon_mev), channel.label, str(total)]
            printed = []
            for mode in MODES:
                count = int(np.sum(events[mode]))
                percent = 100.0 * count / total if total > 0 else 0.0
                row += [str(count), f"{percent:.2f}"]
                printed.append(f"{_MODE_NAMES[mode]} {percent:5.1f}%")
            csv_file.write(",".join(row) + "\n")
            print(f"  {channel.label:26s} total {total:10,d} | " + " | ".join(printed))
    return csv_path
