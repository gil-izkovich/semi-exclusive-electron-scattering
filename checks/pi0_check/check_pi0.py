import uproot
import awkward as ak
import numpy as np

# Check that the 6GeV GENIE file has no final-state pi0 (PDG 111) that passes
# the same particle cuts as charged_analysis.py. The two-photon pi0 reconstruction assumes
# there are none.

# 1. Settings

# The local copy of the input file, in the repo's data/ folder
input_file_name = "../../data/11_1000060120_EM_5_98636GeV_G18_02a_00_000_Q2_0_4.gst.root"

# Same cuts as charged_analysis.py: momentum above 150 MeV/c and a valid angle (|cos(theta)| <= 1)
p_min = 0.15  # GeV/c

# Set to a number (e.g. 1) to read only that many chunks, for a quick test run.
# None means read the whole file.
max_chunks = None

# Only the branches this check needs: event number, particle PDG code, momentum, cos(theta)
branches = ['iev', 'pdgf', 'pf', 'cthf']


# 2. Count the pi0s in one chunk of events

def count_pi0_in_chunk(chunk):
    # Same "valid" mask as charged_analysis.py
    valid = (np.abs(chunk['cthf']) <= 1.0) & (chunk['pf'] > p_min)
    is_pi0 = valid & (chunk['pdgf'] == 111)

    # Number of pi0s in each event (axis=1 sums within each event)
    n_pi0_per_event = ak.sum(is_pi0, axis=1)
    event_has_pi0 = n_pi0_per_event > 0

    return {
        "n_pi0": int(ak.sum(n_pi0_per_event)),
        "n_events_with_pi0": int(ak.sum(event_has_pi0)),
        "event_ids": ak.to_list(chunk['iev'][event_has_pi0]),
    }


# 3. Go over the whole file in chunks, add up the counts and print the result

def run_check(input_file_name, max_chunks=None):
    total_events = uproot.open(f"{input_file_name}:gst").num_entries

    n_events_read = 0
    n_pi0 = 0
    n_events_with_pi0 = 0
    event_ids = []  # the first 20 event numbers that have a pi0

    chunk_count = 0
    for chunk in uproot.iterate(f"{input_file_name}:gst", expressions=branches, step_size="100 MB", library="ak"):
        if max_chunks is not None and chunk_count >= max_chunks:
            break
        chunk_count += 1

        counts = count_pi0_in_chunk(chunk)
        n_events_read += len(chunk)
        n_pi0 += counts["n_pi0"]
        n_events_with_pi0 += counts["n_events_with_pi0"]
        event_ids += counts["event_ids"][:20 - len(event_ids)]
        print(f"chunk {chunk_count}: {n_events_read} / {total_events} events read, {n_pi0} pi0 so far")

    print(f"Events read: {n_events_read} / {total_events}")
    print(f"Final-state pi0 with p > 150 MeV/c and |cthf| <= 1: {n_pi0} particles in {n_events_with_pi0} events")
    print(f"First event numbers with a pi0: {event_ids if event_ids else 'none'}")

    # FAIL if any pi0 was found. If none was found but part of the file was
    # skipped, we can't say PASS.
    if n_pi0 > 0:
        verdict = "FAIL"
    elif n_events_read < total_events:
        verdict = "INCOMPLETE (not all events were read)"
    else:
        verdict = "PASS (no final-state pi0 passes the analysis cuts)"
    print(f"VERDICT: {verdict}")
    return verdict


# 4. Run the check
# True only when this file is run directly
if __name__ == "__main__":
    run_check(input_file_name, max_chunks)
