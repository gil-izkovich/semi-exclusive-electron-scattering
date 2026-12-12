import ROOT

# Enable batch mode to suppress GUI windows
ROOT.gROOT.SetBatch(True)

# Remove the statistics box across all plots
ROOT.gStyle.SetOptStat(0)

# No histogram titles: the panels are identified by their labels (a)-(d) and the figure caption
ROOT.gStyle.SetOptTitle(0)

# Write large counts as a short number with x10^3 above the axis, the same in every panel
ROOT.TGaxis.SetMaxDigits(3)


# 1. Styling configurations

# True beam energy [GeV]
BEAM_ENERGY = 4.02962

# How far the reconstructed energy axis is drawn [GeV]
E_REC_PLOT_MAX = 1.5 * BEAM_ENERGY

CHARGED = {"file": "charged/charged_histograms.root", "channels": [
    {"prefix": "pip", "title": "1#pi^{+} X", "color": ROOT.kBlack},
    {"prefix": "pim", "title": "1#pi^{-} X", "color": ROOT.kRed + 1},
]}
NEUTRAL = {"file": "neutral/neutral_histograms.root", "channels": [
    {"prefix": "pi0", "title": "1#pi^{0} X", "color": ROOT.kMagenta + 2},
]}

# One row, in the order of the figure caption: charged pions at 300 and 40 MeV, then the neutral pion at 300 and 40 MeV.
# The legend is drawn in the first panel of each pion type.
PANELS = [
    {"rows": CHARGED, "folder": "../photon_300MeV", "legend": True},
    {"rows": CHARGED, "folder": "../photon_40MeV", "legend": False},
    {"rows": NEUTRAL, "folder": "../photon_300MeV", "legend": True},
    {"rows": NEUTRAL, "folder": "../photon_40MeV", "legend": False},
]

OUTPUT_FILENAME = "erec_comparison.png"


# 2. Figure: one row of four panels, the same layout as the meson report figures

def draw_erec_comparison():
  canvas = ROOT.TCanvas("c_erec_comparison", "Reconstructed energy, photon thresholds 300 and 40 MeV", 2400, 700)
  canvas.Divide(4, 1)

  # Persistent container preventing premature garbage collection of drawn objects
  garbage_collector = []

  for pad_idx, panel in enumerate(PANELS, start=1):
    pad = canvas.cd(pad_idx)
    pad.SetLeftMargin(0.19)
    pad.SetRightMargin(0.03)
    # Room above the axis for the x10^3 that ROOT writes there
    pad.SetTopMargin(0.09)
    pad.SetBottomMargin(0.19)

    path = f"{panel['folder']}/{panel['rows']['file']}"
    in_file = ROOT.TFile.Open(path, "READ")
    if not in_file or in_file.IsZombie():
      raise FileNotFoundError(f"Error: Could not open '{path}'.")
    garbage_collector.append(in_file)

    channels = panel["rows"]["channels"]
    max_val = max(in_file.Get(f"{ch['prefix']}_E_rec").GetMaximum() for ch in channels)
    # Headroom above the peak for the panel label and the legend
    y_max = max_val * 1.55

    clones = []
    for idx, ch in enumerate(channels):
      h = in_file.Get(f"{ch['prefix']}_E_rec").Clone(f"clone_{ch['prefix']}_{pad_idx}")
      h.SetDirectory(0)
      garbage_collector.append(h)
      clones.append((h, ch))

      h.SetLineColor(ch["color"])
      h.SetLineWidth(2)
      h.SetFillStyle(0)
      h.GetXaxis().SetTitle("E_{rec} [GeV]")
      h.GetYaxis().SetTitle("Events")
      h.GetXaxis().SetTitleSize(0.07)
      h.GetYaxis().SetTitleSize(0.07)
      h.GetXaxis().SetLabelSize(0.06)
      h.GetYaxis().SetLabelSize(0.06)
      h.GetXaxis().SetTitleOffset(1.1)
      h.GetYaxis().SetTitleOffset(1.35)
      h.GetXaxis().SetNdivisions(506)
      h.GetXaxis().SetRangeUser(0.0, E_REC_PLOT_MAX)
      h.SetMinimum(0.0)
      h.SetMaximum(y_max)
      h.Draw("hist" if idx == 0 else "hist same")

    # True beam energy, drawn up to the peak region only so it stays clear of the legend
    line = ROOT.TLine(BEAM_ENERGY, 0.0, BEAM_ENERGY, max_val * 1.1)
    line.SetLineColor(ROOT.kBlue)
    line.SetLineStyle(2)
    line.SetLineWidth(2)
    line.Draw()
    garbage_collector.append(line)

    # Panel label, top left, as in the meson report figures
    label = ROOT.TLatex(0.27, 0.83, f"({'abcd'[pad_idx - 1]})")
    label.SetNDC()
    label.SetTextSize(0.075)
    label.Draw()
    garbage_collector.append(label)

    if panel["legend"]:
      # The dashed beam-energy line is explained in the figure caption, not in the legend
      n_entries = len(clones)
      legend = ROOT.TLegend(0.60, 0.89 - 0.08 * n_entries, 0.96, 0.89)
      legend.SetBorderSize(1)
      legend.SetFillColor(ROOT.kWhite)
      legend.SetTextSize(0.06)
      for h, ch in clones:
        legend.AddEntry(h, ch["title"], "l")
      legend.Draw()
      garbage_collector.append(legend)

  canvas.SaveAs(OUTPUT_FILENAME)
  print(f"[SUCCESS] Generated: {OUTPUT_FILENAME}")


# 3. Main Execution

draw_erec_comparison()
