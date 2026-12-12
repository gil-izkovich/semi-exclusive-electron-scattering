import ROOT

# Enable batch mode to suppress GUI windows
ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)

INPUT_FILENAME = "mass_zoom_histograms.root"
OUTPUT_FILENAME = "mass_zoom.png"
PI0_MASS = 0.13498  # GeV/c^2

# Mass windows to compare: (panel title, low edge, high edge, color)
WINDOWS = [
    ("135 - 137 MeV", 0.135, 0.137, ROOT.kRed + 1),
    ("134.9 - 135.1 MeV", 0.1349, 0.1351, ROOT.kGreen + 2),
]


def draw_window_comparison():
    in_file = ROOT.TFile.Open(INPUT_FILENAME, "READ")
    if not in_file or in_file.IsZombie():
        raise FileNotFoundError(f"Error: Could not open '{INPUT_FILENAME}'.")
    base = in_file.Get("h_mass_zoom")

    # The y-axis follows the data: the background per bin differs a lot between runs
    y_min = 0.5
    y_max = base.GetMaximum() * 20

    canvas = ROOT.TCanvas("c_windows", "pi0 Mass Window Comparison", 1400, 1100)
    canvas.Divide(1, 2)

    # Persistent container preventing premature garbage collection of drawn objects
    garbage_collector = []

    for pad_idx, (title, low, high, color) in enumerate(WINDOWS, start=1):
        pad = canvas.cd(pad_idx)
        pad.SetLogy()
        pad.SetLeftMargin(0.09)
        pad.SetRightMargin(0.03)
        pad.SetBottomMargin(0.13)
        pad.SetTopMargin(0.09)

        # All photon pairs in grey
        h_all = base.Clone(f"all_{pad_idx}")
        garbage_collector.append(h_all)
        h_all.SetTitle(f"{title}, 6 GeV beam, photon threshold 300 MeV")
        h_all.SetLineColor(ROOT.kGray + 2)
        h_all.GetXaxis().SetTitle("M_{#gamma#gamma} [GeV/c^{2}]")
        h_all.GetYaxis().SetTitle("Photon pairs")
        h_all.GetXaxis().SetTitleSize(0.05)
        h_all.GetYaxis().SetTitleSize(0.05)
        h_all.GetXaxis().SetLabelSize(0.045)
        h_all.GetYaxis().SetLabelSize(0.045)
        h_all.GetYaxis().SetTitleOffset(0.85)
        h_all.SetMinimum(y_min)
        h_all.SetMaximum(y_max)
        h_all.Draw("HIST")

        # Pairs inside the window, filled with the window color
        h_kept = base.Clone(f"kept_{pad_idx}")
        garbage_collector.append(h_kept)
        for b in range(1, h_kept.GetNbinsX() + 1):
            if not low < h_kept.GetXaxis().GetBinCenter(b) < high:
                h_kept.SetBinContent(b, 0)
        h_kept.SetFillColorAlpha(color, 0.45)
        h_kept.SetLineColor(color)
        h_kept.SetLineWidth(2)
        h_kept.Draw("HIST SAME")

        # pi0 mass marker
        line = ROOT.TLine(PI0_MASS, y_min, PI0_MASS, y_max)
        line.SetLineColor(ROOT.kBlue)
        line.SetLineStyle(2)
        line.SetLineWidth(2)
        line.Draw()
        garbage_collector.append(line)
        label = ROOT.TLatex(0.1332, y_max * 0.3, "#pi^{0} mass 134.98 MeV")
        label.SetTextColor(ROOT.kBlue)
        label.SetTextSize(0.045)
        label.Draw()
        garbage_collector.append(label)

    canvas.SaveAs(OUTPUT_FILENAME)
    print(f"[SUCCESS] Generated: {OUTPUT_FILENAME}")
    in_file.Close()


draw_window_comparison()
