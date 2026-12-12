import ROOT

# Enable batch mode to suppress GUI windows 
ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)

# Output without a title, for the paper
REPORT_FILENAME = "mass_report.png"

def draw_invariant_mass(input_filename="mass_histograms.root", output_filename="mass.png"):
    in_file = ROOT.TFile.Open(input_filename, "READ")
    if not in_file or in_file.IsZombie():
        print(f"Error: Could not open '{input_filename}'.")
        return

    h_mass = in_file.Get("h_mass_gg")
    if not h_mass:
        print("Error: Histogram 'h_mass_gg' not found in file.")
        in_file.Close()
        return

    canvas = ROOT.TCanvas("c_mass", "Invariant Mass Distribution", 800, 600)
    
    canvas.SetLeftMargin(0.18)
    canvas.SetRightMargin(0.08)
    canvas.SetBottomMargin(0.15) 

    h_mass.SetLineColor(ROOT.kBlue + 1)
    h_mass.SetLineWidth(2)
    h_mass.SetFillColorAlpha(ROOT.kBlue, 0.15)
    
    h_mass.GetXaxis().SetTitle("M_{#gamma#gamma} [GeV/c^{2}]")
    h_mass.GetYaxis().SetTitle("Photon pairs")
    h_mass.SetTitle("Two-Photon Invariant Mass, 6 GeV beam, photon threshold 300 MeV")
    
    h_mass.GetXaxis().SetTitleSize(0.05)
    h_mass.GetYaxis().SetTitleSize(0.05)
    h_mass.GetXaxis().SetLabelSize(0.04)
    h_mass.GetYaxis().SetLabelSize(0.04)
    h_mass.GetYaxis().SetTitleOffset(1.8)
    
    h_mass.SetMaximum(h_mass.GetMaximum() * 1.3)
    h_mass.Draw("HIST")

    canvas.SaveAs(output_filename)
    print(f"[SUCCESS] Generated: {output_filename}")

    # Paper version: the same plot without a title, which the figure caption replaces, on its own canvas.
    # Larger text, because the figure is printed one column wide. ROOT writes the x10^3 of the y-axis above its top end,
    # so the top margin leaves room for it.
    h_rep = h_mass.Clone("h_mass_report")
    h_rep.SetTitle("")
    h_rep.SetFillStyle(0)
    h_rep.SetMinimum(0.0)
    h_rep.SetMaximum(h_rep.GetBinContent(h_rep.GetMaximumBin()) * 1.3)
    h_rep.GetYaxis().SetTitle("Photon pairs")
    for axis in (h_rep.GetXaxis(), h_rep.GetYaxis()):
        axis.SetTitleSize(0.065)
        axis.SetLabelSize(0.055)
    h_rep.GetXaxis().SetTitleOffset(1.1)
    h_rep.GetYaxis().SetTitleOffset(1.25)
    canvas_rep = ROOT.TCanvas("c_mass_report", "Invariant Mass Distribution", 800, 600)
    canvas_rep.SetLeftMargin(0.17)
    canvas_rep.SetRightMargin(0.05)
    canvas_rep.SetTopMargin(0.09)
    canvas_rep.SetBottomMargin(0.17)
    h_rep.Draw("HIST")
    canvas_rep.SaveAs(REPORT_FILENAME)
    print(f"[SUCCESS] Generated: {REPORT_FILENAME}")
    in_file.Close()


draw_invariant_mass()