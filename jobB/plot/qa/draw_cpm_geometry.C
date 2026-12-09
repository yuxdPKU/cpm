#include <TCanvas.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH3.h>
#include <TLegend.h>
#include <TParameter.h>
#include <TPaveText.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "CPMGeometryTree.h"
#include "CPMPlotStyle.h"

// Only a few chosen voxels have 3 deterministic examples; no image-per-pair output.
void draw_cpm_geometry(const char* input = "root/CPM_voxel_qa_run79516_FITacts_USEMMSfalse.root",
                       int phiBin = 28, int rBin = 15, int zBin = 5, const char* side = "posz",
                       int example = 0, const char* outputPdf = "figure/geometry.pdf")
{
  gStyle->SetOptStat(0);
  TFile file(input, "READ");
  if (file.IsZombie()) throw std::runtime_error("Cannot open QA file");
  if (std::string(side) != "posz" && std::string(side) != "negz")
    throw std::runtime_error("side must be posz or negz");
  auto* tree = dynamic_cast<TTree*>(file.Get("geometry_examples"));
  auto* d = file.GetDirectory(
      Form("Voxels/%s/P%d_R%d_Z%d/Geometry%d", side, phiBin, rBin, zBin, example));
  cpm_geometry::Example row;
  double bz = 0., pathLimit = 0.;
  int samples = 0;
  if (tree)
  {
    if (example != 0)
      throw std::runtime_error("The parameter TTree saves one example per voxel; use example=0");
    auto* grid = dynamic_cast<TH3*>(file.Get(Form("hentries_%s", side)));
    if (!grid || phiBin < 2 || phiBin >= grid->GetNbinsX() || rBin < 2 ||
        rBin >= grid->GetNbinsY() || zBin < 2 || zBin >= grid->GetNbinsZ())
      throw std::runtime_error(
          "Geometry requires a physical ROOT bin (guard bins have no independent example)");
    const int nr = grid->GetNbinsY() - 2, half = grid->GetNbinsZ() - 2;
    const int iz = zBin - 2 + (std::string(side) == "posz" ? half : 0);
    const int id = ((phiBin - 2) * nr + rBin - 2) * (2 * half) + iz;
    if (!cpm_geometry::Read(file, id, row))
      throw std::runtime_error(
          "This voxel has no accepted pair at the base DCA cut; no geometry example is available");
    if (row.phi_bin != phiBin || row.r_bin != rBin || row.z_bin != zBin ||
        row.side != (std::string(side) == "posz"))
      throw std::runtime_error("Geometry tree index/bin mismatch");
    bz = cpm_geometry::Number(file, "geometry_bz");
    pathLimit = cpm_geometry::Number(file, "geometry_path_limit");
    samples = cpm_geometry::Integer(file, "geometry_sample_points");
  }
  else if (!d)
    throw std::runtime_error(
        "Old-format file has no geometry saved for this voxel; regenerate with all-voxel parameter "
        "TTree");
  auto number = [&](const char* key)
  {
    if (tree)
    {
      const std::string name = key;
      if (name == "dca") return row.dca;
      if (name == "sin_angle") return row.sin_angle;
      if (name == "path_plus") return row.s;
      if (name == "path_minus") return row.t;
    }
    auto* p = d ? dynamic_cast<TParameter<double>*>(d->Get(key)) : nullptr;
    return p ? p->GetVal() : 0.;
  };
  auto* c = new TCanvas(Form("cpm_geometry_%s_P%d_R%d_Z%d_%d", side, phiBin, rBin, zBin, example),
                        "CPM translated trajectories", 2400, 1200);
  c->Divide(2, 1);
  for (int pad = 0; pad < 2; ++pad)
  {
    c->cd(pad + 1);
    cpm_plot_style::Pad(true);
    gPad->SetTopMargin(.36);
    const char* plane = pad ? "RZ" : "RP";
    std::vector<TGraph*> graphs;
    double xmin = 0, xmax = 0, ymin = 0, ymax = 0;
    cpm_geometry::Plane generated;
    if (tree) generated = cpm_geometry::Graphs(row, pad, bz, pathLimit, samples);
    int graphIndex = 0;
    for (const char* name : {"track_plus", "track_minus", "closest", "midpoint", "center"})
    {
      auto* source = tree ? generated[graphIndex++].get()
                          : dynamic_cast<TGraph*>(d->Get(Form("%s_%s", name, plane)));
      if (!source) throw std::runtime_error("Missing geometry graph");
      auto* graph = static_cast<TGraph*>(source->Clone());
      graph->SetBit(TObject::kCanDelete);
      graphs.push_back(graph);
      for (int i = 0; i < graph->GetN(); ++i)
      {
        double x, y;
        graph->GetPoint(i, x, y);
        xmin = std::min(xmin, x);
        xmax = std::max(xmax, x);
        ymin = std::min(ymin, y);
        ymax = std::max(ymax, y);
      }
    }
    const double dx = std::max(.1, (xmax - xmin) * .1), dy = std::max(.1, (ymax - ymin) * .1);
    auto* frame = gPad->DrawFrame(
        xmin - dx, ymin - dy, xmax + dx, ymax + dy,
        Form("Translated trajectories;Local x_{R} [cm];Local %s [cm]", pad ? "z" : "x_{#phi}"));
    cpm_plot_style::Axes(*frame);
    int color[] = {kRed, kBlue, kGray + 2, kGreen + 2, kBlack};
    int marker[] = {1, 1, 20, 29, 34};
    for (int i = 0; i < 5; ++i)
    {
      graphs[i]->SetLineColor(color[i]);
      graphs[i]->SetMarkerColor(color[i]);
      graphs[i]->SetMarkerStyle(marker[i]);
      graphs[i]->SetMarkerSize(i >= 3 ? 1.5 : 1.);
      graphs[i]->SetLineWidth(3);
      graphs[i]->Draw(i < 2 ? "L same" : i == 2 ? "LP same" : "P same");
    }
    auto* legend = new TLegend(.18, .68, .92, .79);
    cpm_plot_style::Legend(*legend);
    legend->SetNColumns(3);
    legend->AddEntry(graphs[0], "Positive track", "l");
    legend->AddEntry(graphs[1], "Negative track", "l");
    legend->AddEntry(graphs[2], "Closest points", "lp");
    legend->AddEntry(graphs[3], "PoCA midpoint", "p");
    legend->AddEntry(graphs[4], "Voxel center", "p");
    legend->Draw();
    auto* text = new TPaveText(.18, .83, .93, .95, "NDC");
    text->SetFillStyle(0);
    text->SetBorderSize(0);
    text->SetTextAlign(12);
    text->SetTextFont(42);
    text->SetTextSize(.029);
    auto* status = d ? dynamic_cast<TParameter<int>*>(d->Get("pair_status")) : nullptr;
    auto* base = dynamic_cast<TParameter<double>*>(file.Get("base_dca"));
    const bool accepted = (tree ? row.status == 0 : status && status->GetVal() == 0) && base &&
                          number("dca") <= base->GetVal();
    text->AddText(Form("DCA=%.4g cm, sin#theta=%.4g, %s", number("dca"), number("sin_angle"),
                       accepted ? "passes base cuts" : "fails base cuts"));
    text->AddText(Form("Signed paths: s_{+}=%.4g cm, t_{-}=%.4g cm", number("path_plus"),
                       number("path_minus")));
    text->Draw();
  }
  c->Update();
  if (std::string(outputPdf).size())
  {
    gSystem->mkdir(gSystem->DirName(outputPdf), true);
    c->SaveAs(outputPdf);
  }
}
