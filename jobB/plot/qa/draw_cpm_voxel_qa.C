#include <TCanvas.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TH2.h>
#include <TH3.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMultiGraph.h>
#include <TParameter.h>
#include <TPaveText.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <stdexcept>
#include <string>
#include <vector>

#include "CPMPlotStyle.h"

namespace cpm_qa_draw
{
inline double Number(TDirectory& d, const char* name)
{
  auto* value = dynamic_cast<TParameter<double>*>(d.Get(name));
  return value ? value->GetVal() : 0.;
}
inline ULong64_t Count(TDirectory& d, const char* name)
{
  auto* value = dynamic_cast<TParameter<Long64_t>*>(d.Get(name));
  return value ? value->GetVal() : 0;
}
inline void Text(const std::vector<TString>& lines)
{
  auto* box = new TPaveText(.16, .795, .91, .95, "NDC");
  box->SetFillStyle(0);
  box->SetBorderSize(0);
  box->SetTextAlign(12);
  box->SetTextFont(42);
  box->SetTextSize(.029);
  for (const auto& line : lines) box->AddText(line);
  box->Draw();
}
inline TH1* Copy(TH1* h)
{
  if (!h) return nullptr;
  auto* copy = static_cast<TH1*>(h->Clone());
  copy->SetDirectory(nullptr);
  copy->SetBit(TObject::kCanDelete);
  copy->SetStats(false);
  copy->SetLineWidth(2);
  cpm_plot_style::Axes(*copy);
  return copy;
}
}  // namespace cpm_qa_draw

// ROOT one-based guarded TH3 indices, exactly as used by prepare_1D_plot.
void draw_cpm_voxel_qa(const char* input = "root/CPM_voxel_qa_run79516_FITacts_USEMMSfalse.root",
	int phiBin = 28, int rBin = 15, int zBin = 3, const char* side = "posz",
        const char* outputPdf = "figure/bin_qa.pdf")
{
  using namespace cpm_qa_draw;
  gStyle->SetOptStat(0);
  TFile file(input, "READ");
  if (file.IsZombie()) throw std::runtime_error("Cannot open CPM QA file");
  if (std::string(side) != "posz" && std::string(side) != "negz")
    throw std::runtime_error("Invalid side");
  const TString path = Form("Voxels/%s/P%d_R%d_Z%d", side, phiBin, rBin, zBin);
  auto* d = file.GetDirectory(path);
  if (!d) throw std::runtime_error("No source records for requested voxel; check ROOT indices");
  auto* c = new TCanvas(Form("cpm_qa_%s_P%d_R%d_Z%d", side, phiBin, rBin, zBin), "CPM voxel QA",
                        2400, 1950);
  c->Divide(3, 3);
  auto* weightedMap = dynamic_cast<TParameter<int>*>(file.Get("weighted_map"));
  const char* meanMode = weightedMap && weightedMap->GetVal() ? "weighted" : "unweighted";
  const char* component[] = {"dR", "rdPhi", "dZ"};
  for (int i = 0; i < 3; ++i)
  {
    c->cd(i + 1);
    cpm_plot_style::Pad(true);
    auto* raw = dynamic_cast<TH1*>(d->Get(Form("%s_raw", component[i])));
    auto* weighted = dynamic_cast<TH1*>(d->Get(Form("%s_weighted", component[i])));
    if (!raw || raw->Integral() <= 0.)
    {
      Text({"No accepted pairs at base DCA",
            Form("records=%llu, candidates=%llu", Count(*d, "records"),
                 Count(*d, "candidate_pairs"))});
      continue;
    }
    auto* a = Copy(raw);
    auto* b = Copy(weighted);
    a->Scale(1. / a->Integral());
    if (b->Integral() > 0.) b->Scale(1. / b->Integral());
    a->SetTitle(Form("%s;%s [cm];Probability/bin", component[i], component[i]));
    a->SetLineColor(kBlack);
    b->SetLineColor(kRed);
    a->SetMaximum(1.3 * std::max(a->GetMaximum(), b->GetMaximum()));
    a->Draw("hist");
    b->Draw("hist same");
    const double value = Number(*d, Form("map_%s", component[i]));
    auto* line = new TLine(value, 0., value, a->GetMaximum());
    line->SetLineColor(kBlue);
    line->SetLineStyle(2);
    line->SetLineWidth(3);
    line->Draw();
    auto* legend = new TLegend(.18, .715, .90, .77);
    cpm_plot_style::Legend(*legend);
    legend->SetNColumns(3);
    legend->AddEntry(a, "Unweighted", "l");
    legend->AddEntry(b, "1/(p_{T}^{+}p_{T}^{-})", "l");
    legend->AddEntry(line, "QA CPM mean", "l");
    legend->Draw();
    Text({Form("QA mean (%s)=%.4g cm; pairs=%llu", meanMode, value, Count(*d, "accepted_pairs")),
          Form("raw: mean %.4g, RMS %.4g", raw->GetMean(), raw->GetRMS()),
          Form("weighted: mean %.4g, RMS %.4g", weighted->GetMean(), weighted->GetRMS())});
  }
  for (int pad = 4; pad <= 7; ++pad)
  {
    c->cd(pad);
    const char* name = pad == 4   ? "dR_vs_sin_angle"
                       : pad == 5 ? "dR_vs_dca"
                       : pad == 6 ? "dca"
                                  : "log_weight";
    cpm_plot_style::Pad(false, pad == 4 || pad == 5);
    auto* h = Copy(dynamic_cast<TH1*>(d->Get(name)));
    if (h)
      h->Draw(h->GetDimension() == 2 ? "colz" : "hist");
    else
      Text({"No geometrically valid candidates"});
  }
  c->cd(8);
  cpm_plot_style::Pad(true);
  auto* scan = new TMultiGraph();
  scan->SetBit(TObject::kCanDelete);
  scan->SetTitle("DCA scan (bars = pair RMS);Maximum DCA [cm];Mean displacement [cm]");
  auto* legend = new TLegend(.18, .805, .90, .895);
  cpm_plot_style::Legend(*legend);
  legend->SetNColumns(3);
  for (int i = 0; i < 3; ++i)
  {
    auto* graph = dynamic_cast<TGraphErrors*>(d->Get(i == 0   ? "scan_dR"
                                                     : i == 1 ? "scan_dPhi"
                                                              : "scan_dZ"));
    if (!graph || !graph->GetN()) continue;
    auto* copy = static_cast<TGraphErrors*>(graph->Clone());
    copy->SetBit(TObject::kCanDelete);
    if (i == 1)
      for (int j = 0; j < copy->GetN(); ++j)
      {
        double x, y;
        copy->GetPoint(j, x, y);
        copy->SetPoint(j, x, y * Number(*d, "r"));
        copy->SetPointError(j, 0., copy->GetErrorY(j) * Number(*d, "r"));
      }
    copy->SetTitle("DCA scan (bars = pair RMS);Maximum DCA [cm];Mean displacement [cm]");
    copy->SetLineColor(i == 0 ? kBlue : i == 1 ? kRed : kGreen + 2);
    copy->SetMarkerColor(copy->GetLineColor());
    copy->SetMarkerStyle(20 + i);
    copy->SetLineWidth(2);
    scan->Add(copy, "P");
    legend->AddEntry(copy, component[i], "lp");
  }
  if (scan->GetListOfGraphs())
  {
    scan->Draw("AP");
    gPad->Update();
    if (scan->GetHistogram()) cpm_plot_style::Axes(*scan->GetHistogram());
    legend->Draw();
  }
  else
  {
    delete scan;
    delete legend;
    Text({"No accepted pairs for scan"});
  }
  c->cd(9);
  cpm_plot_style::Pad(true);
  auto* record = Copy(dynamic_cast<TH1*>(d->Get("record_dz")));
  if (record) record->Draw("hist");
  Text({Form("phi=%.3f, R=%.2f, z=%.2f", Number(*d, "phi"), Number(*d, "r"), Number(*d, "z")),
        Form("records=%llu, selected=%llu", Count(*d, "records"), Count(*d, "selected_records")),
        Form("invalid PoCA=%llu / %llu candidates", Count(*d, "invalid_poca"),
             Count(*d, "candidate_pairs"))});
  c->Update();
  if (std::string(outputPdf).size())
  {
    gSystem->mkdir(gSystem->DirName(outputPdf), true);
    c->SaveAs(outputPdf);
  }
}
