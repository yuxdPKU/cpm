#include "utilities.h"

void draw1D_phi_fitter(bool useWeighted = false)
{
  gStyle->SetOptStat(0);
  TGaxis::SetMaxDigits(3);
  const TString weightType = useWeighted ? "weighted" : "unweighted";
  const TString inputDir = Form("Rootfiles/%s", weightType.Data());
  const TString figureDir = Form("figure/%s", weightType.Data());
  gSystem->mkdir(figureDir, true);

  const int nruns = 9;
  int runs[nruns] = {79508, 79509, 79510, 79511, 79512, 79513, 79514, 79515, 79516};

  std::vector<float> selectRs={75, 70, 65, 60, 55, 50, 45, 40, 35, 30};
  for (const auto& selectR : selectRs)
  {

  std::vector<float> selectZs={5, 10, 15, 30, 60};
  for (const auto& selectZ : selectZs)
  {
    oneDHist hists_mmsfalse[nruns];
    for (int j=0; j<nruns; j++)
    {
      get1Dhist(Form("%s/hist_1Dp_R%d_Z%d.root", inputDir.Data(), (int) selectR, (int)selectZ), Form("CPM_data_reco_FITacts_USEMMSfalse_%d",runs[j]), hists_mmsfalse[j], j+1);

      if (!hists_mmsfalse[j].h_R_pos) {
        std::cerr << "Error: some histograms are null for R = " << selectR << ", Z = " << selectZ << std::endl;
        continue;
      }
    }

    std::vector<oneDHist> allHists;
    allHists.clear();
    for (int j=0; j<nruns; j++)
    {
      allHists.push_back(hists_mmsfalse[j]);
    }

    std::vector<TH1*> hists_N; hists_N.clear();
    std::vector<TH1*> hists_P; hists_P.clear();
    std::vector<TH1*> hists_R; hists_R.clear();
    std::vector<TH1*> hists_Z; hists_Z.clear();

    AddOneDHistVectorToVectors(allHists, hists_N, hists_P, hists_R, hists_Z);

    std::pair<double,double> yrange_N = SetCommonYRange(hists_N);
    std::pair<double,double> yrange_P = SetCommonYRange(hists_P);
    std::pair<double,double> yrange_R = SetCommonYRange(hists_R);
    std::pair<double,double> yrange_Z = SetCommonYRange(hists_Z);

    TCanvas* can = new TCanvas("can","",2400,1200);
    can->Divide(4,2);
    can->cd(1);
    gPad->SetLogy(1);
    for (int j=0; j<nruns; j++)
    {
      hists_mmsfalse[j].h_N_pos->SetMinimum(1);
      hists_mmsfalse[j].h_N_pos->Draw("hist,same");
    }
    can->cd(2);
    for (int j=0; j<nruns; j++)
    {
      hists_mmsfalse[j].h_P_pos->Draw("hist,same");
    }
    can->cd(3);
    gPad->SetLogy(0);
    for (int j=0; j<nruns; j++)
    {
      hists_mmsfalse[j].h_R_pos->Draw("hist,same");
    }
    can->cd(4);
    gPad->SetLogy(0);
    for (int j=0; j<nruns; j++)
    {
      hists_mmsfalse[j].h_Z_pos->Draw("hist,same");
    }
    can->cd(5);
    gPad->SetLogy(1);
    for (int j=0; j<nruns; j++)
    {
      hists_mmsfalse[j].h_N_neg->SetMinimum(1);
      hists_mmsfalse[j].h_N_neg->Draw("hist,same");
    }
    can->cd(6);
    for (int j=0; j<nruns; j++)
    {
      hists_mmsfalse[j].h_P_neg->Draw("hist,same");
    }
    can->cd(7);
    gPad->SetLogy(0);
    for (int j=0; j<nruns; j++)
    {
      hists_mmsfalse[j].h_R_neg->Draw("hist,same");
    }
    can->cd(8);
    gPad->SetLogy(0);
    for (int j=0; j<nruns; j++)
    {
      hists_mmsfalse[j].h_Z_neg->Draw("hist,same");
    }

    gPad->RedrawAxis();

    can->Update();
    can->SaveAs(Form("%s/resid_vsP_from3D_atR%d_Z%d.pdf",figureDir.Data(),(int)selectR,(int)selectZ));

    TLegend *legend = new TLegend(0.1, 0.1, 0.9, 0.9);
    legend->SetHeader("ana573_2026p003_v001, Run 79516, poly seed, Silicon-only");
    for (int j=0; j<nruns; j++)
    {
      legend->AddEntry(hists_mmsfalse[j].h_P_pos, Form("%d", runs[j]), "F");
    }
    legend->Draw();
    TCanvas* can_leg = new TCanvas("can_leg","",2000,1200);
    legend->Draw();
    can_leg->SaveAs(Form("%s/resid_vsP_from3D_leg.pdf",figureDir.Data()));

    delete can;
    delete can_leg;

  }
  }

}
