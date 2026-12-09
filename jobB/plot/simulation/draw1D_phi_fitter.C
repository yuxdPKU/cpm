#include "utilities.h"

void draw1D_phi_fitter()
{
  gStyle->SetOptStat(0);
  TGaxis::SetMaxDigits(3);

  const int nruns = 1;
  int runs[nruns] = {29};

  std::vector<float> selectRs={70, 65, 60, 55, 50, 45, 40, 35, 30};
  for (const auto& selectR : selectRs)
  {

  std::vector<float> selectZs={5, 10, 15, 30, 60};
  for (const auto& selectZ : selectZs)
  {
    oneDHist hists_truth[nruns];
    oneDHist hists_acts_bidirectional[nruns];
    oneDHist hists_acts_legacy[nruns];
    for (int j=0; j<nruns; j++)
    {
      get1Dhist(Form("Rootfiles/hist_1Dp_R%d_Z%d.root", (int) selectR, (int)selectZ), Form("Sim_Reco_TruthSeedingFitting_DISTORTIONINPUTfalse_%d",runs[j]), hists_truth[j], kBlack);
      get1Dhist(Form("Rootfiles/hist_1Dp_R%d_Z%d.root", (int) selectR, (int)selectZ), Form("Sim_Reco_CA_Acts_SiTpot_DISTORTIONINPUTfalse_%d",runs[j]), hists_acts_bidirectional[j], kRed);
      get1Dhist(Form("Rootfiles/hist_1Dp_R%d_Z%d.root", (int) selectR, (int)selectZ), Form("Sim_Reco_CA_Acts_legacyExtra_SiTpot_DISTORTIONINPUTfalse_%d",runs[j]), hists_acts_legacy[j], kBlue);

      if (!hists_truth[j].h_R_pos || !hists_acts_bidirectional[j].h_R_pos || !hists_acts_legacy[j].h_R_pos) {
        std::cerr << "Error: some histograms are null for R = " << selectR << ", Z = " << selectZ << std::endl;
        continue;
      }
    }

    std::vector<oneDHist> allHists;
    allHists.clear();
    for (int j=0; j<nruns; j++)
    {
      allHists.push_back(hists_truth[j]);
      allHists.push_back(hists_acts_bidirectional[j]);
      allHists.push_back(hists_acts_legacy[j]);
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
      hists_truth[j].h_N_pos->SetMinimum(1);
      hists_acts_bidirectional[j].h_N_pos->SetMinimum(1);
      hists_acts_legacy[j].h_N_pos->SetMinimum(1);
      hists_truth[j].h_N_pos->Draw("hist,same");
      hists_acts_bidirectional[j].h_N_pos->Draw("hist,same");
      //hists_acts_legacy[j].h_N_pos->Draw("hist,same");
    }
    can->cd(2);
    for (int j=0; j<nruns; j++)
    {
      hists_truth[j].h_P_pos->SetMinimum(-0.01);
      hists_truth[j].h_P_pos->SetMaximum(0.01);
      hists_truth[j].h_P_pos->Draw("hist,same");
      hists_acts_bidirectional[j].h_P_pos->Draw("hist,same");
      //hists_acts_legacy[j].h_P_pos->Draw("hist,same");
    }
    can->cd(3);
    gPad->SetLogy(0);
    for (int j=0; j<nruns; j++)
    {
      hists_truth[j].h_R_pos->SetMinimum(-0.5);
      hists_truth[j].h_R_pos->SetMaximum(0.5);
      hists_truth[j].h_R_pos->Draw("hist,same");
      hists_acts_bidirectional[j].h_R_pos->Draw("hist,same");
      //hists_acts_legacy[j].h_R_pos->Draw("hist,same");
    }
    can->cd(4);
    gPad->SetLogy(0);
    for (int j=0; j<nruns; j++)
    {
      hists_truth[j].h_Z_pos->SetMinimum(-0.5);
      hists_truth[j].h_Z_pos->SetMaximum(0.5);
      hists_truth[j].h_Z_pos->Draw("hist,same");
      hists_acts_bidirectional[j].h_Z_pos->Draw("hist,same");
      //hists_acts_legacy[j].h_Z_pos->Draw("hist,same");
    }
    can->cd(5);
    gPad->SetLogy(1);
    for (int j=0; j<nruns; j++)
    {
      hists_truth[j].h_N_neg->SetMinimum(1);
      hists_acts_bidirectional[j].h_N_neg->SetMinimum(1);
      hists_acts_legacy[j].h_N_neg->SetMinimum(1);
      hists_truth[j].h_N_neg->Draw("hist,same");
      hists_acts_bidirectional[j].h_N_neg->Draw("hist,same");
      //hists_acts_legacy[j].h_N_neg->Draw("hist,same");
    }
    can->cd(6);
    for (int j=0; j<nruns; j++)
    {
      hists_truth[j].h_P_neg->SetMinimum(-0.01);
      hists_truth[j].h_P_neg->SetMaximum(0.01);
      hists_truth[j].h_P_neg->Draw("hist,same");
      hists_acts_bidirectional[j].h_P_neg->Draw("hist,same");
      //hists_acts_legacy[j].h_P_neg->Draw("hist,same");
    }
    can->cd(7);
    gPad->SetLogy(0);
    for (int j=0; j<nruns; j++)
    {
      hists_truth[j].h_R_neg->SetMinimum(-0.5);
      hists_truth[j].h_R_neg->SetMaximum(0.5);
      hists_truth[j].h_R_neg->Draw("hist,same");
      hists_acts_bidirectional[j].h_R_neg->Draw("hist,same");
      //hists_acts_legacy[j].h_R_neg->Draw("hist,same");
    }
    can->cd(8);
    gPad->SetLogy(0);
    for (int j=0; j<nruns; j++)
    {
      hists_truth[j].h_Z_neg->SetMinimum(-0.5);
      hists_truth[j].h_Z_neg->SetMaximum(0.5);
      hists_truth[j].h_Z_neg->Draw("hist,same");
      hists_acts_bidirectional[j].h_Z_neg->Draw("hist,same");
      //hists_acts_legacy[j].h_Z_neg->Draw("hist,same");
    }

    gPad->RedrawAxis();

    can->Update();
    can->SaveAs(Form("figure/resid_vsP_from3D_atR%d_Z%d.pdf",(int)selectR,(int)selectZ));

    TLegend *legend = new TLegend(0.1, 0.1, 0.9, 0.9);
    legend->SetHeader("Simulation, Silicon-Tpot, CP, With distortion input");
    for (int j=0; j<nruns; j++)
    {
      legend->AddEntry(hists_truth[j].h_P_pos, Form("Truth Seeding + Fitting"), "F");
      legend->AddEntry(hists_acts_bidirectional[j].h_P_pos, Form("CA Seeding + Acts + Bidirectional"), "F");
      //legend->AddEntry(hists_acts_legacy[j].h_P_pos, Form("CA Seeding + Acts + Legacy"), "F");
    }
    legend->Draw();
    TCanvas* can_leg = new TCanvas("can_leg","",2000,1200);
    legend->Draw();
    can_leg->SaveAs(Form("figure/resid_vsP_from3D_leg.pdf"));

    delete can;
    delete can_leg;

  }
  }

}
