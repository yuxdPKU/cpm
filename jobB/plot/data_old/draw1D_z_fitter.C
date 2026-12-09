#include "utilities.h"

void draw1D_z_fitter(bool useWeighted = false)
{
  gStyle->SetOptStat(0);
  TGaxis::SetMaxDigits(3);
  const TString weightType = useWeighted ? "weighted" : "unweighted";
  const TString inputDir = Form("Rootfiles/%s", weightType.Data());
  const TString figureDir = Form("figure/%s", weightType.Data());
  gSystem->mkdir(figureDir, true);

  const int nruns = 9;
  int runs[nruns] = {79508, 79509, 79510, 79511, 79512, 79513, 79514, 79515, 79516};

  std::vector<TString> phiTypes = {"central", "west", "east"};
  for (const auto& phiType : phiTypes)
  {
    std::pair<double, double> thetarange_NCO = {0,0};
    std::pair<double, double> thetarange_NCI = {0,0};
    std::pair<double, double> thetarange_SCI = {0,0};
    std::pair<double, double> thetarange_SCO = {0,0};
    bool drawOuterThetaRange = false;

    if (phiType.CompareTo("central")==0)
    {
      thetarange_SCO = {-0.784379,-0.608235};
      thetarange_SCI = {-0.56699,-0.0301199};
      thetarange_NCI = {0.0264637,0.56564};
      thetarange_NCO = {0.606308,0.915119};
      drawOuterThetaRange = true;
    }
    else if (phiType.CompareTo("east")==0)
    {
      thetarange_SCI = {-0.637513,-0.134286};
      thetarange_NCI = {0.135323,0.639332};
    }
    else if (phiType.CompareTo("west")==0)
    {
      thetarange_SCI = {-0.642148,-0.138535};
      thetarange_NCI = {0.123448,0.633285};
    }

    oneDHist hists_mmsfalse[nruns];

    std::vector<float> selectRs={75, 70, 65, 60, 55, 50, 45, 40, 35, 30};
    for (const auto& selectR : selectRs)
    {
      for (int j=0; j<nruns; j++)
      {
        get1Dhist(Form("%s/hist_1Dz_R%d_%s.root", inputDir.Data(), (int)selectR, phiType.Data()), Form("CPM_data_reco_FITacts_USEMMSfalse_%d",runs[j]), hists_mmsfalse[j], j+1);

        if (!hists_mmsfalse[j].h_R_pos) {
          std::cerr << "Error: some histograms are null for Z = " << selectR << std::endl;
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

      TLine *l_nco_o_R = nullptr, *l_nco_i_R = nullptr, *l_nci_o_R = nullptr, *l_nci_i_R = nullptr;
      TLine *l_nco_o_P = nullptr, *l_nco_i_P = nullptr, *l_nci_o_P = nullptr, *l_nci_i_P = nullptr;
      TLine *l_nco_o_Z = nullptr, *l_nco_i_Z = nullptr, *l_nci_o_Z = nullptr, *l_nci_i_Z = nullptr;
      TLine *l_sci_i_R = nullptr, *l_sci_o_R = nullptr, *l_sco_i_R = nullptr, *l_sco_o_R = nullptr;
      TLine *l_sci_i_P = nullptr, *l_sci_o_P = nullptr, *l_sco_i_P = nullptr, *l_sco_o_P = nullptr;
      TLine *l_sci_i_Z = nullptr, *l_sci_o_Z = nullptr, *l_sco_i_Z = nullptr, *l_sco_o_Z = nullptr;

      if (drawOuterThetaRange)
      {
        l_nco_o_R = new TLine(selectR*tan(thetarange_NCO.second),yrange_R.first,selectR*tan(thetarange_NCO.second),yrange_R.second);
        l_nco_o_P = new TLine(selectR*tan(thetarange_NCO.second),yrange_P.first,selectR*tan(thetarange_NCO.second),yrange_P.second);
        l_nco_o_Z = new TLine(selectR*tan(thetarange_NCO.second),yrange_Z.first,selectR*tan(thetarange_NCO.second),yrange_Z.second);

        l_nco_i_R = new TLine(selectR*tan(thetarange_NCO.first),yrange_R.first,selectR*tan(thetarange_NCO.first),yrange_R.second);
        l_nco_i_P = new TLine(selectR*tan(thetarange_NCO.first),yrange_P.first,selectR*tan(thetarange_NCO.first),yrange_P.second);
        l_nco_i_Z = new TLine(selectR*tan(thetarange_NCO.first),yrange_Z.first,selectR*tan(thetarange_NCO.first),yrange_Z.second);

        l_sco_i_R = new TLine(selectR*tan(thetarange_SCO.second),yrange_R.first,selectR*tan(thetarange_SCO.second),yrange_R.second);
        l_sco_i_P = new TLine(selectR*tan(thetarange_SCO.second),yrange_P.first,selectR*tan(thetarange_SCO.second),yrange_P.second);
        l_sco_i_Z = new TLine(selectR*tan(thetarange_SCO.second),yrange_Z.first,selectR*tan(thetarange_SCO.second),yrange_Z.second);

        l_sco_o_R = new TLine(selectR*tan(thetarange_SCO.first),yrange_R.first,selectR*tan(thetarange_SCO.first),yrange_R.second);
        l_sco_o_P = new TLine(selectR*tan(thetarange_SCO.first),yrange_P.first,selectR*tan(thetarange_SCO.first),yrange_P.second);
        l_sco_o_Z = new TLine(selectR*tan(thetarange_SCO.first),yrange_Z.first,selectR*tan(thetarange_SCO.first),yrange_Z.second);
      }

      l_nci_o_R = new TLine(selectR*tan(thetarange_NCI.second),yrange_R.first,selectR*tan(thetarange_NCI.second),yrange_R.second);
      l_nci_o_P = new TLine(selectR*tan(thetarange_NCI.second),yrange_P.first,selectR*tan(thetarange_NCI.second),yrange_P.second);
      l_nci_o_Z = new TLine(selectR*tan(thetarange_NCI.second),yrange_Z.first,selectR*tan(thetarange_NCI.second),yrange_Z.second);

      l_nci_i_R = new TLine(selectR*tan(thetarange_NCI.first),yrange_R.first,selectR*tan(thetarange_NCI.first),yrange_R.second);
      l_nci_i_P = new TLine(selectR*tan(thetarange_NCI.first),yrange_P.first,selectR*tan(thetarange_NCI.first),yrange_P.second);
      l_nci_i_Z = new TLine(selectR*tan(thetarange_NCI.first),yrange_Z.first,selectR*tan(thetarange_NCI.first),yrange_Z.second);

      l_sci_i_R = new TLine(selectR*tan(thetarange_SCI.second),yrange_R.first,selectR*tan(thetarange_SCI.second),yrange_R.second);
      l_sci_i_P = new TLine(selectR*tan(thetarange_SCI.second),yrange_P.first,selectR*tan(thetarange_SCI.second),yrange_P.second);
      l_sci_i_Z = new TLine(selectR*tan(thetarange_SCI.second),yrange_Z.first,selectR*tan(thetarange_SCI.second),yrange_Z.second);

      l_sci_o_R = new TLine(selectR*tan(thetarange_SCI.first),yrange_R.first,selectR*tan(thetarange_SCI.first),yrange_R.second);
      l_sci_o_P = new TLine(selectR*tan(thetarange_SCI.first),yrange_P.first,selectR*tan(thetarange_SCI.first),yrange_P.second);
      l_sci_o_Z = new TLine(selectR*tan(thetarange_SCI.first),yrange_Z.first,selectR*tan(thetarange_SCI.first),yrange_Z.second);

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
      if (l_nco_i_P) l_nco_i_P->Draw();
      if (l_nco_o_P) l_nco_o_P->Draw();
      l_nci_i_P->Draw();
      l_nci_o_P->Draw();
      can->cd(3);
      gPad->SetLogy(0);
      for (int j=0; j<nruns; j++)
      {
        hists_mmsfalse[j].h_R_pos->Draw("hist,same");
      }
      if (l_nco_i_R) l_nco_i_R->Draw();
      if (l_nco_o_R) l_nco_o_R->Draw();
      l_nci_i_R->Draw();
      l_nci_o_R->Draw();
      can->cd(4);
      gPad->SetLogy(0);
      for (int j=0; j<nruns; j++)
      {
        hists_mmsfalse[j].h_Z_pos->Draw("hist,same");
      }
      if (l_nco_i_Z) l_nco_i_Z->Draw();
      if (l_nco_o_Z) l_nco_o_Z->Draw();
      l_nci_i_Z->Draw();
      l_nci_o_Z->Draw();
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
      if (l_sco_i_P) l_sco_i_P->Draw();
      if (l_sco_o_P) l_sco_o_P->Draw();
      l_sci_i_P->Draw();
      l_sci_o_P->Draw();
      can->cd(7);
      gPad->SetLogy(0);
      for (int j=0; j<nruns; j++)
      {
        hists_mmsfalse[j].h_R_neg->Draw("hist,same");
      }
      if (l_sco_i_R) l_sco_i_R->Draw();
      if (l_sco_o_R) l_sco_o_R->Draw();
      l_sci_i_R->Draw();
      l_sci_o_R->Draw();
      can->cd(8);
      gPad->SetLogy(0);
      for (int j=0; j<nruns; j++)
      {
        hists_mmsfalse[j].h_Z_neg->Draw("hist,same");
      }
      if (l_sco_i_Z) l_sco_i_Z->Draw();
      if (l_sco_o_Z) l_sco_o_Z->Draw();
      l_sci_i_Z->Draw();
      l_sci_o_Z->Draw();

      gPad->RedrawAxis();

      can->Update();
      can->SaveAs(Form("%s/resid_vsZ_from3D_atR%d_%s.pdf",figureDir.Data(),(int)selectR,phiType.Data()));

      TLegend *legend = new TLegend(0.1, 0.1, 0.9, 0.9);
      legend->SetHeader("ana573_2026p003_v001, Run 79516, poly seed, Silicon-only");
      for (int j=0; j<nruns; j++)
      {
        legend->AddEntry(hists_mmsfalse[j].h_P_pos, Form("%d", runs[j]), "F");
      }
      legend->Draw();
      TCanvas* can_leg = new TCanvas("can_leg","",2000,1200);
      legend->Draw();
      can_leg->SaveAs(Form("%s/resid_vsZ_from3D_leg_%s.pdf", figureDir.Data(), phiType.Data()));

      delete can;
      delete can_leg;
    }
  }

}
