#include "utilities.h"

void prepare_1D_plot(bool useWeighted = false)
{
  gStyle->SetOptStat(0);
  TGaxis::SetMaxDigits(3);

  const TString weightType = useWeighted ? "weighted" : "unweighted";
  const TString outputDir = Form("Rootfiles/%s", weightType.Data());
  if (gSystem->mkdir(outputDir, true) != 0 && gSystem->AccessPathName(outputDir))
  {
    std::cerr << "Failed to create output directory " << outputDir << std::endl;
    return;
  }
  std::cout << "Use CPM " << weightType << " correction maps" << std::endl;

  const int nruns = 9;
  int runs[nruns] = {79508, 79509, 79510, 79511, 79512, 79513, 79514, 79515, 79516};

  const int ntypes = 1;
  TString names[ntypes] = 
  {
    "data_reco_FITacts_USEMMSfalse"
    //"data_reco_FITacts_USEMMSfalse",
    //"data_reco_FITacts_USEMMStrue"
  };

  oneDHist hists[ntypes][nruns];
  twoDHist hists_rz[ntypes][nruns], hists_pr[ntypes][nruns], hists_pz[ntypes][nruns];

  TString phiType[3] = { "central", "west", "east" };
  for (int itype = 0; itype < 3; itype++)
  {
    double selectPhi = phi_type2val(phiType[itype]);
    if (std::isnan(selectPhi)) return;

    std::cout << "Use phiType = " << phiType[itype]
          << ", phi = " << selectPhi
          << std::endl;

    // plot distortion vs R, at fixed Z and phi
    std::vector<float> selectZs={5, 10, 15, 30, 60, 80};
    for (const auto& selectZ : selectZs)
    {
      for (int i=0; i<ntypes; i++)
      {
        for (int j=0; j<nruns; j++)
	{
          draw1Dmap_atZ(
            Form("../../output/%s/run%d_CPM_%s_maxdca0p2_B3_average_correction_histograms.root",
              names[i].Data(), runs[j], weightType.Data()),
            Form("CPM_%s_%d", names[i].Data(), runs[j]),
            selectZ, selectPhi, hists[i][j], kBlack);
	}
      }

      TFile* ofile = new TFile(Form("%s/hist_1Dr_Z%d_%s.root", outputDir.Data(), (int)selectZ, phiType[itype].Data()), "recreate");
      ofile->cd();
      for (int i=0; i<ntypes; i++)
      {
        for (int j=0; j<nruns; j++)
	{
          hists[i][j].h_N_pos->Write(); hists[i][j].h_N_neg->Write();
          hists[i][j].h_R_pos->Write(); hists[i][j].h_R_neg->Write();
          hists[i][j].h_P_pos->Write(); hists[i][j].h_P_neg->Write();
          hists[i][j].h_Z_pos->Write(); hists[i][j].h_Z_neg->Write();
	}
      }
      ofile->Write();
      ofile->Close();
      delete ofile;

    }
    
    // plot distortion vs Z, at fixed R and phi
    std::vector<float> selectRs={75, 70, 65, 60, 55, 50, 45, 40, 35, 30};
    for (const auto& selectR : selectRs)
    {
      for (int i=0; i<ntypes; i++)
      {
        for (int j=0; j<nruns; j++)
	{
          draw1Dmap_atR(
            Form("../../output/%s/run%d_CPM_%s_maxdca0p2_B3_average_correction_histograms.root",
              names[i].Data(), runs[j], weightType.Data()),
            Form("CPM_%s_%d", names[i].Data(), runs[j]),
            selectR, selectPhi, hists[i][j], kBlack);
	}
      }

      TFile* ofile = new TFile(Form("%s/hist_1Dz_R%d_%s.root", outputDir.Data(), (int)selectR, phiType[itype].Data()), "recreate");
      ofile->cd();
      for (int i=0; i<ntypes; i++)
      {
        for (int j=0; j<nruns; j++)
	{
          hists[i][j].h_N_pos->Write(); hists[i][j].h_N_neg->Write();
          hists[i][j].h_R_pos->Write(); hists[i][j].h_R_neg->Write();
          hists[i][j].h_P_pos->Write(); hists[i][j].h_P_neg->Write();
          hists[i][j].h_Z_pos->Write(); hists[i][j].h_Z_neg->Write();
	}
      }
      ofile->Write();
      ofile->Close();
      delete ofile;
    }

    // plot distortion at R-Z plane, at fixed phi
    for (int i=0; i<ntypes; i++)
    {
      for (int j=0; j<nruns; j++)
      {
        draw2Dmap_atP(
          Form("../../output/%s/run%d_CPM_%s_maxdca0p2_B3_average_correction_histograms.root",
            names[i].Data(), runs[j], weightType.Data()),
          Form("CPM_%s_%d", names[i].Data(), runs[j]),
          selectPhi, hists_rz[i][j]);
      }
    }
    TFile* ofile = new TFile(Form("%s/hist_2Drz_%s.root", outputDir.Data(), phiType[itype].Data()),"recreate");
    ofile->cd();
    for (int i=0; i<ntypes; i++)
    {
      for (int j=0; j<nruns; j++)
      {
        hists_rz[i][j].h_N_pos->Write(); hists_rz[i][j].h_N_neg->Write();
        hists_rz[i][j].h_R_pos->Write(); hists_rz[i][j].h_R_neg->Write();
        hists_rz[i][j].h_P_pos->Write(); hists_rz[i][j].h_P_neg->Write();
        hists_rz[i][j].h_Z_pos->Write(); hists_rz[i][j].h_Z_neg->Write();
      }
    }
    ofile->Write();
  }

  // plot distortion vs phi, at fixed R and Z
  std::vector<float> selectRs={75, 70, 65, 60, 55, 50, 45, 40, 35, 30};
  std::vector<float> selectZs={5, 10, 15, 30, 60};
  for (const auto& selectR : selectRs)
  {
    for (const auto& selectZ : selectZs)
    {
      for (int i=0; i<ntypes; i++)
      {
        for (int j=0; j<nruns; j++)
	{
          draw1Dmap_atRZ(
            Form("../../output/%s/run%d_CPM_%s_maxdca0p2_B3_average_correction_histograms.root",
              names[i].Data(), runs[j], weightType.Data()),
            Form("CPM_%s_%d", names[i].Data(), runs[j]),
            selectR, selectZ, hists[i][j], kBlack);
	}
      }

      TFile* ofile = new TFile(Form("%s/hist_1Dp_R%d_Z%d.root",outputDir.Data(),(int)selectR,(int)selectZ),"recreate");
      ofile->cd();
      for (int i=0; i<ntypes; i++)
      {
        for (int j=0; j<nruns; j++)
	{
          hists[i][j].h_N_pos->Write(); hists[i][j].h_N_neg->Write();
          hists[i][j].h_R_pos->Write(); hists[i][j].h_R_neg->Write();
          hists[i][j].h_P_pos->Write(); hists[i][j].h_P_neg->Write();
          hists[i][j].h_Z_pos->Write(); hists[i][j].h_Z_neg->Write();
	}
      }
      ofile->Write();
    }
  }

  // plot distortion at phi-R plane, at fixed Z
  for (const auto& selectZ : selectZs)
  {
    for (int i=0; i<ntypes; i++)
    {
      for (int j=0; j<nruns; j++)
      {
        draw2Dmap_atZ(
          Form("../../output/%s/run%d_CPM_%s_maxdca0p2_B3_average_correction_histograms.root",
            names[i].Data(), runs[j], weightType.Data()),
          Form("CPM_%s_%d", names[i].Data(), runs[j]),
          selectZ, hists_pr[i][j]);
      }
    }

    TFile* ofile = new TFile(Form("%s/hist_2Dpr_Z%d.root",outputDir.Data(),(int)selectZ),"recreate");
    ofile->cd();
    for (int i=0; i<ntypes; i++)
    {
      for (int j=0; j<nruns; j++)
      {
        hists_pr[i][j].h_N_pos->Write(); hists_pr[i][j].h_N_neg->Write();
        hists_pr[i][j].h_R_pos->Write(); hists_pr[i][j].h_R_neg->Write();
        hists_pr[i][j].h_P_pos->Write(); hists_pr[i][j].h_P_neg->Write();
        hists_pr[i][j].h_Z_pos->Write(); hists_pr[i][j].h_Z_neg->Write();
      }
    }
    ofile->Write();
  }

  // plot distortion at phi-z plane, at fixed R
  for (const auto& selectR : selectRs)
  {
    for (int i=0; i<ntypes; i++)
    {
      for (int j=0; j<nruns; j++)
      {
        draw2Dmap_atR(
          Form("../../output/%s/run%d_CPM_%s_maxdca0p2_B3_average_correction_histograms.root",
            names[i].Data(), runs[j], weightType.Data()),
          Form("CPM_%s_%d", names[i].Data(), runs[j]),
          selectR, hists_pz[i][j]);
      }
    }

    TFile* ofile = new TFile(Form("%s/hist_2Dpz_R%d.root",outputDir.Data(),(int)selectR),"recreate");
    ofile->cd();
    for (int i=0; i<ntypes; i++)
    {
      for (int j=0; j<nruns; j++)
      {
        hists_pz[i][j].h_N_pos->Write(); hists_pz[i][j].h_N_neg->Write();
        hists_pz[i][j].h_R_pos->Write(); hists_pz[i][j].h_R_neg->Write();
        hists_pz[i][j].h_P_pos->Write(); hists_pz[i][j].h_P_neg->Write();
        hists_pz[i][j].h_Z_pos->Write(); hists_pz[i][j].h_Z_neg->Write();
      }
    }
    ofile->Write();

  }

}
