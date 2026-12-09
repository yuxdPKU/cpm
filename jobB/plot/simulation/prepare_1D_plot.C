#include "utilities.h"
#include <TSystem.h>
#include <stdexcept>

// Defaults preserve the original CPM workflow; pass runs/names to compare fits.
void prepare_1D_plot(
    std::vector<int> runs = {29},
    std::vector<TString> names = {"Sim_Reco_TruthSeedingFitting_DISTORTIONINPUTtrue", "Sim_Reco_TruthSeedingFitting_DISTORTIONINPUTfalse", "Sim_Reco_CA_Acts_DISTORTIONINPUTtrue", "Sim_Reco_CA_Acts_DISTORTIONINPUTfalse", "Sim_Reco_CA_Acts_legacyExtra_DISTORTIONINPUTtrue", "Sim_Reco_CA_Acts_legacyExtra_DISTORTIONINPUTfalse", "Sim_Reco_CA_Acts_SiTpot_DISTORTIONINPUTtrue", "Sim_Reco_CA_Acts_SiTpot_DISTORTIONINPUTfalse", "Sim_Reco_CA_Acts_legacyExtra_SiTpot_DISTORTIONINPUTtrue", "Sim_Reco_CA_Acts_legacyExtra_SiTpot_DISTORTIONINPUTfalse", "Sim_Reco_CA_Acts_SiTpot_DISTORTIONINPUTtrue_ApplyCorr"},
    std::vector<TString> radialComponents = {},
    const TString weightType = "unweighted")
{
  gStyle->SetOptStat(0);
  TGaxis::SetMaxDigits(3);
  const int nruns = runs.size(), ntypes = names.size();
  if (!nruns || !ntypes) return;
  if (radialComponents.empty()) radialComponents.resize(ntypes);
  if (radialComponents.size() != names.size())
    throw std::runtime_error("Provide one radial component per dataset");
  for (const auto& component : radialComponents)
    if (!component.IsNull() && component != "RP" && component != "ZR")
      throw std::runtime_error("Radial component must be empty, RP or ZR");
  auto profileTag = [&](int type, int runIndex)
  {
    TString tag = names[type];
    if (!radialComponents[type].IsNull()) tag += "_" + radialComponents[type];
    tag += Form("_%d", runs[runIndex]);
    return tag;
  };
  for (const auto run : runs)
    for (int type = 0; type < ntypes; ++type)
    {
      const TString filename = Form("../../output/%s/run%d_CPM_%s_maxdca0p2_B3_average_correction_histograms.root", names[type].Data(), run, weightType.Data());
      TFile map(filename, "READ");
      if (map.IsZombie() || !ReadRadialMap(&map, "posz", radialComponents[type]) ||
          !ReadRadialMap(&map, "negz", radialComponents[type]))
      {
        std::cerr << "Missing map/radial component: " << filename
                  << ", component=" << radialComponents[type] << std::endl;
        return;
      }
    }
  std::vector<std::vector<oneDHist>> hists(ntypes, std::vector<oneDHist>(nruns));
  std::vector<std::vector<twoDHist>> hists_rz(ntypes, std::vector<twoDHist>(nruns));
  std::vector<std::vector<twoDHist>> hists_pr(ntypes, std::vector<twoDHist>(nruns));
  std::vector<std::vector<twoDHist>> hists_pz(ntypes, std::vector<twoDHist>(nruns));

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
          draw1Dmap_atZ(Form("../../output/%s/run%d_CPM_%s_maxdca0p2_B3_average_correction_histograms.root", names[i].Data(), runs[j], weightType.Data()), profileTag(i, j), selectZ, selectPhi, hists[i][j], kBlack, false, 1, true, radialComponents[i]);
	}
      }

      TFile* ofile = new TFile(Form("Rootfiles/hist_1Dr_Z%d_%s.root",(int)selectZ,phiType[itype].Data()),"recreate");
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
          draw1Dmap_atR(Form("../../output/%s/run%d_CPM_%s_maxdca0p2_B3_average_correction_histograms.root", names[i].Data(), runs[j], weightType.Data()), profileTag(i, j), selectR, selectPhi, hists[i][j], kBlack, false, 1, true, radialComponents[i]);
        }
      }

      TFile* ofile = new TFile(Form("Rootfiles/hist_1Dz_R%d_%s.root",(int)selectR,phiType[itype].Data()),"recreate");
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
        draw2Dmap_atP(Form("../../output/%s/run%d_CPM_%s_maxdca0p2_B3_average_correction_histograms.root", names[i].Data(), runs[j], weightType.Data()), profileTag(i, j), selectPhi, hists_rz[i][j], false, true, radialComponents[i]);
      }
    }
    TFile* ofile = new TFile(Form("Rootfiles/hist_2Drz_%s.root",phiType[itype].Data()),"recreate");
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
  std::vector<float> selectRs={70, 65, 60, 55, 50, 45, 40, 35, 30};
  std::vector<float> selectZs={5, 10, 15, 30, 60};
  for (const auto& selectR : selectRs)
  {
    for (const auto& selectZ : selectZs)
    {
      for (int i=0; i<ntypes; i++)
      {
        for (int j=0; j<nruns; j++)
        {
          draw1Dmap_atRZ(Form("../../output/%s/run%d_CPM_%s_maxdca0p2_B3_average_correction_histograms.root", names[i].Data(), runs[j], weightType.Data()), profileTag(i, j), selectR, selectZ, hists[i][j], kBlack, false, 1, true, radialComponents[i]);
        }
      }

      TFile* ofile = new TFile(Form("Rootfiles/hist_1Dp_R%d_Z%d.root",(int)selectR,(int)selectZ),"recreate");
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
        draw2Dmap_atZ(Form("../../output/%s/run%d_CPM_%s_maxdca0p2_B3_average_correction_histograms.root", names[i].Data(), runs[j], weightType.Data()), profileTag(i, j), selectZ, hists_pr[i][j], false, true, radialComponents[i]);
      }
    }

    TFile* ofile = new TFile(Form("Rootfiles/hist_2Dpr_Z%d.root",(int)selectZ),"recreate");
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
        draw2Dmap_atR(Form("../../output/%s/run%d_CPM_%s_maxdca0p2_B3_average_correction_histograms.root", names[i].Data(), runs[j], weightType.Data()), profileTag(i, j), selectR, hists_pz[i][j], false, true, radialComponents[i]);
      }
    }

    TFile* ofile = new TFile(Form("Rootfiles/hist_2Dpz_R%d.root",(int)selectR),"recreate");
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
