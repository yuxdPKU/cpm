#include <TH3.h>
#include <TTreeIndex.h>

#include <iostream>
#include <set>

#include "CPMGeometryTree.h"

void CheckCPMGeometryTree(const char* input)
{
  TFile file(input, "READ");
  if (file.IsZombie() || file.TestBit(TFile::kRecovered))
    throw std::runtime_error("Incomplete QA ROOT file");
  auto* tree = dynamic_cast<TTree*>(file.Get("geometry_examples"));
  if (!tree) throw std::runtime_error("Missing geometry parameter TTree");
  Long64_t expected = 0;
  for (const char* side : {"posz", "negz"})
  {
    auto* counts = dynamic_cast<TH3*>(file.Get(Form("hentries_%s", side)));
    if (!counts) throw std::runtime_error("Missing entries TH3");
    for (const char* name : {"hIntDistortionR", "hIntDistortionP", "hIntDistortionZ"})
      if (!dynamic_cast<TH3*>(file.Get(Form("%s_%s", name, side))))
        throw std::runtime_error("Missing distortion TH3");
    for (int p = 2; p < counts->GetNbinsX(); ++p)
      for (int r = 2; r < counts->GetNbinsY(); ++r)
        for (int z = 2; z < counts->GetNbinsZ(); ++z)
          expected += counts->GetBinContent(p, r, z) > 0.;
  }
  if (tree->GetEntries() != expected)
    throw std::runtime_error("Geometry coverage differs from accepted voxel count");
  if (expected && !tree->GetTreeIndex()) throw std::runtime_error("Missing geometry voxel index");
  if (cpm_geometry::Integer(file, "geometry_schema_version") != cpm_geometry::kSchemaVersion)
    throw std::runtime_error("Wrong geometry schema");
  cpm_geometry::Example row;
  cpm_geometry::Branches(*tree, row, true);
  const double cut = cpm_geometry::Number(file, "base_dca");
  const double limit = cpm_geometry::Number(file, "geometry_path_limit");
  std::set<int> seen;
  for (Long64_t entry = 0; entry < tree->GetEntries(); ++entry)
  {
    if (tree->GetEntry(entry) <= 0) throw std::runtime_error("Cannot read geometry row");
    if (!seen.insert(row.voxel_id).second || row.status != 0 || row.dca > cut ||
        std::abs(row.s) > limit + 1.e-10 || std::abs(row.t) > limit + 1.e-10 ||
        row.charge_plus <= 0 || row.charge_minus >= 0)
      throw std::runtime_error("Invalid or duplicate geometry example");
    auto* counts = static_cast<TH3*>(file.Get(row.side ? "hentries_posz" : "hentries_negz"));
    if (row.phi_bin < 2 || row.phi_bin >= counts->GetNbinsX() || row.r_bin < 2 ||
        row.r_bin >= counts->GetNbinsY() || row.z_bin < 2 || row.z_bin >= counts->GetNbinsZ() ||
        counts->GetBinContent(row.phi_bin, row.r_bin, row.z_bin) <= 0.)
      throw std::runtime_error("Geometry example/bin mismatch");
    const int half = counts->GetNbinsZ() - 2, nr = counts->GetNbinsY() - 2;
    const int expectedId =
        ((row.phi_bin - 2) * nr + row.r_bin - 2) * (2 * half) + row.z_bin - 2 + row.side * half;
    if (row.voxel_id != expectedId || (row.side != 0 && row.side != 1))
      throw std::runtime_error("Wrong native voxel ID");
    for (const auto* values : {&row.center, &row.origin_plus, &row.momentum_plus, &row.origin_minus,
                               &row.momentum_minus, &row.point_plus, &row.point_minus})
      for (double value : *values)
        if (!std::isfinite(value)) throw std::runtime_error("Non-finite geometry data");
  }
  tree->ResetBranchAddresses();
  std::cout << "VALIDATED geometry_entries=" << expected
            << " compressed_tree_bytes=" << tree->GetZipBytes() << " file_bytes=" << file.GetSize()
            << std::endl;
}
