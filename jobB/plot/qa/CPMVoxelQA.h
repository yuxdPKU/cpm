#ifndef CPM_VOXEL_QA_TOOLS_H
#define CPM_VOXEL_QA_TOOLS_H

// Reuse the exact production solver/hash; no private trackreco ABI is needed.
#include <TFile.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2F.h>
#include <TH3D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>

#include <array>
#include <fstream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>

#include "../../../module/CPMReconstructionHelper.cc"
#include "CPMGeometryTree.h"

R__LOAD_LIBRARY(libphool.so)
R__LOAD_LIBRARY(libtpccalib.so)

namespace cpm_voxel_qa
{
using Helper = CPMReconstructionHelper;
using Sums = Helper::CorrectionAccumulator;
using Key = Helper::EventTrackKey;
const char* const components[] = {"dR", "rdPhi", "dZ"};

struct Grid
{
  int np = 0, nr = 0, nz = 0;
  double rmin = 0., rmax = 0., zmin = 0., zmax = 0.;
  int id(int p, int r, int z) const { return (p * nr + r) * nz + z; }
  std::array<int, 3> index(int id) const { return {id / (nr * nz), id / nz % nr, id % nz}; }
  TVector3 center(int id) const
  {
    const auto v = index(id);
    const double phi = (v[0] + .5) * Helper::Pi * 2. / np;
    const double r = rmin + (v[1] + .5) * (rmax - rmin) / nr;
    return {r * std::cos(phi), r * std::sin(phi), zmin + (v[2] + .5) * (zmax - zmin) / nz};
  }
  std::string path(int id) const
  {
    auto v = index(id);
    const bool pos = v[2] >= nz / 2;
    return Form("Voxels/%s/P%d_R%d_Z%d", pos ? "posz" : "negz", v[0] + 2, v[1] + 2,
                (pos ? v[2] - nz / 2 : v[2]) + 2);
  }
  int locate(double phi, double r, double z) const
  {
    phi = std::fmod(phi, 2. * Helper::Pi);
    if (phi < 0.) phi += 2. * Helper::Pi;
    if (r < rmin || r >= rmax || z < zmin || z >= zmax) return -1;
    return id(int(phi * np / (2. * Helper::Pi)), int((r - rmin) * nr / (rmax - rmin)),
              int((z - zmin) * nz / (zmax - zmin)));
  }
};

struct Record
{
  Key key;
  ULong64_t hash = 0, cluskey = 0, ordinal = 0;
  int charge = 0;
  float pt = 0.;
  std::array<double, 12> geometry{};  // state xyz, momentum xyz, offset xyz, voxel xyz
  TVector3 state() const { return {geometry[0], geometry[1], geometry[2]}; }
  TVector3 momentum() const { return {geometry[3], geometry[4], geometry[5]}; }
  TVector3 offset() const { return {geometry[6], geometry[7], geometry[8]}; }
  TVector3 center() const { return {geometry[9], geometry[10], geometry[11]}; }
  Helper::PairInput input() const { return {charge, pt, state(), momentum(), offset()}; }
};

inline bool Closer(const Record& a, const Record& b)
{
  const double x = a.offset().Mag2(), y = b.offset().Mag2();
  if (std::isfinite(x) != std::isfinite(y)) return std::isfinite(x);
  if (std::isfinite(x) && x != y) return x < y;
  if (a.cluskey != b.cluskey) return a.cluskey < b.cluskey;
  return a.ordinal < b.ordinal;
}

struct QA
{
  std::array<std::unique_ptr<TH1D>, 3> raw, weighted;
  std::unique_ptr<TH1D> dca, logWeight, recordDz;
  std::unique_ptr<TH2F> drAngle, drDca;
  std::unique_ptr<cpm_geometry::Example> example;
  std::vector<Sums> scans;
  ULong64_t records = 0, selected = 0, candidates = 0, invalid = 0, accepted = 0;
};

inline Grid Metadata(TFile& file)
{
  auto* t = dynamic_cast<TTree*>(file.Get("cpm_metadata"));
  if (!t || !t->GetEntries()) throw std::runtime_error("Missing cpm_metadata");
  Grid g;
  t->SetBranchAddress("phi_bins", &g.np);
  t->SetBranchAddress("r_bins", &g.nr);
  t->SetBranchAddress("z_bins", &g.nz);
  t->SetBranchAddress("r_min", &g.rmin);
  t->SetBranchAddress("r_max", &g.rmax);
  t->SetBranchAddress("z_min", &g.zmin);
  t->SetBranchAddress("z_max", &g.zmax);
  t->GetEntry(0);
  t->ResetBranchAddresses();
  if (g.np < 1 || g.nr < 1 || g.nz < 2 || g.nz % 2 || g.rmin >= g.rmax ||
      std::abs(g.zmin + g.zmax) > 1.e-6)
    throw std::runtime_error("Unsupported CPM grid");
  return g;
}

inline bool SameGrid(const Grid& a, const Grid& b)
{
  return a.np == b.np && a.nr == b.nr && a.nz == b.nz && std::abs(a.rmin - b.rmin) < 1.e-8 &&
         std::abs(a.rmax - b.rmax) < 1.e-8 && std::abs(a.zmin - b.zmin) < 1.e-8 &&
         std::abs(a.zmax - b.zmax) < 1.e-8;
}

inline std::vector<std::string> FileList(const char* path)
{
  if (TString(path).EndsWith(".root")) return {path};
  std::ifstream input(path);
  if (!input) throw std::runtime_error("Cannot open input list");
  std::vector<std::string> files;
  std::string line;
  while (std::getline(input, line))
  {
    std::istringstream row(line);
    std::string name;
    row >> name;
    if (!name.empty() && name[0] != '#') files.push_back(name);
  }
  if (files.empty()) throw std::runtime_error("Empty input list");
  return files;
}

inline unsigned long long MemoryValue(const std::string& path)
{
  unsigned long long value = 0;
  std::ifstream(path) >> value;  // Missing files and cgroup v2 "max" both give zero.
  return value < (1ULL << 60) ? value : 0;
}

inline std::array<unsigned long long, 2> CgroupMemory()
{
  std::array<unsigned long long, 2> result{};  // limit, usage, in bytes
  std::ifstream input("/proc/self/cgroup");
  std::string line;
  while (std::getline(input, line))
  {
    const auto first = line.find(':'), second = line.find(':', first + 1);
    if (first == std::string::npos || second == std::string::npos) continue;
    const bool unified = line.substr(0, second) == "0:";
    if (!unified && line.substr(first + 1, second - first - 1).find("memory") == std::string::npos)
      continue;
    const std::string root = unified ? "/sys/fs/cgroup" : "/sys/fs/cgroup/memory";
    std::string path = line.substr(second + 1);
    while (true)
    {
      const std::string directory = root + (path == "/" ? "" : path);
      const auto limit =
          MemoryValue(directory + (unified ? "/memory.max" : "/memory.limit_in_bytes"));
      if (limit && (!result[0] || limit < result[0]))
        result = {limit, MemoryValue(directory +
                                     (unified ? "/memory.current" : "/memory.usage_in_bytes"))};
      if (path.empty() || path == "/") break;
      path = path.substr(0, path.find_last_of('/'));
    }
  }
  return result;
}

inline void MemoryDiagnostics(bool force = false)
{
  ProcInfo_t process;
  if (gSystem->GetProcInfo(&process) != 0) return;
  const double rss = process.fMemResident / 1024.;
  double total = 0., available = 0.;
  std::ifstream input("/proc/meminfo");
  std::string line;
  while (std::getline(input, line))
  {
    std::istringstream row(line);
    std::string key;
    unsigned long long kib = 0;
    row >> key >> kib;
    if (key == "MemTotal:") total = kib / 1024.;
    if (key == "MemAvailable:") available = kib / 1024.;
  }
  const auto group = CgroupMemory();
  const bool pressure = (total > 0. && available < std::max(1024., total * .03)) ||
                        (total > 0. && rss > total * .9) ||
                        (group[0] && double(group[1]) > .9 * group[0]);
  static Long64_t lastReport = 0;
  static double lastRss = -1.;
  const Long64_t now = static_cast<Long64_t>(gSystem->Now());
  if (!force && lastReport && now - lastReport < 60000 && std::abs(rss - lastRss) < 256.) return;
  auto& stream = pressure ? std::cerr : std::cout;
  stream << (pressure ? "[memory warning] " : "[memory] ") << "RSS=" << rss
         << " MiB, node available=" << available << " MiB, node total=" << total << " MiB";
  if (group[0])
    stream << ", cgroup usage/limit=" << group[1] / 1048576. << "/" << group[0] / 1048576.
           << " MiB";
  if (pressure) stream << "; memory pressure detected, continuing (no software RSS cutoff)";
  stream << std::endl;
  lastReport = now;
  lastRss = rss;
}

inline void Book(QA& qa, int id, double range, double maxDca, int bins)
{
  for (int i = 0; i < 3; ++i)
  {
    qa.raw[i] =
        std::make_unique<TH1D>(Form("%s_raw_%d", components[i], id), "", bins, -range, range);
    qa.weighted[i] =
        std::make_unique<TH1D>(Form("%s_weighted_%d", components[i], id), "", bins, -range, range);
    qa.raw[i]->SetDirectory(nullptr);
    qa.raw[i]->Sumw2(false);
    qa.weighted[i]->SetDirectory(nullptr);
    qa.weighted[i]->Sumw2();
  }
  qa.dca =
      std::make_unique<TH1D>(Form("dca_%d", id), "Valid candidates;DCA [cm];Pairs", 64, 0., maxDca);
  qa.logWeight = std::make_unique<TH1D>(
      Form("weight_%d", id), "Base-cut pairs;log_{10}(1/(p_{T}^{+}p_{T}^{-}));Pairs", 64, -4., 2.);
  qa.drAngle = std::make_unique<TH2F>(Form("dr_angle_%d", id),
                                      "Base-cut pairs;sin#theta at input states;#Delta R [cm]", 32,
                                      0., 1., 32, -range, range);
  qa.drDca =
      std::make_unique<TH2F>(Form("dr_dca_%d", id), "Valid candidates;DCA [cm];#Delta R [cm]", 32,
                             0., maxDca, 32, -range, range);
  qa.recordDz =
      std::make_unique<TH1D>(Form("record_dz_%d", id),
                             "Selected records;cluster z - state z [cm];Records", 160, -80., 80.);
  qa.recordDz->SetDirectory(nullptr);
  qa.dca->SetDirectory(nullptr);
  qa.logWeight->SetDirectory(nullptr);
  qa.drAngle->SetDirectory(nullptr);
  qa.drDca->SetDirectory(nullptr);
  qa.drAngle->Sumw2(false);
  qa.drDca->Sumw2(false);
}

inline void Add(Sums& sums, const Helper::PairResult& pair, const TVector3& c, double weight)
{
  sums.add(pair.delta_r, pair.delta_rphi, pair.delta_phi, pair.delta_z, pair.dca, weight, c.X(),
           c.Y(), c.Z());
}

inline std::array<double, 3> Mean(const Sums& sums)
{
  if (sums.sum_pair_weight <= 0.) return {0., 0., 0.};
  return {sums.sum_weighted_delta_r / sums.sum_pair_weight,
          sums.sum_weighted_delta_phi / sums.sum_pair_weight,
          sums.sum_weighted_delta_z / sums.sum_pair_weight};
}

}  // namespace cpm_voxel_qa
#endif
