#include "CPMVoxelQA.h"

namespace cpm_voxel_qa
{
using Records = std::map<int, std::vector<Record>>;
using Results = std::map<int, QA>;

Long64_t ReadFile(const std::string& filename, Grid& grid, Records& records, ULong64_t& ordinal)
{
  TFile file(filename.c_str(), "READ");
  if (file.IsZombie()) throw std::runtime_error("Cannot open " + filename);
  const auto current = Metadata(file);
  if (!grid.np)
    grid = current;
  else if (!SameGrid(grid, current))
    throw std::runtime_error("Input grids differ: " + filename);
  auto* tree = dynamic_cast<TTree*>(file.Get("cpm_qa_records"));
  if (!tree)
    throw std::runtime_error("Missing cpm_qa_records: " + filename +
                             "; enable Job A write_qa_records");
  if (!tree->GetEntries()) return 0;
  tree->SetBranchStatus("*", 0);
  for (const char* b : {"cluster_source",
                        "track_source",
                        "run",
                        "segment",
                        "sync_event",
                        "event_sequence",
                        "stream_event_ordinal",
                        "track_id",
                        "cluskey",
                        "charge",
                        "pt",
                        "iphi",
                        "ir",
                        "iz",
                        "state_x",
                        "state_y",
                        "state_z",
                        "state_px",
                        "state_py",
                        "state_pz",
                        "offset_x",
                        "offset_y",
                        "offset_z",
                        "voxel_x",
                        "voxel_y",
                        "voxel_z"})
  {
    if (!tree->GetBranch(b)) throw std::runtime_error(std::string("Missing QA branch: ") + b);
    tree->SetBranchStatus(b, 1);
  }
  TTreeReader reader(tree);
  TTreeReaderValue<std::string> cs(reader, "cluster_source"), ts(reader, "track_source");
  TTreeReaderValue<int> run(reader, "run"), segment(reader, "segment"), sync(reader, "sync_event"),
      event(reader, "event_sequence"), charge(reader, "charge"), p(reader, "iphi"), r(reader, "ir"),
      z(reader, "iz");
  TTreeReaderValue<ULong64_t> stream(reader, "stream_event_ordinal");
  TTreeReaderValue<UInt_t> track(reader, "track_id");
  TTreeReaderValue<TrkrDefs::cluskey> cluskey(reader, "cluskey");
  TTreeReaderValue<float> pt(reader, "pt");
  TTreeReaderValue<double> sx(reader, "state_x"), sy(reader, "state_y"), sz(reader, "state_z"),
      px(reader, "state_px"), py(reader, "state_py"), pz(reader, "state_pz"),
      ox(reader, "offset_x"), oy(reader, "offset_y"), oz(reader, "offset_z"), vx(reader, "voxel_x"),
      vy(reader, "voxel_y"), vz(reader, "voxel_z");
  Long64_t count = 0;
  TrackStateRecord hashRecord;
  while (reader.Next())
  {
    if (*p < 0 || *p >= grid.np || *r < 0 || *r >= grid.nr || *z < 0 || *z >= grid.nz)
      throw std::runtime_error("Invalid native voxel index");
    Record row;
    row.key = {*cs, *ts, *run, *segment, *sync, *event, *stream, *track};
    row.cluskey = *cluskey;
    row.charge = *charge;
    row.pt = *pt;
    row.ordinal = ordinal++;
    row.geometry = {*sx, *sy, *sz, *px, *py, *pz, *ox, *oy, *oz, *vx, *vy, *vz};
    hashRecord.event_ref = {*cs, *ts, *run, *segment, *sync, *event, *stream};
    hashRecord.track_ref.track_id = *track;
    hashRecord.cluster_ref.cluskey = *cluskey;
    row.hash = Helper::record_selection_hash(hashRecord);
    records[grid.id(*p, *r, *z)].push_back(std::move(row));
    ++count;
    if (count % 50000 == 0) MemoryDiagnostics();
  }
  if (count != tree->GetEntries()) throw std::runtime_error("QA reader/type error: " + filename);
  return count;
}

void KeepExample(QA& qa, const Record& a, const Record& b, const Helper::PairResult& pair,
                 double angle, const Helper::PairOptions& options)
{
  if (qa.example) return;
  auto e = std::make_unique<cpm_geometry::Example>();
  e->center = cpm_geometry::Coordinates(a.center());
  e->origin_plus = cpm_geometry::Coordinates(a.state() - a.offset());
  e->origin_minus = cpm_geometry::Coordinates(b.state() - b.offset());
  e->momentum_plus = cpm_geometry::Coordinates(a.momentum());
  e->momentum_minus = cpm_geometry::Coordinates(b.momentum());
  e->charge_plus = a.charge;
  e->charge_minus = b.charge;
  e->point_plus = cpm_geometry::Coordinates(pair.point_a);
  e->point_minus = cpm_geometry::Coordinates(pair.point_b);
  e->s = pair.s;
  e->t = pair.t;
  e->dca = pair.dca;
  e->sin_angle = angle;
  e->status = int(pair.status);
  e->line_fallback = pair.used_line_fallback;
  e->solver = options.solver == Helper::PairSolver::Helix ? 1 : 0;
  qa.example = std::move(e);
}

void Process(Records& input, Results& output, const Grid& grid, const Helper::PairOptions& options,
             double baseDca, bool weighted, const std::vector<double>& cuts,
             const std::set<int>& geometry, bool allGeometry, unsigned int batchSize,
             unsigned int minCharge, int histogramBins)
{
  while (!input.empty())
  {
    auto first = input.begin();
    const int id = first->first;
    auto records = std::move(first->second);
    input.erase(first);
    QA& qa = output[id];
    if (qa.scans.empty()) qa.scans.resize(cuts.size());
    qa.records += records.size();
    std::map<Key, const Record*> closest;
    for (const auto& r : records)
    {
      if (!Helper::pair_has_good_pt(r.charge, r.pt, options.min_pt)) continue;
      auto found = closest.emplace(r.key, &r);
      if (!found.second && Closer(r, *found.first->second)) found.first->second = &r;
    }
    std::vector<const Record*> selected;
    for (const auto& item : closest) selected.push_back(item.second);
    qa.selected += selected.size();
    std::stable_sort(selected.begin(), selected.end(),
                     [](const Record* a, const Record* b)
                     {
                       return std::tie(a->hash, a->key.track_id, a->cluskey) <
                              std::tie(b->hash, b->key.track_id, b->cluskey);
                     });
    std::vector<const Record*> plus, minus;
    for (auto r : selected) (r->charge > 0 ? plus : minus).push_back(r);
    if (plus.size() < minCharge || minus.size() < minCharge) continue;
    if (!qa.raw[0])
      Book(qa, id, options.max_midpoint_distance * 1.1, cuts.back() * 1.05, histogramBins);
    for (auto r : selected) qa.recordDz->Fill(r->center().Z() + r->offset().Z() - r->state().Z());
    std::size_t ip = 0, im = 0;
    while (ip < plus.size() && im < minus.size())
    {
      const std::size_t np = std::min<std::size_t>(batchSize, plus.size() - ip),
                        nm = std::min<std::size_t>(batchSize, minus.size() - im);
      if (np < minCharge || nm < minCharge) break;
      for (std::size_t a = 0; a < np; ++a)
        for (std::size_t b = 0; b < nm; ++b)
        {
          const Record& pos = *plus[ip + a];
          const Record& neg = *minus[im + b];
          if (pos.key == neg.key) continue;
          ++qa.candidates;
          const auto pair = Helper::compute_pair(pos.input(), neg.input(), pos.center(), options);
          const double angle = pos.momentum().Unit().Cross(neg.momentum().Unit()).Mag();
          if (!pair.accepted())
          {
            ++qa.invalid;
            continue;
          }
          qa.dca->Fill(pair.dca);
          qa.drDca->Fill(pair.dca, pair.delta_r);
          const double weight = weighted ? pair.pair_weight : 1.;
          for (std::size_t cut = 0; cut < cuts.size(); ++cut)
            if (pair.dca <= cuts[cut]) Add(qa.scans[cut], pair, pos.center(), weight);
          if (pair.dca > baseDca) continue;
          ++qa.accepted;
          if (!qa.example && (allGeometry || geometry.count(id)))
            KeepExample(qa, pos, neg, pair, angle, options);
          const double value[] = {pair.delta_r, pair.delta_rphi, pair.delta_z};
          for (int c = 0; c < 3; ++c)
          {
            qa.raw[c]->Fill(value[c]);
            qa.weighted[c]->Fill(value[c], pair.pair_weight);
          }
          qa.drAngle->Fill(angle, pair.delta_r);
          qa.logWeight->Fill(std::log10(pair.pair_weight));
        }
      ip += np;
      im += nm;
    }
    if (output.size() % 256 == 0) MemoryDiagnostics();
  }
}

void Write(TFile& file, const Grid& grid, Results& results, const std::vector<double>& cuts,
           double baseDca, const Helper::PairOptions& options)
{
  const std::size_t base = std::find(cuts.begin(), cuts.end(), baseDca) - cuts.begin();
  std::array<std::unique_ptr<TH3D>, 4> maps;
  const char* names[] = {"hentries", "hIntDistortionR", "hIntDistortionP", "hIntDistortionZ"};
  for (int c = 0; c < 4; ++c)
  {
    maps[c] = std::make_unique<TH3D>(names[c], "", grid.np, 0., 2. * Helper::Pi, grid.nr, grid.rmin,
                                     grid.rmax, grid.nz, grid.zmin, grid.zmax);
    maps[c]->SetDirectory(nullptr);
    maps[c]->Sumw2();
  }
  file.cd();
  cpm_geometry::Example geometryRow;
  TTree geometryTree(
      "geometry_examples",
      "One accepted pair per voxel; trajectory parameters and solved closest points");
  cpm_geometry::Branches(geometryTree, geometryRow);
  std::size_t written = 0;
  for (auto& item : results)
  {
    const int id = item.first;
    QA& qa = item.second;
    const auto index = grid.index(id);
    const auto value = qa.scans.empty() ? std::array<double, 3>{0., 0., 0.} : Mean(qa.scans[base]);
    maps[0]->SetBinContent(index[0] + 1, index[1] + 1, index[2] + 1, qa.accepted);
    for (int c = 0; c < 3; ++c)
      maps[c + 1]->SetBinContent(index[0] + 1, index[1] + 1, index[2] + 1, value[c]);
    TDirectory* d = &file;
    std::istringstream path(grid.path(id));
    std::string part;
    while (std::getline(path, part, '/'))
    {
      auto* next = d->GetDirectory(part.c_str());
      d = next ? next : d->mkdir(part.c_str());
    }
    d->cd();
    TParameter<Long64_t>("records", qa.records).Write();
    TParameter<Long64_t>("selected_records", qa.selected).Write();
    TParameter<Long64_t>("candidate_pairs", qa.candidates).Write();
    TParameter<Long64_t>("invalid_poca", qa.invalid).Write();
    TParameter<Long64_t>("accepted_pairs", qa.accepted).Write();
    const auto center = grid.center(id);
    TParameter<double>("phi", center.Phi() < 0 ? center.Phi() + 2. * Helper::Pi : center.Phi())
        .Write();
    TParameter<double>("r", center.Perp()).Write();
    TParameter<double>("z", center.Z()).Write();
    for (int c = 0; c < 3; ++c)
    {
      TParameter<double>((std::string("map_") + components[c]).c_str(),
                         c == 1 ? center.Perp() * value[1] : value[c])
          .Write();
      if (qa.raw[c])
      {
        qa.raw[c]->Write((std::string(components[c]) + "_raw").c_str());
        qa.weighted[c]->Write((std::string(components[c]) + "_weighted").c_str());
      }
    }
    if (qa.dca)
    {
      qa.dca->Write("dca");
      qa.logWeight->Write("log_weight");
      qa.drAngle->Write("dR_vs_sin_angle");
      qa.drDca->Write("dR_vs_dca");
      qa.recordDz->Write("record_dz");
    }
    for (int c = 0; c < 3; ++c)
    {
      TGraphErrors graph;
      TGraph counts;
      for (std::size_t cut = 0; cut < qa.scans.size(); ++cut)
      {
        const auto& sum = qa.scans[cut];
        counts.SetPoint(cut, cuts[cut], sum.entries);
        if (!sum.entries) continue;
        const auto mean = Mean(sum);
        const double moment = c == 0   ? sum.sum_weighted_delta_r2
                              : c == 1 ? sum.sum_weighted_delta_phi2
                                       : sum.sum_weighted_delta_z2;
        const double rms =
            std::sqrt(std::max(0., moment / sum.sum_pair_weight - mean[c] * mean[c]));
        int point = graph.GetN();
        graph.SetPoint(point, cuts[cut], mean[c]);
        graph.SetPointError(point, 0., rms);
      }
      graph.Write((std::string("scan_") + (c == 0 ? "dR" : c == 1 ? "dPhi" : "dZ")).c_str());
      if (c == 0) counts.Write("scan_entries");
    }
    if (qa.example)
    {
      geometryRow = *qa.example;
      geometryRow.voxel_id = id;
      geometryRow.side = index[2] >= grid.nz / 2;
      geometryRow.phi_bin = index[0] + 2;
      geometryRow.r_bin = index[1] + 2;
      geometryRow.z_bin = (geometryRow.side ? index[2] - grid.nz / 2 : index[2]) + 2;
      geometryTree.Fill();
    }
    qa = QA{};  // Release histograms as soon as this voxel has been serialized.
    if (++written % 256 == 0) MemoryDiagnostics();
  }
  struct DirectoryGuard
  {
    bool previous = TH1::AddDirectoryStatus();
    DirectoryGuard() { TH1::AddDirectory(false); }
    ~DirectoryGuard() { TH1::AddDirectory(previous); }
  } directoryGuard;
  file.cd();
  if (geometryTree.GetEntries()) geometryTree.BuildIndex("voxel_id");
  geometryTree.Write();
  TParameter<int>("geometry_schema_version", cpm_geometry::kSchemaVersion).Write();
  TParameter<int>("geometry_evaluator_version", cpm_geometry::kEvaluatorVersion).Write();
  TParameter<int>("geometry_sample_points", 101).Write();
  TParameter<double>("geometry_bz", options.magnetic_field_z).Write();
  TParameter<double>("geometry_path_limit", options.max_abs_path).Write();
  TNamed("geometry_selection",
         "first base-DCA accepted pair in deterministic file/chunk/batch order; no example for "
         "voxels without accepted pairs")
      .Write();
  TNamed("geometry_model",
         "uniform Bz helix position model v1; omega=-q*0.003*Bz/|p|; signed 3D arc length in cm; "
         "stored closest points are not re-solved")
      .Write();
  for (int c = 0; c < 4; ++c) Helper::write_guarded_histograms(file, maps[c].get(), names[c]);
}
}  // namespace cpm_voxel_qa

// One pass over raw Job A QA; production-like bounded chunks, no pair tree in RAM.
void prepare_cpm_voxel_qa(
    const char* inputList = "../../list/list_run79516_CPM_data_reco_FITacts_USEMMSfalse.txt",
    const char* output = "CPM_voxel_qa.root", double baseDca = .2, bool weighted = false,
    const char* solver = "helix", Long64_t chunkRecords = 500000, Long64_t maxFiles = -1,
    std::vector<double> dcaCuts = {.05, .1, .2, .3, .5},
    std::vector<std::array<double, 3>> geometryPoints = {{3.5, 35., 5.}},
    double legacyMemoryMiB = 0., int histogramBins = 120, unsigned int batchSize = 10,
    bool allVoxelGeometry = true)
try
{
  using namespace cpm_voxel_qa;
  if (legacyMemoryMiB != 0.)
    std::cout << "Legacy memoryMiB argument is ignored; no software RSS limit is enforced."
              << std::endl;
  MemoryDiagnostics(true);
  if (chunkRecords < 1 || histogramBins < 10 || batchSize < 2 || !std::isfinite(baseDca) ||
      baseDca < 0.)
    throw std::runtime_error("Invalid QA options");
  for (double cut : dcaCuts)
    if (!std::isfinite(cut) || cut < 0.) throw std::runtime_error("Invalid DCA threshold");
  dcaCuts.push_back(baseDca);
  std::sort(dcaCuts.begin(), dcaCuts.end());
  dcaCuts.erase(std::unique(dcaCuts.begin(), dcaCuts.end()), dcaCuts.end());
  if (dcaCuts.back() <= 0.) throw std::runtime_error("Need a positive scan threshold");
  if (!gSystem->AccessPathName(output))
    throw std::runtime_error("Output exists; refusing overwrite");
  auto files = FileList(inputList);
  if (maxFiles >= 0 && std::size_t(maxFiles) < files.size()) files.resize(maxFiles);
  if (files.empty()) throw std::runtime_error("No selected input files");
  Helper::PairOptions options;
  bool ok = false;
  options.solver = Helper::solver_from_string(solver, ok);
  if (!ok) throw std::runtime_error("Unknown solver");
  options.max_pair_dca = 1.e6;  // apply all DCA cuts to the same geometrically valid pair pool
  Grid grid;
  Records records;
  Results results;
  std::set<int> geometry;
  ULong64_t ordinal = 0;
  Long64_t loaded = 0;
  int chunks = 0;
  for (std::size_t file = 0; file < files.size(); ++file)
  {
    loaded += ReadFile(files[file], grid, records, ordinal);
    if (geometry.empty())
      for (const auto& p : geometryPoints)
      {
        int id = grid.locate(p[0], p[1], p[2]);
        if (id >= 0) geometry.insert(id);
      }
    MemoryDiagnostics();
    if (loaded >= chunkRecords || file + 1 == files.size())
    {
      Process(records, results, grid, options, baseDca, weighted, dcaCuts, geometry,
              allVoxelGeometry, batchSize, 2, histogramBins);
      loaded = 0;
      ++chunks;
      MemoryDiagnostics();
    }
    std::cout << "Input " << file + 1 << "/" << files.size() << ", voxels=" << results.size()
              << ", chunks=" << chunks << std::endl;
  }
  gSystem->mkdir(gSystem->DirName(output), true);
  TFile result(output, "CREATE");
  if (result.IsZombie()) throw std::runtime_error("Cannot create QA output");
  Write(result, grid, results, dcaCuts, baseDca, options);
  result.cd();
  TParameter<double>("base_dca", baseDca).Write();
  TParameter<int>("weighted_map", weighted).Write();
  TParameter<int>("chunks", chunks).Write();
  TParameter<Long64_t>("input_records", ordinal).Write();
  TParameter<Long64_t>("chunk_records", chunkRecords).Write();
  TParameter<int>("pair_batch_size", batchSize).Write();
  TParameter<int>("all_voxel_geometry", allVoxelGeometry).Write();
  TNamed("memory_policy",
         "diagnostics only; no software RSS cutoff; legacy memoryMiB argument ignored")
      .Write();
  TNamed("solver", solver).Write();
  TNamed("input_list", inputList).Write();
  TNamed(
      "conventions",
      "TH3 P in radians,R/Z in cm; ROOT one-based guarded voxel indices; histograms contain "
      "base-cut pairs; weighted curve uses 1/(pt+*pt-); scan bars are distribution RMS, not errors "
      "on the mean; TH3 bin errors=0, shared-track pair correlations need event-level resampling")
      .Write();
  TNamed("selection",
         "Same track identity dedup/closest offset/FNV sorting/opposite-charge batches as "
         "production; minpt=.5,mincharge=2,Bz=1.4,minsin=1e-4,maxpath=5,maxmidpointdistance=5,no "
         "line fallback; chunking follows whole input files")
      .Write();
  result.Close();
  std::cout << "Saved " << output << std::endl;
}

catch (const std::bad_alloc&)
{
  cpm_voxel_qa::MemoryDiagnostics(true);
  std::cerr << "QA memory allocation failed; see RSS/node/cgroup diagnostics above and the Condor "
               "hold reason."
            << std::endl;
  throw;
}
