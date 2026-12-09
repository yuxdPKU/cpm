#ifndef CPM_GEOMETRY_TREE_H
#define CPM_GEOMETRY_TREE_H

#include <TFile.h>
#include <TGraph.h>
#include <TParameter.h>
#include <TTree.h>
#include <TVector3.h>

#include <array>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>

namespace cpm_geometry
{
constexpr int kSchemaVersion = 1;
constexpr int kEvaluatorVersion = 1;

struct Example
{
  int voxel_id = 0, side = 0, phi_bin = 0, r_bin = 0, z_bin = 0;
  int charge_plus = 1, charge_minus = -1, solver = 1, status = 0;
  bool line_fallback = false;
  std::array<double, 3> center{}, origin_plus{}, momentum_plus{}, origin_minus{}, momentum_minus{};
  std::array<double, 3> point_plus{}, point_minus{};
  double s = 0., t = 0., dca = 0., sin_angle = 0.;
};

inline std::array<double, 3> Coordinates(const TVector3& p) { return {p.X(), p.Y(), p.Z()}; }
inline TVector3 Vector(const std::array<double, 3>& p) { return {p[0], p[1], p[2]}; }

inline void Branches(TTree& tree, Example& e, bool reading = false)
{
#define INTEGER(name)                      \
  if (reading)                             \
    tree.SetBranchAddress(#name, &e.name); \
  else                                     \
    tree.Branch(#name, &e.name, #name "/I")
#define REAL(name)                         \
  if (reading)                             \
    tree.SetBranchAddress(#name, &e.name); \
  else                                     \
    tree.Branch(#name, &e.name, #name "/D")
#define XYZ(name)                                \
  if (reading)                                   \
    tree.SetBranchAddress(#name, e.name.data()); \
  else                                           \
    tree.Branch(#name, e.name.data(), #name "[3]/D")
  INTEGER(voxel_id);
  INTEGER(side);
  INTEGER(phi_bin);
  INTEGER(r_bin);
  INTEGER(z_bin);
  INTEGER(charge_plus);
  INTEGER(charge_minus);
  INTEGER(solver);
  INTEGER(status);
  REAL(s);
  REAL(t);
  REAL(dca);
  REAL(sin_angle);
  XYZ(center);
  XYZ(origin_plus);
  XYZ(momentum_plus);
  XYZ(origin_minus);
  XYZ(momentum_minus);
  XYZ(point_plus);
  XYZ(point_minus);
  if (reading)
    tree.SetBranchAddress("line_fallback", &e.line_fallback);
  else
    tree.Branch("line_fallback", &e.line_fallback, "line_fallback/O");
#undef INTEGER
#undef REAL
#undef XYZ
}

inline double Number(TFile& file, const char* name)
{
  auto* value = dynamic_cast<TParameter<double>*>(file.Get(name));
  if (!value) throw std::runtime_error(std::string("Missing geometry metadata: ") + name);
  return value->GetVal();
}

inline int Integer(TFile& file, const char* name)
{
  auto* value = dynamic_cast<TParameter<int>*>(file.Get(name));
  if (!value) throw std::runtime_error(std::string("Missing geometry metadata: ") + name);
  return value->GetVal();
}

inline bool Read(TFile& file, int voxelId, Example& e)
{
  auto* tree = dynamic_cast<TTree*>(file.Get("geometry_examples"));
  if (!tree) return false;
  if (Integer(file, "geometry_schema_version") != kSchemaVersion ||
      Integer(file, "geometry_evaluator_version") != kEvaluatorVersion)
    throw std::runtime_error("Unsupported geometry model/schema version");
  if (!tree->GetTreeIndex()) throw std::runtime_error("Missing geometry voxel index");
  Branches(*tree, e, true);
  const auto bytes = tree->GetEntryWithIndex(voxelId);
  tree->ResetBranchAddresses();
  return bytes > 0;
}

// Frozen position-only version of CPMReconstructionHelper::evaluate_helix.
// This preserves the model of the saved file when the reconstruction code evolves.
inline TVector3 Position(const Example& e, bool minus, double path, double bz)
{
  const auto origin = Vector(minus ? e.origin_minus : e.origin_plus);
  const auto momentum = Vector(minus ? e.momentum_minus : e.momentum_plus);
  const int charge = minus ? e.charge_minus : e.charge_plus;
  if (e.solver == 0 || e.line_fallback) return origin + momentum.Unit() * path;
  const double norm = momentum.Mag(), pt = std::hypot(momentum.X(), momentum.Y());
  if (!(norm > 0.) || !(pt > 0.)) throw std::runtime_error("Invalid stored geometry momentum");
  const auto tangent = momentum * (1. / norm);
  const double speed = pt / norm, theta0 = std::atan2(tangent.Y(), tangent.X());
  const double omega = -double(charge) * 0.003 * bz / norm;
  if (charge == 0 || std::abs(omega) < 1.e-18) return origin + tangent * path;
  const double theta = theta0 + omega * path;
  return {origin.X() + speed / omega * (std::sin(theta) - std::sin(theta0)),
          origin.Y() - speed / omega * (std::cos(theta) - std::cos(theta0)),
          origin.Z() + tangent.Z() * path};
}

using Plane = std::array<std::unique_ptr<TGraph>, 5>;
inline Plane Graphs(const Example& e, int plane, double bz, double pathLimit, int samples)
{
  if (samples < 2 || pathLimit <= 0.)
    throw std::runtime_error("Invalid geometry sampling metadata");
  Plane graphs;
  for (auto& g : graphs) g = std::make_unique<TGraph>();
  const auto center = Vector(e.center);
  const double phi = center.Phi();
  auto local = [&](const TVector3& p)
  {
    const auto v = p - center;
    return std::array<double, 3>{v.X() * std::cos(phi) + v.Y() * std::sin(phi),
                                 -v.X() * std::sin(phi) + v.Y() * std::cos(phi), v.Z()};
  };
  const int y = plane ? 2 : 1;
  for (int track = 0; track < 2; ++track)
    for (int point = 0; point < samples; ++point)
    {
      const double path = -pathLimit + 2. * pathLimit * point / (samples - 1);
      const auto p = local(Position(e, track, path, bz));
      graphs[track]->SetPoint(point, p[0], p[y]);
    }
  const auto a = Vector(e.point_plus), b = Vector(e.point_minus);
  const auto aa = local(a), bb = local(b), mid = local((a + b) * .5);
  graphs[2]->SetPoint(0, aa[0], aa[y]);
  graphs[2]->SetPoint(1, bb[0], bb[y]);
  graphs[3]->SetPoint(0, mid[0], mid[y]);
  graphs[4]->SetPoint(0, 0., 0.);
  return graphs;
}
}  // namespace cpm_geometry
#endif
