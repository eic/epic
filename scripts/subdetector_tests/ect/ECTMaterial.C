
// root -l -b -q 'ECTMaterial.C("detector.root","ect_checks",160,160.,120.)'
// Normal-incidence scan of the ECT disk subtrees. Distances in the output are mm.
// z-bin contents are integrated % X0, so summing bins gives the ray budget.
#include <TCanvas.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TGeoBBox.h>
#include <TGeoBoolNode.h>
#include <TGeoCompositeShape.h>
#include <TGeoManager.h>
#include <TGeoMaterial.h>
#include <TGeoMatrix.h>
#include <TGeoNode.h>
#include <TGeoTrd2.h>
#include <TGeoTube.h>
#include <TGeoVolume.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TNamed.h>
#include <TString.h>
#include <TSystem.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <regex>
#include <stdexcept>
#include <string>
#include <vector>

namespace ectscan {
enum Role { Envelope, ModuleFill, Passive, Active };
const char* roles[] = {"Envelope", "Module fill", "Passive", "Active"};
const double tol    = 1e-7; // mm; 1000 times smaller than the DLC thickness

struct Node {
  TGeoShape* shape;
  TGeoHMatrix matrix;
  std::string name, material;
  Role role;
  double xmin, xmax, ymin, ymax, lo, hi, x0;
  std::vector<Node> kids;
};
// The forward bore is cut by a cylinder and a translated box, both spanning
// the disk depth. Inspect the CSG operands since exporters may rename shapes.
bool steppedDisk(TGeoShape* shape) {
  auto* solid = dynamic_cast<TGeoCompositeShape*>(shape);
  if (!solid)
    return false;
  auto* sub = solid->GetBoolNode();
  if (sub->GetBooleanOperator() != TGeoBoolNode::kGeoSubtraction)
    return false;
  auto isTranslation = [](const TGeoMatrix* m, bool allowXY) {
    const auto* r = m->GetRotationMatrix();
    const auto* t = m->GetTranslation();
    for (int i = 0; i < 9; ++i)
      if (std::abs(r[i] - (i % 4 == 0 ? 1. : 0.)) > 1.e-12)
        return false;
    return std::abs(t[2]) < 1.e-12 &&
           (allowXY || (std::abs(t[0]) < 1.e-12 && std::abs(t[1]) < 1.e-12));
  };
  auto* disk = dynamic_cast<TGeoTube*>(sub->GetLeftShape());
  auto* cut  = dynamic_cast<TGeoCompositeShape*>(sub->GetRightShape());
  if (!disk || !cut || !isTranslation(sub->GetLeftMatrix(), false) ||
      !isTranslation(sub->GetRightMatrix(), false))
    return false;
  auto* both = cut->GetBoolNode();
  auto* bore = dynamic_cast<TGeoTube*>(both->GetLeftShape());
  auto* half = both->GetRightShape();
  if (both->GetBooleanOperator() != TGeoBoolNode::kGeoIntersection || !bore ||
      half->IsA() != TGeoBBox::Class() || !isTranslation(both->GetLeftMatrix(), false))
    return false;
  auto* box   = static_cast<TGeoBBox*>(half);
  auto* shift = both->GetRightMatrix();
  return isTranslation(shift, true) && bore->GetDz() >= disk->GetDz() &&
         box->GetDZ() >= disk->GetDz() + std::abs(shift->GetTranslation()[2] + box->GetOrigin()[2]);
}
Node readNode(TGeoVolume* v, const TGeoHMatrix& m, int depth, double scale) {
  auto* shape     = v->GetShape();
  auto* box       = dynamic_cast<TGeoBBox*>(shape);
  auto* tube      = dynamic_cast<TGeoTube*>(shape);
  auto* trd       = dynamic_cast<TGeoTrd2*>(shape);
  const double* r = m.GetRotationMatrix();
  // For these solids every vertical line has a constant footprint over its depth.
  bool stepped = depth == 0 && steppedDisk(shape);
  bool upright = (tube || stepped) && std::abs(r[8]) > 1 - 1e-12;
  bool flat = trd && std::abs(r[7]) > 1 - 1e-12 && std::abs(trd->GetDy1() - trd->GetDy2()) < 1e-12;
  bool rectangle = shape->IsA() == TGeoBBox::Class() &&
                   std::max({std::abs(r[6]), std::abs(r[7]), std::abs(r[8])}) > 1 - 1e-12;
  if (!box || !(upright || flat || rectangle))
    throw std::runtime_error(std::string("Unsupported or tilted ECT volume: ") + v->GetName());
  auto* mat = v->GetMedium()->GetMaterial();
  Node n{shape,
         m,
         v->GetName(),
         mat->GetName(),
         depth == 0   ? Envelope
         : depth == 1 ? ModuleFill
                      : Passive,
         1e30,
         -1e30,
         1e30,
         -1e30,
         1e30,
         -1e30,
         mat->GetRadLen() * scale,
         {}};
  const double* o = box->GetOrigin();
  for (int a : {-1, 1})
    for (int b : {-1, 1})
      for (int c : {-1, 1}) {
        double p[] = {o[0] + a * box->GetDX(), o[1] + b * box->GetDY(), o[2] + c * box->GetDZ()},
               g[3];
        m.LocalToMaster(p, g);
        n.xmin = std::min(n.xmin, g[0] * scale);
        n.xmax = std::max(n.xmax, g[0] * scale);
        n.ymin = std::min(n.ymin, g[1] * scale);
        n.ymax = std::max(n.ymax, g[1] * scale);
        n.lo   = std::min(n.lo, g[2] * scale);
        n.hi   = std::max(n.hi, g[2] * scale);
      }
  if (depth >= 2 && (n.name.find("_DriftGas") != std::string::npos ||
                     (n.material == "Ar90IsoButane" && std::abs(n.hi - n.lo - 6.) < 1e-5)))
    n.role = Active;
  if (!(n.x0 > 0))
    throw std::runtime_error("Missing radiation length: " + n.material);
  for (int i = 0; i < v->GetNdaughters(); ++i) {
    auto* child = v->GetNode(i);
    TGeoHMatrix cm(m);
    cm.Multiply(child->GetMatrix());
    n.kids.push_back(readNode(child->GetVolume(), cm, depth + 1, scale));
  }
  // Traversal order permits a single exclusive partition of parent and daughters.
  std::stable_sort(n.kids.begin(), n.kids.end(),
                   [](const Node& a, const Node& b) { return a.lo < b.lo; });
  return n;
}
bool covers(const Node& n, double x, double y, double scale) {
  if (x < n.xmin || x > n.xmax || y < n.ymin || y > n.ymax)
    return false;
  double world[] = {x / scale, y / scale, (n.lo + n.hi) / (2 * scale)}, local[3];
  n.matrix.MasterToLocal(world, local);
  return n.shape->Contains(local);
}
struct Piece {
  const Node* n;
  double a, b;
};
void trace(const Node& n, double x, double y, double scale, std::vector<Piece>& out) {
  double z = n.lo;
  for (const auto& child : n.kids) {
    if (!covers(child, x, y, scale))
      continue;
    if (child.lo < z - tol || child.hi > n.hi + tol)
      throw std::runtime_error("Overlap/extrusion at x=" + std::to_string(x) +
                               " y=" + std::to_string(y) + " in " + child.name);
    if (child.lo > z + tol)
      out.push_back({&n, z, child.lo});
    trace(child, x, y, scale, out);
    z = child.hi;
  }
  if (n.hi > z + tol)
    out.push_back({&n, z, n.hi});
}
using Key = std::pair<Role, std::string>;
void inventory(const Node& n, std::vector<double>& edges, std::map<Key, int>& rows) {
  edges.push_back(n.lo);
  edges.push_back(n.hi);
  rows[{n.role, n.material}] = 0;
  for (const auto& c : n.kids)
    inventory(c, edges, rows);
}
std::vector<Piece> ray(const Node& n, double x, double y, double scale) {
  // Choose one side of mathematically shared azimuthal edges for symmetric grids.
  x += 1.73e-7;
  y += 0.81e-7;
  std::vector<Piece> out;
  if (covers(n, x, y, scale))
    trace(n, x, y, scale, out);
  return out;
}
void analyze(const Node& disk, TDirectory& dir, const std::string& folder, int grid, double x,
             double y, double scale) {
  dir.cd();
  std::vector<double> edges;
  std::map<Key, int> rows;
  inventory(disk, edges, rows);
  std::sort(edges.begin(), edges.end());
  edges.erase(
      std::unique(edges.begin(), edges.end(), [](double a, double b) { return b - a < tol; }),
      edges.end());
  int nz = static_cast<int>(edges.size()) - 1, nr = 0;
  for (auto& entry : rows)
    entry.second = ++nr;
  std::string tag   = disk.name;
  std::string coord = Form(" at (%.2f, %.2f) mm", x, y);
  TH2D mat("material_z", (tag + coord + ";Global z [mm];Role / material").c_str(), nz, edges.data(),
           nr, 0.5, nr + 0.5);
  for (const auto& row : rows)
    mat.GetYaxis()->SetBinLabel(
        row.second, (std::string(roles[row.first.first]) + " / " + row.first.second).c_str());
  TH2D areaMat(mat);
  areaMat.SetName("material_z_area");
  areaMat.SetTitle(
      (tag + "   fraction of disk footprint;Global z [mm];Role / material;Area fraction").c_str());
  TH1D hz("x0_z_ray", (tag + coord + ";Global z [mm];x/X_{0} per bin [%]").c_str(), nz,
          edges.data());
  TH1D avg("x0_z_mean",
           (tag + "   disk-footprint average;Global z [mm];Mean x/X_{0} per bin [%]").c_str(), nz,
           edges.data());
  TH2D xy("x0_xy_total", (tag + "   total disk budget;x [mm];y [mm];x/X_{0} [%]").c_str(), grid,
          disk.xmin, disk.xmax, grid, disk.ymin, disk.ymax);
  TH2D phys("x0_xy_physical", (tag + "   physical layers;x [mm];y [mm];x/X_{0} [%]").c_str(), grid,
            disk.xmin, disk.xmax, grid, disk.ymin, disk.ymax);
  // Piece endpoints coincide with bin edges; midpoints avoid numerical ambiguity.
  auto bins = [&](const Piece& p, auto fill) {
    int first = hz.FindFixBin(p.a + tol), last = hz.FindFixBin(p.b - tol);
    for (int b = first; b <= last; ++b) {
      double dz = std::min(p.b, edges[b]) - std::max(p.a, edges[b - 1]);
      if (dz > 0)
        fill(b, dz);
    }
  };
  std::ofstream csv(folder + "/" + tag + "_ray.csv");
  if (!csv)
    throw std::runtime_error("Cannot create ray table");
  csv << "z_min_mm,z_max_mm,role,volume,material,X0_cm,x_over_X0_percent\n"
      << std::setprecision(12);
  double expected = 0;
  for (const auto& p : ray(disk, x, y, scale)) {
    const Node& n = *p.n;
    double budget = 100 * (p.b - p.a) / n.x0;
    csv << p.a << ',' << p.b << ',' << roles[n.role] << ',' << n.name << ',' << n.material << ','
        << n.x0 / 10 << ',' << budget << '\n';
    expected += budget;
    bins(p, [&](int b, double dz) {
      hz.AddBinContent(b, 100 * dz / n.x0);
      mat.SetBinContent(b, rows.at({n.role, n.material}), 1);
    });
  }
  if (std::abs(expected - hz.Integral()) > 1e-7)
    throw std::runtime_error("Ray z integral mismatch");
  int rays   = 0;
  double sum = 0;
  for (int ix = 1; ix <= grid; ++ix)
    for (int iy = 1; iy <= grid; ++iy) {
      auto pieces =
          ray(disk, xy.GetXaxis()->GetBinCenter(ix), xy.GetYaxis()->GetBinCenter(iy), scale);
      if (pieces.empty())
        continue;
      ++rays;
      double total = 0, solid = 0;
      for (const auto& p : pieces) {
        double budget = 100 * (p.b - p.a) / p.n->x0;
        total += budget;
        if (p.n->role == Passive || p.n->role == Active)
          solid += budget;
        int row = rows.at({p.n->role, p.n->material});
        bins(p, [&](int b, double dz) {
          avg.AddBinContent(b, 100 * dz / p.n->x0);
          areaMat.AddBinContent(areaMat.GetBin(b, row), dz / (edges[b] - edges[b - 1]));
        });
      }
      xy.SetBinContent(ix, iy, total);
      phys.SetBinContent(ix, iy, solid);
      sum += total;
    }
  if (!rays)
    throw std::runtime_error("Grid misses disk envelope");
  avg.Scale(1. / rays);
  areaMat.Scale(1. / rays);
  for (int b = 1; b <= nz; ++b) {
    if (std::abs(areaMat.Integral(b, b, 1, nr) - 1.) > 1e-6)
      throw std::runtime_error("Incomplete material coverage in a disk z bin");
  }
  if (std::abs(avg.Integral() - sum / rays) > 1e-7)
    throw std::runtime_error("XY/Z integral mismatch");
  for (TH1* h : std::vector<TH1*>{&mat, &areaMat, &hz, &avg, &xy, &phys}) {
    h->SetStats(false);
    h->Write();
  }
  TCanvas canvas("ect_page", "ECT material", 1050, 690);
  std::string pdf = folder + "/" + tag + ".pdf";
  canvas.SetLeftMargin(.27);
  canvas.SetRightMargin(.16);
  areaMat.SetMinimum(0);
  areaMat.SetMaximum(1);
  areaMat.Draw("COLZ");
  canvas.Print((pdf + "(").c_str());
  canvas.SetRightMargin(.05);
  mat.SetMinimum(0);
  mat.SetMaximum(1);
  mat.Draw("COL");
  canvas.Print(pdf.c_str());
  canvas.SetLeftMargin(.12);
  hz.SetLineColor(kBlue + 2);
  hz.Draw("hist");
  canvas.Print(pdf.c_str());
  avg.SetLineColor(kBlue + 2);
  avg.Draw("hist");
  canvas.Print(pdf.c_str());
  canvas.SetRightMargin(.16);
  xy.Draw("colz");
  canvas.Print(pdf.c_str());
  phys.Draw("colz");
  canvas.Print((pdf + ")").c_str());
  std::cout << tag << "  z [" << disk.lo << ", " << disk.hi << "] mm; ray " << expected
            << " % X0; area mean " << sum / rays << " % X0\n";
}
} // namespace ectscan

void ECTMaterial(const char* input, const char* output = "ect_checks", int grid = 160,
                 double x_mm = 160., double y_mm = 120., double mmPerGeoUnit = 10.) {
  using namespace ectscan;
  if (grid < 2 || mmPerGeoUnit <= 0)
    throw std::invalid_argument("Invalid grid or length scale");
  auto* g = TGeoManager::Import(input);
  if (!g || !g->GetTopVolume())
    throw std::runtime_error("Cannot import TGeoManager");
  std::map<std::string, Node> disks;
  TGeoIterator it(g->GetTopVolume());
  const std::regex name("(Forward|Backward)MPGD_layer[12]");
  while (auto* n = it()) {
    std::string label = n->GetVolume()->GetName();
    if (!std::regex_match(label, name))
      continue;
    if (!disks.emplace(label, readNode(n->GetVolume(), *it.GetCurrentMatrix(), 0, mmPerGeoUnit))
             .second)
      throw std::runtime_error("Duplicate disk: " + label);
  }
  if (disks.size() != 4)
    throw std::runtime_error("Expected two forward and two backward ECT disks");
  std::string folder(output);
  gSystem->mkdir(output, true);
  TFile file((folder + "/ECT_material.root").c_str(), "RECREATE");
  if (file.IsZombie())
    throw std::runtime_error("Cannot write ROOT output");
  TNamed("input_geometry", g->GetName()).Write();
  TNamed("scan", Form("+z normal incidence; grid %d x %d; ray (%g,%g) mm; %g mm per geometry unit",
                      grid, grid, x_mm, y_mm, mmPerGeoUnit))
      .Write();
  for (const auto& disk : disks)
    analyze(disk.second, *file.mkdir(disk.first.c_str()), folder, grid, x_mm, y_mm, mmPerGeoUnit);
}
