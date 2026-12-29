// ROOT 6, standalone. Example: root -l -b -q 'PlotECTDisks.C("ect_v3.root")'
// Input: a TGeoManager export with the v3 ForwardMPGD and BackwardMPGD disks.
#include <TAxis.h>
#include <TBox.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TGeoBBox.h>
#include <TGeoManager.h>
#include <TGeoMatrix.h>
#include <TGeoNode.h>
#include <TGeoVolume.h>
#include <TH1.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace ectlayout {
struct Range {
  double lo = std::numeric_limits<double>::infinity(), hi = -lo;
  void include(Range z) {
    lo = std::min(lo, z.lo);
    hi = std::max(hi, z.hi);
  }
  bool valid() const { return lo < hi; }
};
struct Row {
  Range module, gas;
};
struct Disk {
  Range air;
  std::array<Row, 2> rows;
};

// All ECT stacking axes are parallel to global z. The projected bounding box
// then gives the exact end faces for wedges, boxes and stepped disk envelopes.
Range zRange(TGeoVolume* volume, const TGeoHMatrix& matrix, double scale) {
  auto* box = dynamic_cast<TGeoBBox*>(volume->GetShape());
  if (!box)
    throw std::runtime_error(std::string("Missing bounding box: ") + volume->GetName());
  const auto* r = matrix.GetRotationMatrix();
  if (std::max({std::abs(r[6]), std::abs(r[7]), std::abs(r[8])}) < 1. - 1.e-12)
    throw std::runtime_error(std::string("Unexpected tilted stacking axis: ") + volume->GetName());
  double center[3];
  matrix.LocalToMaster(box->GetOrigin(), center);
  const double half =
      std::abs(r[6]) * box->GetDX() + std::abs(r[7]) * box->GetDY() + std::abs(r[8]) * box->GetDZ();
  return {(center[2] - half) * scale, (center[2] + half) * scale};
}

bool equal(Range a, Range b) {
  return std::abs(a.lo - b.lo) < 1.e-4 && std::abs(a.hi - b.hi) < 1.e-4;
}

Disk readDisk(TGeoVolume* disk, const TGeoHMatrix& global, double scale) {
  Disk data;
  data.air   = zRange(disk, global, scale);
  int wedges = 0;
  for (int i = 0; i < disk->GetNdaughters(); ++i) {
    std::string name = disk->GetNode(i)->GetVolume()->GetName();
    if (name.find("_Wedge") != std::string::npos)
      ++wedges;
  }
  if (wedges < 4 || wedges % 4 || disk->GetNdaughters() != wedges + 8)
    throw std::runtime_error(std::string("Expected v3 wedges and quadrant seams in ") +
                             disk->GetName());

  for (int i = 0; i < disk->GetNdaughters(); ++i) {
    auto* node   = disk->GetNode(i);
    auto* module = node->GetVolume();
    const int id = node->GetNumber();
    if (id < 0 || id >= wedges + 8)
      throw std::runtime_error("Unexpected v3 module copy number");
    // The v3 factory assigns wedge IDs in CAD Q4,Q3,Q2,Q1 order, followed
    // by two seam IDs for each quadrant in that same order on both ends.
    const int q = 4 - (id < wedges ? id / (wedges / 4) : (id - wedges) / 2);
    TGeoHMatrix moduleGlobal(global);
    moduleGlobal.Multiply(node->GetMatrix());
    Row measured;
    int driftLayers = 0;
    for (int k = 0; k < module->GetNdaughters(); ++k) {
      auto* layer = module->GetNode(k);
      auto* slice = layer->GetVolume();
      TGeoHMatrix matrix(moduleGlobal);
      matrix.Multiply(layer->GetMatrix());
      Range bounds = zRange(slice, matrix, scale);
      measured.module.include(bounds); // Include physical layers in both frame and active area.
      if (std::string(slice->GetName()).find("_DriftGas") != std::string::npos) {
        measured.gas = bounds;
        ++driftLayers;
      }
    }
    if (!measured.module.valid() || !measured.gas.valid() || driftLayers != 1)
      throw std::runtime_error(std::string("Missing or ambiguous laminate/drift layer in ") +
                               module->GetName());
    auto& row = data.rows[(q - 1) % 2];
    if (row.module.valid() &&
        (!equal(row.module, measured.module) || !equal(row.gas, measured.gas)))
      throw std::runtime_error(std::string("Quadrants do not share a single z range in ") +
                               disk->GetName());
    row = measured;
  }
  if (!data.rows[0].module.valid() || !data.rows[1].module.valid())
    throw std::runtime_error("Missing quadrant group");
  return data;
}
void band(Range z, double low, double high, int fill, int edge) {
  TBox box(z.lo, low, z.hi, high);
  box.SetFillColor(fill);
  box.SetLineColor(edge);
  box.DrawClone("lf");
}
} // namespace ectlayout

void PlotECTDisks(const char* input, const char* output = "ECT_disk_z_layout.png",
                  double mmPerUnit = 10.) {
  using namespace ectlayout;
  if (!(mmPerUnit > 0.) || !std::isfinite(mmPerUnit))
    throw std::runtime_error("Invalid geometry unit");
  auto* geo = TGeoManager::Import(input);
  if (!geo || !geo->GetTopVolume())
    throw std::runtime_error("Cannot load input TGeoManager");
  const std::array<std::string, 4> names = {"ForwardMPGD_layer1", "ForwardMPGD_layer2",
                                            "BackwardMPGD_layer1", "BackwardMPGD_layer2"};
  const char* titles[] = {"Forward disk 1", "Forward disk 2", "Backward disk 1", "Backward disk 2"};
  std::array<Disk, 4> disks;
  TGeoIterator it(geo->GetTopVolume());
  while (auto* node = it()) {
    auto* vol  = node->GetVolume();
    auto match = std::find(names.begin(), names.end(), vol->GetName());
    if (match == names.end())
      continue;
    auto& disk = disks[match - names.begin()];
    if (disk.air.valid())
      throw std::runtime_error("Duplicate placement: " + *match);
    disk = readDisk(vol, *it.GetCurrentMatrix(), mmPerUnit);
    it.Skip();
  }
  double width = 0.;
  for (std::size_t i = 0; i < disks.size(); ++i) {
    if (!disks[i].air.valid())
      throw std::runtime_error("Missing disk: " + names[i]);
    width = std::max(width, disks[i].air.hi - disks[i].air.lo);
  }

  const int air = TColor::GetColor("#e8edf3"), border = TColor::GetColor("#7d90a3");
  const int blue = TColor::GetColor("#285e8e"), gold = TColor::GetColor("#fdca61");
  TCanvas canvas("ect_disk_layout", "MPGD endcap disks", 1600, 830);
  canvas.SetFillColor(kWhite);
  TLatex text;
  text.SetTextAlign(22);
  text.SetTextFont(42);
  text.SetTextSize(.041);
  text.DrawLatexNDC(.5, .957, "MPGD endcap disks");
  for (std::size_t i = 0; i < disks.size(); ++i) {
    canvas.cd();
    const double left = .007 + .495 * (i % 2), bottom = i < 2 ? .514 : .098;
    auto* pad = new TPad(names[i].c_str(), titles[i], left, bottom, left + .491, bottom + .405);
    pad->SetBit(kCanDelete);
    pad->SetFillColor(kWhite);
    pad->SetMargin(.155, .028, .206, .137);
    pad->Draw();
    pad->cd();
    const auto& d       = disks[i];
    const double center = (d.air.lo + d.air.hi) / 2;
    auto* frame =
        pad->DrawFrame(center - .56 * width, 0, center + .56 * width, 2, ";Global z (mm);");
    auto* axis = frame->GetXaxis();
    axis->SetLabelFont(42);
    axis->SetTitleFont(42);
    axis->SetLabelSize(.052);
    axis->SetTitleSize(.059);
    axis->SetTitleOffset(1.03);
    axis->SetNdivisions(505);
    axis->CenterTitle();
    frame->GetYaxis()->SetLabelSize(0);
    frame->GetYaxis()->SetTickLength(0);
    band(d.air, 0, 2, air, border);
    TLine guide;
    guide.SetLineColor(TColor::GetColor("#ced9e3"));
    // Five-millimetre guides suit the ECT thickness. Keep both axes signed.
    for (double z = 5 * std::ceil(d.air.lo / 5); z < d.air.hi; z += 5)
      guide.DrawLine(z, 0, z, 2);
    for (int g = 0; g < 2; ++g) {
      const double y  = 1.5 - g;
      const auto& row = d.rows[g];
      band(row.module, y - .21, y + .21, blue, blue);
      band(row.gas, y - .10, y + .10, gold, gold);
      const bool second = i % 2;
      const char* label =
          g == 0 ? (second ? "Q5 / Q7" : "Q1 / Q3") : (second ? "Q6 / Q8" : "Q2 / Q4");
      text.SetTextAlign(32);
      text.SetTextSize(.052);
      text.DrawLatexNDC(pad->GetLeftMargin() - .012,
                        pad->GetBottomMargin() +
                            y / 2 * (1 - pad->GetTopMargin() - pad->GetBottomMargin()),
                        label);
      std::cout << std::fixed << std::setprecision(4) << titles[i] << " " << label << "  envelope ["
                << d.air.lo << ", " << d.air.hi << "]  physical [" << row.module.lo << ", "
                << row.module.hi << "]  drift [" << row.gas.lo << ", " << row.gas.hi << "] mm\n";
    }
    pad->RedrawAxis();
    text.SetTextAlign(22);
    text.SetTextSize(.072);
    text.DrawLatexNDC(.56, .933, titles[i]);
  }
  canvas.cd();
  TBox airKey, moduleKey, gasKey;
  airKey.SetFillColor(air);
  airKey.SetLineColor(border);
  moduleKey.SetFillColor(blue);
  moduleKey.SetLineColor(blue);
  gasKey.SetFillColor(gold);
  gasKey.SetLineColor(gold);
  TLegend legend(.20, .021, .83, .084);
  legend.SetNColumns(3);
  legend.SetBorderSize(0);
  legend.SetFillStyle(0);
  legend.SetTextFont(42);
  legend.SetTextSize(.026);
  legend.AddEntry(&airKey, "Air envelope", "f");
  legend.AddEntry(&moduleKey, "Physical module", "f");
  legend.AddEntry(&gasKey, "Sensitive drift gas", "f");
  legend.Draw();
  canvas.SaveAs(output);
}
