// SPDX-License-Identifier: LGPL-3.0-or-later
// November 2026 design cross-check. Run this macro in its own ROOT process.
#include "ECTMaterial.C"
#include <set>

void ECTPlacement(const char* input, double mmPerGeoUnit = 10., double relativeBudgetTolerance = 0.01) {
  using namespace ectscan;
  auto* g = TGeoManager::Import(input);
  if (!g || !g->GetTopVolume() || mmPerGeoUnit <= 0 || relativeBudgetTolerance < 0)
    throw std::runtime_error("Invalid geometry, units or tolerance");
  TGeoIterator it(g->GetTopVolume());
  std::set<std::string> seen;
  const std::regex diskName("(Forward|Backward)MPGD_layer[12]");
  int comparisons = 0;
  while (auto* placed = it()) {
    std::string name = placed->GetVolume()->GetName();
    if (!std::regex_match(name, diskName))
      continue;
    if (!seen.insert(name).second)
      throw std::runtime_error("Duplicate disk: " + name);
    auto d = readNode(placed->GetVolume(), *it.GetCurrentMatrix(), 0, mmPerGeoUnit);
    bool forward = name.find("Forward") == 0, first = name.back() == '1';
    double near = forward ? (first ? 1295.36 : 1407.09) : (first ? 1085.36 : 1197.09);
    if (std::abs(d.hi - d.lo - 34.1535) > 1.e-4 || d.kids.size() != 56)
      throw std::runtime_error("Unexpected November envelope or module count: " + name);
    std::set<int> moduleIDs;
    for (int j = 0; j < placed->GetVolume()->GetNdaughters(); ++j)
      moduleIDs.insert(placed->GetVolume()->GetNode(j)->GetNumber());
    if (moduleIDs.size() != 56 || *moduleIDs.begin() != 0 || *moduleIDs.rbegin() != 55)
      throw std::runtime_error("Unexpected wedge/seam copy numbers: " + name);

    for (int q = 1; q <= 4; ++q) {
      int sx = (q == 1 || q == 4 ? -1 : 1) * (forward ? 1 : -1);
      int sy = q <= 2 ? 1 : -1;
      double inner = forward ? (q == 1 || q == 4 ? 90. : 65.) : 50.;
      for (std::string region : {"active area", "inner frame", "outer frame", "seam"}) {
        bool seam = region == "seam", frame = region.find("frame") != std::string::npos;
        // (0.8,0.6) avoids azimuthal edges. At a seam both staggered quadrants contribute.
        double r = region == "inner frame" ? inner + 10. : frame ? 425. : 200.;
        double x = 0.8 * r * sx, y = (seam ? 5. : 0.6 * r) * sy;
        auto pieces = ray(d, x, y, mmPerGeoUnit);
        double t = 0, budget = 0;
        int layers = 0;
        std::vector<double> drift;
        std::string where = name + " Q" + std::to_string(q + (first ? 0 : 4)) + " " + region;
        for (const auto& p : pieces) {
          // Cross-check the analytic partition against navigation of the complete input file.
          auto* deepest = g->FindNode(x / mmPerGeoUnit, y / mmPerGeoUnit,
                                      (p.a + p.b) / (2 * mmPerGeoUnit));
          if (!deepest || p.n->name != deepest->GetVolume()->GetName())
            throw std::runtime_error("ROOT navigator disagrees at " + where + " in " + p.n->name);
          if (p.n->role != Passive && p.n->role != Active)
            continue;
          ++layers;
          t += p.b - p.a;
          budget += 100 * (p.b - p.a) / p.n->x0;
          if (p.n->role == Active)
            drift.push_back(std::abs((p.a + p.b) / 2));
        }
        const int stacks = seam ? 2 : 1;
        if (layers != stacks * (frame ? 27 : 29) ||
            std::abs(t - stacks * (frame ? 16.5935 : 16.2066)) > 1.e-4)
          throw std::runtime_error("Wrong laminate or thickness: " + where);
        std::vector<double> expected;
        if (seam)
          expected = {near, near + 17.56};
        else if (!frame)
          expected = {near + (q % 2 ? 17.56 : 0.)};
        std::sort(drift.begin(), drift.end());
        if (drift.size() != expected.size())
          throw std::runtime_error("Wrong sensitive-layer count: " + where);
        for (size_t j = 0; j < drift.size(); ++j)
          if (std::abs(drift[j] - expected[j]) > 1.e-4)
            throw std::runtime_error("Wrong drift midplane: " + where);
        const double target = stacks * (frame ? 9.3176339535 : .8736700400);
        std::cout << where << "  thickness " << t << " mm; measured " << budget
                  << " % X0; design " << target << "; delta " << budget - target
                  << " percentage points\n";
        if (std::abs(budget / target - 1.) > relativeBudgetTolerance)
          throw std::runtime_error("Material budget exceeds relative tolerance: " + where);
        ++comparisons;
      }
    }
  }
  if (seen.size() != 4 || comparisons != 64)
    throw std::runtime_error("Incomplete four-disk check");
  std::cout << "Passed " << comparisons << " design rays across four disks.\n";
}
