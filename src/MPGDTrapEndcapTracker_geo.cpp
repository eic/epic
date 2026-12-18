// SPDX-License-Identifier: LGPL-3.0-or-later
// Copyright (C) 2022 Marco Spreafico
#include "DD4hep/DetFactoryHelper.h"
#include "DD4hepDetectorHelper.h"
#include "DDRec/DetectorData.h"
#include "DDRec/Surface.h"
#include "XML/DocumentHandler.h"
#include "XML/Utilities.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace dd4hep;
using namespace dd4hep::rec;

namespace {
struct Slice {
  std::string name;
  Material material;
  double thickness, center; // center measured from the anode face
  bool sensitive;
};
struct Stack {
  std::vector<Slice> slices;
  double thickness          = 0;
  double drift              = -1;
  double driftHalfThickness = 0;
};

Stack readStack(Detector& det, xml_h region) {
  Stack stack;
  for (xml_coll_t it(region, _U(slice)); it; ++it) {
    xml_comp_t s(it);
    double t = s.thickness(), center = stack.thickness + t / 2;
    if (t <= 0)
      throw std::runtime_error("ECT slice thickness must be positive");
    if (s.isSensitive()) {
      if (stack.drift >= 0)
        throw std::runtime_error("Duplicate ECT sensitive layer");
      stack.drift              = center;
      stack.driftHalfThickness = t / 2;
    }
    stack.slices.push_back(
        {s.nameStr(), det.material(s.materialStr()), t, center, s.isSensitive()});
    stack.thickness += t;
  }
  return stack;
}

struct Module {
  Volume volume;
  PlacedVolume sensor;
  std::optional<VolPlane> surface;
};

// Local z points radially outwards; local y points toward the IP on both ends.
Module makeModule(Detector& det, SensitiveDetector sd, const std::string& name, const Stack& aa,
                  const Stack& frame, double inner, double inset, double activeOuter, double outer,
                  double theta, double seam, bool anodeNearIP) {
  const double height = std::max(aa.thickness, frame.thickness);
  const double proj   = seam > 0 ? 1. : std::cos(theta);
  auto band           = [&](double lo, double hi, double t) -> Solid {
    const double dz = (hi - lo) * proj / 2;
    if (seam > 0)
      return Box(seam / 2, t / 2, dz);
    return Trapezoid(lo * std::sin(theta), hi * std::sin(theta), t / 2, t / 2, dz);
  };
  // Unfilled space above the shorter laminate contains ambient air.
  Module module;
  module.volume = Volume(name, band(inner, outer, height), det.material("Air"));
  module.volume.setVisAttributes(det, "MPGDModuleVis");
  auto placeStack = [&](const Stack& stack, double lo, double hi, const std::string& region) {
    double radialCenter = (lo + hi - inner - outer) * proj / 2;
    for (size_t i = 0; i < stack.slices.size(); ++i) {
      const Slice& s    = stack.slices[i];
      double y          = (anodeNearIP ? 1 : -1) * (height / 2 - s.center);
      std::string label = name + "_" + region + "_" + std::to_string(i) + "_" + s.name;
      Volume v(label, band(lo, hi, s.thickness), s.material);
      v.setVisAttributes(det, "MPGDVis");
      auto pv = module.volume.placeVolume(v, Position(0, y, radialCenter));
      if (s.sensitive) {
        v.setSensitiveDetector(sd);
        pv.addPhysVolID("sensor", 1);
        module.sensor = pv;
        double minus  = anodeNearIP ? aa.thickness - s.center : s.center;
        module.surface.emplace(v, SurfaceType(SurfaceType::Sensitive), minus, aa.thickness - minus,
                               Vector3D(0, 0, -1), Vector3D(-1, 0, 0), Vector3D(0, 1, 0));
      }
    }
  };
  placeStack(frame, inner, inner + inset, "InnerFrame");
  placeStack(aa, inner + inset, activeOuter, "AA");
  placeStack(frame, activeOuter, outer, "OuterFrame");
  return module;
}
} // namespace

static Ref_t create_detector(Detector& det, xml_h e, SensitiveDetector sd) {
  xml_det_t xd(e);
  const std::string name = xd.nameStr();
  const bool reflect     = xd.reflect(false);
  DetElement detector(name, xd.id());
  Assembly assembly(name);
  assembly.setVisAttributes(det.invisible());
  sd.setType("tracker");
  xml::setDetectorTypeFlag(xd, detector);
  auto& dp = DD4hepDetectorHelper::ensureExtension<VariantParameters>(detector);
  for (xml_coll_t b(xd, _Unicode(boundary_material)); b; ++b)
    DD4hepDetectorHelper::xmlToProtoSurfaceMaterial(xml_comp_t(b), dp, "boundary_material");

  xml_comp_t mod        = xd.child(_U(module));
  const auto* stackFile = mod.attr_value(mod.getAttr(_U(ref)));
  xml::DocumentHolder source(xml::DocumentHandler().load(mod, stackFile));
  const Stack aa           = readStack(det, source.root().child(_Unicode(active_area)));
  const Stack frame        = readStack(det, source.root().child(_Unicode(periphery)));
  const int count          = mod.nmodules();
  const double ir14        = mod.attr<double>(_Unicode(inner_14)),
               ir23        = mod.attr<double>(_Unicode(inner_23));
  const double outer       = mod.attr<double>(_Unicode(outer)),
               activeOuter = mod.attr<double>(_Unicode(active_outer));
  const double inset       = mod.attr<double>(_Unicode(active_inset)),
               seam        = mod.attr<double>(_Unicode(seam_width));
  if (aa.drift < 0 || frame.drift >= 0 || frame.slices.empty() || count < 8 || count % 4 ||
      count + 8 > 64 || std::min(ir14, ir23) <= 0 || inset <= 0 || seam <= 0 ||
      std::max(ir14, ir23) + inset >= activeOuter || activeOuter >= outer)
    throw std::runtime_error("Invalid ECT module dimensions, readout or stack");

  const double theta = M_PI / count, height = std::max(aa.thickness, frame.thickness);
  const int perQuadrant = count / 4;
  for (xml_coll_t it(xd, _U(layer)); it; ++it) {
    xml_comp_t layer(it);
    const int disk          = layer.id();
    const std::string lname = name + "_layer" + std::to_string(disk);
    const double stagger    = layer.attr<double>(_Unicode(stagger));
    const bool anodeNear    = layer.attr<bool>(_Unicode(anode_near_ip));
    if (stagger < height)
      throw std::runtime_error("ECT quadrant seam volumes would overlap");
    const double driftY = (anodeNear ? 1 : -1) * (height / 2 - aa.drift);
    // In layer coordinates the near quadrant is at -stagger/2 and local
    // module +y points toward the IP. Anchor its gas midpoint to the CAD datum.
    const double center     = layer.attr<double>(_Unicode(drift_near)) + driftY + stagger / 2;
    const double halfLength = (height + stagger) / 2;
    // Publish the layer extent in |z| for the detector parameter table.
    det.add(Constant(lname + "_zmin", std::to_string(center - halfLength)));
    det.add(Constant(lname + "_zmax", std::to_string(center + halfLength)));
    const double outerR = std::hypot(outer, seam);
    Solid envelope      = Tube(std::min(ir14, ir23) * std::cos(theta), outerR, halfLength);
    if (ir14 != ir23) {
      // Remove unused air on the large-bore half. The width across the y-axis
      // reserved for the adjoining small-bore quadrant is its seam extension.
      double bore = std::max(ir14, ir23) * std::cos(theta);
      double sign = ir14 > ir23 ? -1 : 1;
      Tube cutter(0, bore, 2 * halfLength);
      Box half(bore, bore, 3 * halfLength);
      auto cut = IntersectionSolid(cutter, half, Position(sign * (bore + seam), 0, 0));
      envelope = SubtractionSolid(lname + "_SteppedBore", envelope, cut);
    }
    Volume lv(lname, envelope, det.material("Air"));
    lv.setVisAttributes(det, "MPGDLayerVis");
    auto lp = assembly.placeVolume(
        lv, Transform3D(RotationY(reflect ? M_PI : 0), Position(0, 0, reflect ? -center : center)));
    lp.addPhysVolID("layer", disk);
    DetElement de(detector, lname + (reflect ? "_N" : "_P"), disk);
    de.setPlacement(lp);
    auto& pars = DD4hepDetectorHelper::ensureExtension<VariantParameters>(de);
    // ACTS builds this disc from the measurement surfaces. Supply the extent
    // outside those surfaces explicitly: the stepped bore is not a tube, and
    // the envelope ACTS derives from a plain tube is applied twice.
    pars.set<double>("envelope_r_min", inset * std::cos(theta) / mm);
    pars.set<double>("envelope_r_max", (outerR - std::hypot(activeOuter, seam)) / mm);
    // ProtoLayer already includes the sensitive gas out to both faces.
    const double ipSide     = anodeNear ? aa.drift : height - aa.drift;
    const double nearMargin = ipSide - aa.driftHalfThickness;
    const double farMargin  = height - ipSide - aa.driftHalfThickness;
    pars.set<double>("envelope_z_min", (reflect ? farMargin : nearMargin) / mm);
    pars.set<double>("envelope_z_max", (reflect ? nearMargin : farMargin) / mm);
    for (xml_coll_t lm(layer, _Unicode(layer_material)); lm; ++lm)
      DD4hepDetectorHelper::xmlToProtoSurfaceMaterial(xml_comp_t(lm), pars, "layer_material");

    std::map<std::pair<double, bool>, Module> modules;
    int seamID = count;
    for (int k = 0; k < count; ++k) {
      // Looking from this end toward the IP, CAD Q1 is upper left, Q2 upper right.
      // Original module IDs start at lower left and run counterclockwise.
      const int quadrant = 4 - k / perQuadrant;
      const double inner = quadrant == 1 || quadrant == 4 ? ir14 : ir23;
      const double dz    = (quadrant % 2 ? 1 : -1) * stagger / 2;
      auto place         = [&](int id, double angle, bool extension, double side) {
        auto key   = std::make_pair(inner, extension);
        auto found = modules.find(key);
        if (found == modules.end()) {
          std::string n = lname + (extension ? "_Seam" : "_Wedge") + std::to_string(modules.size());
          Module built  = makeModule(det, sd, n, aa, frame, inner, inset, activeOuter, outer, theta,
                                     extension ? seam : 0., anodeNear);
          found         = modules.emplace(key, std::move(built)).first;
        }
        auto& moduleDef     = found->second;
        const double r      = (inner + outer) / 2 * (extension ? 1. : std::cos(theta));
        const double cosPhi = std::cos(angle), sinPhi = std::sin(angle);
        const double tangent = side * seam / 2;
        Rotation3D rot(-sinPhi, 0, -cosPhi, cosPhi, 0, -sinPhi, 0, -1, 0);
        Position pos(-r * cosPhi - tangent * sinPhi, -r * sinPhi + tangent * cosPhi, dz);
        auto pv = lv.placeVolume(moduleDef.volume, id, Transform3D(rot, pos));
        pv.addPhysVolID("module", id);
        const std::string detName = "layer" + std::to_string(disk) + "_module" + std::to_string(k) +
                                    (extension ? "_overlap" : "") + (reflect ? "_neg" : "_pos");
        DetElement module(de, detName, xd.id());
        module.setPlacement(pv);
        DetElement sensor(module, moduleDef.sensor.volume().name(), k);
        sensor.setPlacement(moduleDef.sensor);
        DD4hepDetectorHelper::ensureExtension<VariantParameters>(sensor).set<std::string>(
            "axis_definitions", "XZY");
        volSurfaceList(sensor)->push_back(*moduleDef.surface);
      };
      place(k, (2 * k + 1) * theta, false, 0);
      if (k % perQuadrant == 0)
        place(seamID++, 2 * k * theta, true, 1);
      if (k % perQuadrant == perQuadrant - 1)
        place(seamID++, 2 * (k + 1) * theta, true, -1);
    }
  }
  // Keep the PR assembly side convention used in tracking geometry construction.
  auto pv = det.pickMotherVolume(detector).placeVolume(assembly,
                                                       Position(0, 0, reflect ? -1.e-9 : 1.e-9));
  pv.addPhysVolID("system", xd.id());
  detector.setPlacement(pv);
  return detector;
}
DECLARE_DETELEMENT(epic_MPGDTrapEndcapTracker, create_detector)
