// SPDX-License-Identifier: LGPL-3.0-or-later
// Copyright (C) 2026 Wouter Deconinck

// epic_FieldGroup: a container for a set of magnetic fields (e.g. all far-forward
// beamline multipoles) with a combined world-frame axis-aligned bounding box (AABB).
//
// A lookup outside the combined AABB returns immediately, so central-detector
// lookups pay one box test per group instead of one virtual call per magnet.
// Inside the group AABB, each member is evaluated only if the point is inside
// that member's own AABB. Members still apply their own (exact) region test, so
// the summed field is identical to adding the members to the overlay directly.
//
// Usage (compact XML):
//   <field name="FarForwardIonMagnets" type="epic_FieldGroup">
//     <field name="B0PF_Magnet" type="MultipoleMagnet"> ... </field>
//     <field name="LumiSweeperField" type="epic_FieldMapB" ...> ... </field>
//   </field>
//
// Supported members with automatic bounds: MultipoleMagnet with a <shape>,
// epic_FieldMapB. Other members (or a MultipoleMagnet without a shape) are
// treated as unbounded: they are always evaluated and disable the group early-out.

#include <DD4hep/DetFactoryHelper.h>
#include <DD4hep/FieldTypes.h>
#include <DD4hep/Plugins.h>
#include <DD4hep/Printout.h>
#include <TGeoBBox.h>

#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "BoundedField.h"

using namespace dd4hep;

namespace {

// Conservative padding of every AABB. The members re-check their own region,
// so padding only affects speed, never the field value.
constexpr double kPad = 1.0 * dd4hep::mm;

struct Member {
  CartesianField field;
  CartesianField::Object* obj{nullptr};
  std::array<double, 3> lo{}, hi{};
  bool bounded{false};
};

inline bool inside(const double* p, const std::array<double, 3>& lo,
                   const std::array<double, 3>& hi) {
  // non-short-circuit evaluation: avoids unpredictable branches for random positions
  return (p[0] >= lo[0]) & (p[0] <= hi[0]) & (p[1] >= lo[1]) & (p[1] <= hi[1]) & (p[2] >= lo[2]) &
         (p[2] <= hi[2]);
}

// World-frame AABB of a MultipoleField, same construction as DD4hep's internal pre-filter.
bool multipoleBoundingBox(const MultipoleField& mp, std::array<double, 3>& lo,
                          std::array<double, 3>& hi) {
  if (!mp.volume.isValid()) {
    return false;
  }
  auto* bbox = dynamic_cast<TGeoBBox*>(mp.volume.ptr());
  if (bbox == nullptr) {
    return false;
  }
  bbox->ComputeBBox();
  const double* orig = bbox->GetOrigin();
  const double b[3]  = {bbox->GetDX(), bbox->GetDY(), bbox->GetDZ()};
  double r[3][3], t[3];
  mp.transform.GetComponents(r[0][0], r[0][1], r[0][2], t[0], r[1][0], r[1][1], r[1][2], t[1],
                             r[2][0], r[2][1], r[2][2], t[2]);
  const auto c = mp.transform * Transform3D::Point(orig[0], orig[1], orig[2]);
  const double cc[3] = {c.X(), c.Y(), c.Z()};
  for (int i = 0; i < 3; ++i) {
    const double h = std::abs(r[i][0]) * b[0] + std::abs(r[i][1]) * b[1] + std::abs(r[i][2]) * b[2];
    lo[i]          = cc[i] - h;
    hi[i]          = cc[i] + h;
  }
  return true;
}

class FieldGroup : public CartesianField::Object {
public:
  FieldGroup() { field_type = CartesianField::MAGNETIC; }

  void add(CartesianField f) {
    Member m;
    m.field = f;
    m.obj   = f.data<CartesianField::Object>();
    if (auto* mp = dynamic_cast<MultipoleField*>(m.obj)) {
      m.bounded = multipoleBoundingBox(*mp, m.lo, m.hi);
    } else if (auto* bf = dynamic_cast<epic::BoundedField*>(m.obj)) {
      m.bounded = bf->boundingBox(m.lo, m.hi);
    }
    if (m.bounded) {
      for (int i = 0; i < 3; ++i) {
        m.lo[i] -= kPad;
        m.hi[i] += kPad;
        lo[i] = std::min(lo[i], m.lo[i]);
        hi[i] = std::max(hi[i], m.hi[i]);
      }
    } else {
      unbounded = true;
    }
    members.push_back(m);
  }

  void fieldComponents(const double* pos, double* field) override {
    if (!unbounded && !inside(pos, lo, hi)) {
      return;
    }
    for (const auto& m : members) {
      if (!m.bounded || inside(pos, m.lo, m.hi)) {
        m.obj->fieldComponents(pos, field);
      }
    }
  }

  std::vector<Member> members;
  std::array<double, 3> lo{+std::numeric_limits<double>::infinity(),
                           +std::numeric_limits<double>::infinity(),
                           +std::numeric_limits<double>::infinity()};
  std::array<double, 3> hi{-std::numeric_limits<double>::infinity(),
                           -std::numeric_limits<double>::infinity(),
                           -std::numeric_limits<double>::infinity()};
  bool unbounded{false};
};

Ref_t create_field_group(Detector& description, xml_h e) {
  xml_comp_t x_group(e);
  auto* group = new FieldGroup();
  for (xml_coll_t c(e, _U(field)); c; ++c) {
    xml_h child        = c;
    xml_comp_t x_child = c;
    std::string type   = x_child.typeStr();
    CartesianField f(Ref_t(PluginService::Create<NamedObject*>(type, &description, &child)));
    if (!f.isValid()) {
      throw std::runtime_error("epic_FieldGroup " + x_group.nameStr() +
                               ": failed to create member field " + x_child.nameStr() +
                               " of type " + type);
    }
    if (f.fieldType() != CartesianField::MAGNETIC) {
      throw std::runtime_error("epic_FieldGroup " + x_group.nameStr() + ": member " +
                               x_child.nameStr() + " is not a pure magnetic field");
    }
    group->add(f);
    const auto& m = group->members.back();
    printout(DEBUG, "FieldGroup", "%s: member %s [%s] AABB %s (%g,%g,%g) - (%g,%g,%g) cm",
             x_group.nameStr().c_str(), x_child.nameStr().c_str(), type.c_str(),
             m.bounded ? "" : "NONE", m.lo[0] / cm, m.lo[1] / cm, m.lo[2] / cm, m.hi[0] / cm,
             m.hi[1] / cm, m.hi[2] / cm);
  }
  if (group->unbounded) {
    printout(WARNING, "FieldGroup",
             "%s: contains a member without bounding box; group early-out disabled",
             x_group.nameStr().c_str());
  } else {
    printout(INFO, "FieldGroup", "%s: %zu members, AABB (%g,%g,%g) - (%g,%g,%g) cm",
             x_group.nameStr().c_str(), group->members.size(), group->lo[0] / cm,
             group->lo[1] / cm, group->lo[2] / cm, group->hi[0] / cm, group->hi[1] / cm,
             group->hi[2] / cm);
  }
  CartesianField obj;
  obj.assign(group, x_group.nameStr(), "FieldGroup");
  return obj;
}

} // namespace

DECLARE_XMLELEMENT(epic_FieldGroup, create_field_group)
