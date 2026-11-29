// SPDX-License-Identifier: LGPL-3.0-or-later
// Copyright (C) 2023 - 2026 Wouter Deconinck, Dhevan Gangadharan, Aranya Giri

#include <DD4hep/DetFactoryHelper.h>
#include <DD4hep/FieldTypes.h>
#include <DD4hep/Printout.h>
#include <XML/Utilities.h>

#include <cstdlib>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
namespace fs = std::filesystem;

#include "BoundedField.h"
#include "FileLoaderHelper.h"

using namespace dd4hep;

//  Two coordinate options:
//  coord_type="BrBz"
//    expected fields contained within <dimensions>:
//          <R step="" min="" max=""/>
//          <Z step="" min="" max=""/>
//  coord_type="BxByBz"
//    expected fields contained within <dimensions>:
//          <X step="" min="" max=""/>
//          <Y step="" min="" max=""/>
//          <Z step="" min="" max=""/>

// implementation of the field map
class FieldMapB : public dd4hep::CartesianField::Object, public epic::BoundedField {

  enum FieldCoord { BrBz, BxByBz };

public:
  FieldMapB(const std::string& field_type_str = "magnetic",
            const std::string& coord_type_str = "BrBz");
  void Configure(std::vector<xml_comp_t> dimensions);
  void LoadMap(const std::string& map_file, float scale);
  bool GetIndices(float R, float Z, int* idxR, int* idxZ, float* deltaR, float* deltaZ) const;
  bool GetIndices(float X, float Y, float Z, int* idxX, int* idxY, int* idxZ, float* deltaX,
                  float* deltaY, float* deltaZ) const;
  void SetCoordTranslation(const Transform3D& tr) {
    coordTranslate     = tr;
    coordTranslate_inv = tr.Inverse();
  }
  void SetFieldRotation(const Transform3D& tr) {
    fieldRot     = tr;
    fieldRot_inv = tr.Inverse();
  }

  virtual void fieldComponents(const double* pos, double* field);
  bool boundingBox(std::array<double, 3>& lo, std::array<double, 3>& hi) const override;

private:
  FieldCoord fieldCoord;                                   // field coordinate type
  std::optional<Transform3D> coordTranslate{std::nullopt}; // coord translation
  std::optional<Transform3D> coordTranslate_inv{std::nullopt};
  std::optional<Transform3D> fieldRot{std::nullopt}; // field rotation
  std::optional<Transform3D> fieldRot_inv{std::nullopt};
  std::vector<float> steps, mins, maxs;                    // B map cell info
  std::vector<std::vector<std::array<float, 2>>> Bvals_RZ; // B map values:  {R}, {Z}, {Br,Bz}
  std::vector<std::vector<std::vector<std::array<float, 3>>>>
      Bvals_XYZ; // B map values: {X}, {Y}, {Z}, {Bx,By,Bz}
};

// constructor
FieldMapB::FieldMapB(const std::string& field_type_str, const std::string& coord_type_str) {
  std::string ftype = field_type_str;
  for (auto& c : ftype) {
    c = tolower(c);
  }

  // set type
  if (ftype == "magnetic") {
    field_type = CartesianField::MAGNETIC;
  } else if (ftype == "electric") {
    field_type = CartesianField::ELECTRIC;
  } else {
    field_type = CartesianField::UNKNOWN;
    printout(ERROR, "FieldMap", "Unknown field type " + ftype);
  }

  if (coord_type_str.compare("BrBz") == 0) { // BrBz
    fieldCoord = FieldCoord::BrBz;
  } else { // BxByBz
    fieldCoord = FieldCoord::BxByBz;
  }
}

// fill field vector
void FieldMapB::Configure(std::vector<xml_comp_t> dimensions) {
  // Fill vectors with step size, min, max for each dimension
  for (auto el : dimensions) {
    steps.push_back(el.step());
    mins.push_back(getAttrOrDefault<float>(el, _Unicode(min), 0));
    maxs.push_back(getAttrOrDefault<float>(el, _Unicode(max), 0));
  }

  if (fieldCoord == FieldCoord::BrBz) {
    // N bins increased by 1 beyond grid size to account for edge cases at upper limits
    int nr = std::roundf((maxs[0] - mins[0]) / steps[0]) + 2;
    int nz = std::roundf((maxs[1] - mins[1]) / steps[1]) + 2;

    Bvals_RZ.resize(nr);
    for (auto& B2 : Bvals_RZ) {
      B2.resize(nz);
    }
  } else {
    // N bins increased by 1 beyond grid size to account for edge cases at upper limits
    int nx = std::roundf((maxs[0] - mins[0]) / steps[0]) + 2;
    int ny = std::roundf((maxs[1] - mins[1]) / steps[1]) + 2;
    int nz = std::roundf((maxs[2] - mins[2]) / steps[2]) + 2;

    Bvals_XYZ.resize(nx);
    for (auto& B3 : Bvals_XYZ) {
      B3.resize(ny);
      for (auto& B2 : B3) {
        B2.resize(nz);
      }
    }
  }
}

// get RZ cell indices corresponding to point of interest
bool FieldMapB::GetIndices(float R, float Z, int* idxR, int* idxZ, float* deltaR,
                           float* deltaZ) const {
  // boundary check
  if (R > maxs[0] || R < mins[0] || Z > maxs[1] || Z < mins[1]) {
    return false;
  }

  // get indices
  float idx_1_f, idx_2_f;
  *deltaR = std::modf((R - mins[0]) / steps[0], &idx_1_f);
  *deltaZ = std::modf((Z - mins[1]) / steps[1], &idx_2_f);
  *idxR   = static_cast<int>(idx_1_f);
  *idxZ   = static_cast<int>(idx_2_f);

  return true;
}

// get XYZ cell indices corresponding to point of interest
bool FieldMapB::GetIndices(float X, float Y, float Z, int* idxX, int* idxY, int* idxZ,
                           float* deltaX, float* deltaY, float* deltaZ) const {
  // boundary check
  if (X > maxs[0] || X < mins[0] || Y > maxs[1] || Y < mins[1] || Z > maxs[2] || Z < mins[2]) {
    return false;
  }

  // get indices
  float idx_1_f, idx_2_f, idx_3_f;
  *deltaX = std::modf((X - mins[0]) / steps[0], &idx_1_f);
  *deltaY = std::modf((Y - mins[1]) / steps[1], &idx_2_f);
  *deltaZ = std::modf((Z - mins[2]) / steps[2], &idx_3_f);
  *idxX   = static_cast<int>(idx_1_f);
  *idxY   = static_cast<int>(idx_2_f);
  *idxZ   = static_cast<int>(idx_3_f);

  return true;
}

// load data
void FieldMapB::LoadMap(const std::string& map_file, float scale) {
  std::string line;
  std::ifstream input(map_file);
  if (!input) {
    printout(ERROR, "FieldMapB", "FieldMapB Error: file " + map_file + " cannot be read.");
  }

  std::vector<float> coord = {};
  std::vector<float> Bcomp = {};

  while (std::getline(input, line).good()) {
    std::istringstream iss(line);

    coord.clear();
    Bcomp.clear();

    if (fieldCoord == FieldCoord::BrBz) {
      coord.resize(2);
      Bcomp.resize(2);
      iss >> coord[0] >> coord[1] >> Bcomp[0] >> Bcomp[1];

      int ir, iz;
      float dr, dz;
      if (!GetIndices(coord[0], coord[1], &ir, &iz, &dr, &dz)) {
        printout(WARNING, "FieldMapB", "coordinates out of range, skipped it.");
      } else { // scale field
        Bvals_RZ[ir][iz] = {Bcomp[0] * scale * float(tesla), Bcomp[1] * scale * float(tesla)};
      }
    } else {
      coord.resize(3);
      Bcomp.resize(3);
      iss >> coord[0] >> coord[1] >> coord[2] >> Bcomp[0] >> Bcomp[1] >> Bcomp[2];

      int ix, iy, iz;
      float dx, dy, dz;
      if (!GetIndices(coord[0], coord[1], coord[2], &ix, &iy, &iz, &dx, &dy, &dz)) {
        printout(WARNING, "FieldMap", "coordinates out of range, skipped it.");
      } else { // scale and rotate B field vector
        auto B = ROOT::Math::XYZPoint(Bcomp[0], Bcomp[1], Bcomp[2]);
        B *= scale * float(tesla);
        if (fieldRot.has_value()) {
          B = fieldRot.value() * B;
        }
        Bvals_XYZ[ix][iy][iz] = {float(B.x()), float(B.y()), float(B.z())};
      }
    }
  }
}

// world-frame bounding box of the map (coordinate translation only, no rotation of coordinates)
bool FieldMapB::boundingBox(std::array<double, 3>& lo, std::array<double, 3>& hi) const {
  if (fieldCoord == FieldCoord::BrBz) {
    lo = {-maxs[0], -maxs[0], mins[1]};
    hi = {+maxs[0], +maxs[0], maxs[1]};
  } else {
    lo = {mins[0], mins[1], mins[2]};
    hi = {maxs[0], maxs[1], maxs[2]};
  }
  if (coordTranslate.has_value()) {
    const auto t      = coordTranslate.value() * ROOT::Math::XYZPoint(0, 0, 0);
    const double d[3] = {t.x(), t.y(), t.z()};
    for (int i = 0; i < 3; ++i) {
      lo[i] += d[i];
      hi[i] += d[i];
    }
  }
  return true;
}

// get field components
void FieldMapB::fieldComponents(const double* pos, double* field) {
  if (std::isnan(pos[0]) || std::isnan(pos[1]) || std::isnan(pos[2])) {
    printout(ERROR, "FieldMapB", "fieldComponents called for pos = (%f, %f, %f)", pos[0], pos[1],
             pos[2]);
    std::_Exit(EXIT_FAILURE);
  }

  // coordinate conversion
  auto p = coordTranslate_inv.has_value()
               ? coordTranslate_inv.value() * ROOT::Math::XYZPoint(pos[0], pos[1], pos[2])
               : ROOT::Math::XYZPoint(pos[0], pos[1], pos[2]);

  if (fieldCoord == FieldCoord::BrBz) {
    // coordinates conversion
    const float r = sqrt(p.x() * p.x() + p.y() * p.y());
    const float z = p.z();

    int ir, iz;
    float dr, dz;
    if (!GetIndices(r, z, &ir, &iz, &dr, &dz)) {
      // out of range
      return;
    }

    // p1    p3
    //    p
    // p0    p2
    auto& p0 = Bvals_RZ[ir][iz];
    auto& p1 = Bvals_RZ[ir][iz + 1];
    auto& p2 = Bvals_RZ[ir + 1][iz];
    auto& p3 = Bvals_RZ[ir + 1][iz + 1];

    // Bilinear interpolation
    float Br = p0[0] * (1 - dr) * (1 - dz) + p1[0] * (1 - dr) * dz + p2[0] * dr * (1 - dz) +
               p3[0] * dr * dz;

    float Bz = p0[1] * (1 - dr) * (1 - dz) + p1[1] * (1 - dr) * dz + p2[1] * dr * (1 - dz) +
               p3[1] * dr * dz;

    // convert Br Bz to Bx By Bz and rotate field
    // cos(phi) = x/r, sin(phi) = y/r; on the axis use phi = 0 (as atan2(0,0) did)
    const double rd   = std::sqrt(p.x() * p.x() + p.y() * p.y());
    const double cphi = rd > 0 ? p.x() / rd : 1.0;
    const double sphi = rd > 0 ? p.y() / rd : 0.0;
    auto B            = fieldRot.has_value()
                            ? fieldRot.value() * ROOT::Math::XYZPoint(Br * cphi, Br * sphi, Bz)
                            : ROOT::Math::XYZPoint(Br * cphi, Br * sphi, Bz);
    field[0] += B.x();
    field[1] += B.y();
    field[2] += B.z();
  } else { // BxByBz

    int ix, iy, iz;
    float dx, dy, dz;
    if (!GetIndices(p.x(), p.y(), p.z(), &ix, &iy, &iz, &dx, &dy, &dz)) {
      return; // out of range
    }

    float b[3] = {0};
    for (int comp = 0; comp < 3; comp++) { // field component loop
      // Trilinear interpolation
      // First along X, along 4 lines
      float b00 = Bvals_XYZ[ix][iy][iz][comp] * (1 - dx) + Bvals_XYZ[ix + 1][iy][iz][comp] * dx;
      float b01 =
          Bvals_XYZ[ix][iy][iz + 1][comp] * (1 - dx) + Bvals_XYZ[ix + 1][iy][iz + 1][comp] * dx;
      float b10 =
          Bvals_XYZ[ix][iy + 1][iz][comp] * (1 - dx) + Bvals_XYZ[ix + 1][iy + 1][iz][comp] * dx;
      float b11 = Bvals_XYZ[ix][iy + 1][iz + 1][comp] * (1 - dx) +
                  Bvals_XYZ[ix + 1][iy + 1][iz + 1][comp] * dx;
      // Next along Y, along 2 lines
      float b0 = b00 * (1 - dy) + b10 * dy;
      float b1 = b01 * (1 - dy) + b11 * dy;
      // Finally along Z
      b[comp] = b0 * (1 - dz) + b1 * dz;
    }

    // field rotation done in LoadMap()
    field[0] += b[0];
    field[1] += b[1];
    field[2] += b[2];
  }

  return;
}

// assign the field map to CartesianField
static Ref_t create_field_map_b(Detector& /*lcdd*/, xml::Handle_t handle) {
  xml_comp_t x_par(handle);

  if (!x_par.hasAttr(_Unicode(field_map))) {
    throw std::runtime_error(
        "FieldMapB Error: must have an xml attribute \"field_map\" for the field map.");
  }

  CartesianField field;
  std::string field_type = x_par.attr<std::string>(_Unicode(field_type));

  std::string coord_type = x_par.attr<std::string>(_Unicode(coord_type));

  // dimensions
  xml_comp_t x_dim = x_par.dimensions();

  // vector of dimension parameters: step, min, max
  std::vector<xml_comp_t> dimensions;

  if (coord_type.compare("BrBz") == 0) {
    dimensions.push_back(x_dim.child(_Unicode(R)));
    dimensions.push_back(x_dim.child(_Unicode(Z)));
  } else if (coord_type.compare("BxByBz") == 0) {
    dimensions.push_back(x_dim.child(_Unicode(X)));
    dimensions.push_back(x_dim.child(_Unicode(Y)));
    dimensions.push_back(x_dim.child(_Unicode(Z)));
  } else {
    printout(ERROR, "FieldMapB", "Coordinate type: " + coord_type + ", is not BrBz nor BxByBz");
    std::_Exit(EXIT_FAILURE);
  }

  std::string field_map_file  = x_par.attr<std::string>(_Unicode(field_map));
  std::string field_map_url   = x_par.attr<std::string>(_Unicode(url));
  std::string field_map_cache = getAttrOrDefault<std::string>(x_par, _Unicode(cache), "");

  EnsureFileFromURLExists(field_map_url, field_map_file, field_map_cache);

  float field_map_scale = x_par.attr<float>(_Unicode(scale));

  if (!fs::exists(fs::path(field_map_file))) {
    printout(ERROR, "FieldMapB", "file " + field_map_file + " does not exist");
    printout(ERROR, "FieldMapB", "use a FileLoader plugin before the field element");
    std::_Exit(EXIT_FAILURE);
  }

  auto map = new FieldMapB(field_type, coord_type);
  map->Configure(dimensions);

  // translation
  if (x_dim.hasChild(_Unicode(rotationField))) {
    static float deg2r = ROOT::Math::Pi() / 180.;
    xml_comp_t rot_dim = x_dim.child(_Unicode(rotationField));
    RotationZYX rot(rot_dim.z() * deg2r, rot_dim.y() * deg2r, rot_dim.x() * deg2r);
    map->SetFieldRotation(Transform3D(rot));
  }
  // rotation
  if (x_dim.hasChild(_Unicode(translationCoord))) {
    xml_comp_t trans_dim = x_dim.child(_Unicode(translationCoord));
    Translation3D trans(trans_dim.x(), trans_dim.y(), trans_dim.z());
    map->SetCoordTranslation(Transform3D(trans));
  }

  map->LoadMap(field_map_file, field_map_scale);
  field.assign(map, x_par.nameStr(), "FieldMapB");

  return field;
}

DECLARE_XMLELEMENT(epic_FieldMapB, create_field_map_b)
