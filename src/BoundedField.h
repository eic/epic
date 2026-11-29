// SPDX-License-Identifier: LGPL-3.0-or-later
// Copyright (C) 2026 Wouter Deconinck

#pragma once

#include <array>

namespace epic {

/// Interface for epic field objects that know the world-frame axis-aligned
/// bounding box outside of which they contribute exactly zero field.
/// Used by epic_FieldGroup to skip whole sets of fields with a single test.
class BoundedField {
public:
  virtual ~BoundedField() = default;
  /// Fill lo/hi with the world-frame AABB; return false if unbounded.
  virtual bool boundingBox(std::array<double, 3>& lo, std::array<double, 3>& hi) const = 0;
};

} // namespace epic
