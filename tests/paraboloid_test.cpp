/* SPDX-License-Identifier: LGPL-2.1-or-later
 *
 * Copyright (c) 2026 John Cairns <john@2ad.com>
 */
/*
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public
 * License as published by the Free Software Foundation; either
 * version 2.1 of the License, or (at your option) any later version.
 *
 * This library is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with this library; if not, write to the Free Software
 * Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301  USA
 */

/*
 * GMANParaboloid sweeps the RenderMan curve r = rmax * sqrt(z / zmax) from
 * zmin to zmax. Every point and normal is held to that formula, written out
 * here from the specification: the apex sits at z == 0, a paraboloid whose
 * zmin is above 0 opens to a circle at its lower end, and a z below 0 under a
 * positive zmax collapses onto the axis.
 */

#include <cmath>
#include <numbers>
#include <string>

#include "check.h"
#include "gmanparameterlist.h"
#include "gmanprimitives.h"

namespace {

constexpr RtFloat kTolerance = 1e-5f;
constexpr RtFloat kApexNormalTolerance = 1e-2f;
constexpr int kGridSteps = 16;
constexpr RtFloat kFullTurn = 360.0f;

struct Shape {
  char const* name;
  RtFloat rmax;
  RtFloat zmin;
  RtFloat zmax;
};

constexpr Shape kApexAtLowerEnd = {"1 0 2 360", 1.0f, 0.0f, 2.0f};
constexpr Shape kRaisedLowerEnd = {"1 0.5 1 360", 1.0f, 0.5f, 1.0f};
constexpr Shape kWideRaisedLowerEnd = {"1 0.5 2 360", 1.0f, 0.5f, 2.0f};
constexpr Shape kStraddlingApex = {"1 -1 1 360", 1.0f, -1.0f, 1.0f};
constexpr Shape kShapes[] = {kApexAtLowerEnd, kRaisedLowerEnd, kWideRaisedLowerEnd, kStraddlingApex};

bool near(double a, double b, double tolerance) { return std::fabs(a - b) <= tolerance; }

GMANParaboloid build(Shape const& shape) {
  return GMANParaboloid(shape.rmax, shape.zmin, shape.zmax, kFullTurn, GMANParameterList());
}

double specZ(Shape const& shape, double v) { return (double)shape.zmin + ((double)shape.zmax - shape.zmin) * v; }

double specRadius(Shape const& shape, double v) {
  const auto ratio = specZ(shape, v) / shape.zmax;
  if (ratio < 0.0)
    return 0.0;
  return shape.rmax * std::sqrt(ratio);
}

double specTheta(double u) { return u * 2.0 * std::numbers::pi; }

bool finite(GMANPoint const& p) {
  return std::isfinite(p.getX()) && std::isfinite(p.getY()) && std::isfinite(p.getZ());
}

bool finite(GMANVector const& n) {
  return std::isfinite(n.getX()) && std::isfinite(n.getY()) && std::isfinite(n.getZ());
}

void checkPoint(std::string const& label, GMANPoint const& p, double x, double y, double z) {
  check(near(p.getX(), x, kTolerance) && near(p.getY(), y, kTolerance) && near(p.getZ(), z, kTolerance),
        label + ": point (" + std::to_string(p.getX()) + ", " + std::to_string(p.getY()) + ", " +
            std::to_string(p.getZ()) + ") is (" + std::to_string(x) + ", " + std::to_string(y) + ", " +
            std::to_string(z) + ")");
}

void checkEnds(Shape const& shape, double vLower, double radiusLower, double zLower, double radiusUpper) {
  const auto paraboloid = build(shape);
  const auto name = std::string(shape.name);
  for (const auto u : {0.0, 0.25}) {
    const auto lower = paraboloid.getLocation(u, vLower);
    checkPoint(name + " v=" + std::to_string(vLower) + " u=" + std::to_string(u), lower,
               radiusLower * std::cos(specTheta(u)), radiusLower * std::sin(specTheta(u)), zLower);

    const auto upper = paraboloid.getLocation(u, 1.0);
    checkPoint(name + " v=1 u=" + std::to_string(u), upper, radiusUpper * std::cos(specTheta(u)),
               radiusUpper * std::sin(specTheta(u)), shape.zmax);
  }
}

void testEveryGridPointFollowsTheSpecification() {
  for (auto const& shape : kShapes) {
    const auto paraboloid = build(shape);
    for (auto iu = 0; iu <= kGridSteps; ++iu) {
      const auto u = (double)iu / kGridSteps;
      for (auto iv = 0; iv <= kGridSteps; ++iv) {
        const auto v = (double)iv / kGridSteps;
        const auto radius = specRadius(shape, v);
        const auto p = paraboloid.getLocation(u, v);
        check(finite(p), std::string(shape.name) + ": every grid point is finite");
        checkPoint(std::string(shape.name) + " grid (" + std::to_string(u) + ", " + std::to_string(v) + ")", p,
                   radius * std::cos(specTheta(u)), radius * std::sin(specTheta(u)), specZ(shape, v));
      }
    }
  }
}

void testApexAtLowerEnd() {
  const auto paraboloid = build(kApexAtLowerEnd);
  for (const auto u : {0.0, 0.25}) {
    checkPoint("apex 1 0 2 360 v=0", paraboloid.getLocation(u, 0.0), 0.0, 0.0, 0.0);
    const auto middle = paraboloid.getLocation(u, 0.5);
    checkPoint("1 0 2 360 v=0.5", middle, (1.0 / std::numbers::sqrt2) * std::cos(specTheta(u)),
               (1.0 / std::numbers::sqrt2) * std::sin(specTheta(u)), 1.0);
    const auto top = paraboloid.getLocation(u, 1.0);
    checkPoint("1 0 2 360 v=1", top, std::cos(specTheta(u)), std::sin(specTheta(u)), 2.0);
  }
}

void testRaisedLowerEndOpensToACircle() {
  checkEnds(kRaisedLowerEnd, 0.0, 1.0 / std::numbers::sqrt2, 0.5, 1.0);
  checkEnds(kWideRaisedLowerEnd, 0.0, 0.5, 0.5, 1.0);
}

void testBelowTheApexCollapsesOntoTheAxis() {
  const auto paraboloid = build(kStraddlingApex);
  for (auto iv = 0; iv <= kGridSteps / 2; ++iv) {
    const auto v = (double)iv / kGridSteps;
    const auto p = paraboloid.getLocation(0.25, v);
    check(near(p.getX(), 0.0, kTolerance) && near(p.getY(), 0.0, kTolerance),
          "1 -1 1 360: radius is 0 for v <= 0.5 (v=" + std::to_string(v) + ")");
  }
  const auto top = paraboloid.getLocation(0.25, 1.0);
  checkPoint("1 -1 1 360 v=1", top, 0.0, 1.0, 1.0);
}

void testNormalsFollowTheSpecification() {
  for (auto const& shape : kShapes) {
    const auto paraboloid = build(shape);
    for (auto iu = 0; iu <= kGridSteps; ++iu) {
      const auto u = (double)iu / kGridSteps;
      for (auto iv = 0; iv <= kGridSteps; ++iv) {
        const auto v = (double)iv / kGridSteps;
        const auto where = std::string(shape.name) + " (" + std::to_string(u) + ", " + std::to_string(v) + ")";
        const auto n = paraboloid.getNormal(u, v);
        check(finite(n), where + ": normal is finite");
        const auto length =
            std::sqrt((double)n.getX() * n.getX() + (double)n.getY() * n.getY() + (double)n.getZ() * n.getZ());
        check(near(length, 1.0, kTolerance), where + ": normal has unit length");

        const auto z = specZ(shape, v);
        if (!(z * shape.zmax > 0.0))
          continue;
        const auto slope = shape.rmax / (2.0 * std::sqrt(z * shape.zmax));
        const auto scale = 1.0 / std::sqrt(1.0 + slope * slope);
        check(near(n.getX(), scale * std::cos(specTheta(u)), kTolerance) &&
                  near(n.getY(), scale * std::sin(specTheta(u)), kTolerance) &&
                  near(n.getZ(), -scale * slope, kTolerance),
              where + ": normal is (cos theta, sin theta, -dr/dz) of r = rmax * sqrt(z / zmax), normalized");
      }
    }
  }
}

void testApexNormalIsTheAxis() {
  const auto paraboloid = build(kApexAtLowerEnd);
  const auto n = paraboloid.getNormal(0.0, 0.0);
  check(near(n.getX(), 0.0, kApexNormalTolerance) && near(n.getY(), 0.0, kApexNormalTolerance) &&
            near(n.getZ(), -1.0, kApexNormalTolerance),
        "1 0 2 360: the apex normal is the axis direction (0, 0, -1)");
}

} // namespace

int main() {
  testEveryGridPointFollowsTheSpecification();
  testApexAtLowerEnd();
  testRaisedLowerEndOpensToACircle();
  testBelowTheApexCollapsesOntoTheAxis();
  testNormalsFollowTheSpecification();
  testApexNormalIsTheAxis();

  return checkSummary("GMANParaboloid draws the radius RenderMan defines and its normal follows");
}
