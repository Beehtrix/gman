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
 * gmanrasterprimitivefactory.cpp's diceCountFor sizes each polygon edge on
 * its own: clamp(ceil(L / sqrt(ShadingRate)), 1, 16), L the edge's
 * raster-space length. This suite builds a single triangle through the
 * factory (GMANRasterPrimitiveFactory::getRSPolygonMesh, called directly) and
 * counts the vertices that lie on each of its three edges, corners included:
 * an edge of count m carries m + 1. A triangle of counts (a, b, c) emits at
 * most max(a, b, c)^2 facets, exactly that many when the three counts agree.
 *
 * The oracle never calls diceCountFor. Perspective cases are right triangles
 * at a fixed camera-space depth (z=10), legs along x and y, so the projection
 * is exactly affine across them: raster L = (xres / (right-left)) * (1 /
 * tan(fov/2)) * length / z, with fov 60 rather than 90 so a stray hardcoded 90
 * fails loudly. Each case picks its legs so every edge lands at a target
 * pixel count half a pixel or so off an integer, then reads the expected
 * counts back from the legs as RtFloat stores them. One orthographic case at
 * 64 pixels per world unit puts a leg on an exact integer.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <optional>
#include <string>
#include <vector>

#include "check.h"
#include "gmanattributes.h"
#include "gmandictionary.h"
#include "gmanobject.h"
#include "gmanoptions.h"
#include "gmanowned.h"
#include "gmanparameterlist.h"
#include "gmanpolygonmesh.h"
#include "gmanpolygonmeshfactory.h"
#include "gmanprimitives.h"
#include "gmanrasterprimitivefactory.h"
#include "gmantransform.h"

namespace {

const RtFloat kFov = 60.0f;
const RtInt kXres = 200;
const RtInt kYres = 200;
const RtFloat kDepth = 10.0f;
const RtInt kOrthographicRes = 128;
const double kOrthographicScale = 64.0;
const int kDiceCap = 16;
const double kEdgeTolerance = 1e-4;

using Corners = std::array<GMANPoint, 3>;
using Counts = std::array<int, 3>;

GMANOptions makeOptions(bool nonDefaultScreenWindow) {
  GMANOptions options;
  options.setFormat(kXres, kYres, 1);

  GMANDictionary dictionary;
  RtToken tokens[1] = {RI_FOV};
  RtFloat fovValue = kFov;
  RtPointer parms[1] = {&fovValue};
  GMANParameterList pl(dictionary, 1, tokens, parms);
  options.setProjection("perspective", pl);

  if (nonDefaultScreenWindow) {
    // Halves the default screen window without touching the raster
    // resolution GMANOptions::getRasterInfo derives from format alone, which
    // doubles the raster scale below: a caller that ignored ScreenWindow
    // would size every edge at half what this suite expects.
    options.setScreenWindow(-0.5f, 0.5f, -0.5f, 0.5f);
  }
  return options;
}

GMANOptions makeOrthographicOptions() {
  GMANOptions options;
  options.setFormat(kOrthographicRes, kOrthographicRes, 1);
  return options;
}

// Pixels per world unit at kDepth under the perspective options.
double rasterScale(bool nonDefaultScreenWindow) {
  const double windowWidth = nonDefaultScreenWindow ? 1.0 : 2.0;
  const double invT = 1.0 / std::tan((kFov / 2.0) * std::numbers::pi / 180.0);
  return (kXres / windowWidth) * invT / kDepth;
}

RtFloat legFor(double targetPixels, bool nonDefaultScreenWindow) {
  return (RtFloat)(targetPixels / rasterScale(nonDefaultScreenWindow));
}

int oracleCount(double pixels, double shadingRate) {
  const double divisions = std::ceil(pixels / std::sqrt(shadingRate));
  return (int)std::clamp(divisions, 1.0, (double)kDiceCap);
}

Corners rightTriangle(RtFloat legX, RtFloat legY, RtFloat z) {
  return {GMANPoint(0, 0, z), GMANPoint(legX, 0, z), GMANPoint(0, legY, z)};
}

// Counts of the edges corner0-corner1, corner1-corner2, corner2-corner0 of
// rightTriangle(legX, legY, ...) at pixelsPerUnit raster pixels per world unit.
Counts rightTriangleCounts(RtFloat legX, RtFloat legY, double pixelsPerUnit, double shadingRate) {
  const double x = (double)legX * pixelsPerUnit;
  const double y = (double)legY * pixelsPerUnit;
  return {oracleCount(x, shadingRate), oracleCount(std::hypot(x, y), shadingRate), oracleCount(y, shadingRate)};
}

gman::Owned<GMANPrimitive> runTriangle(Corners const& corners, GMANOptions const& options, GMANAttributes const& attr) {
  std::vector<RtFloat> p;
  for (GMANPoint const& corner : corners) {
    p.push_back(corner.getX());
    p.push_back(corner.getY());
    p.push_back(corner.getZ());
  }

  GMANDictionary dictionary;
  RtToken tokens[1] = {RI_P};
  RtPointer parms[1] = {p.data()};
  std::optional<GMANPolygonMesh> const mesh = gman::polygonMesh(3, dictionary, 1, tokens, parms, nullptr);
  GMANTransform transform;
  GMANRasterPrimitiveFactory mgr;
  GMANOptions optionsCopy = options;
  GMANAttributes attrCopy = attr;
  check(mesh.has_value(), "runTriangle: the factory builds a mesh");
  if (!mesh.has_value()) {
    return nullptr;
  }
  return mgr.getRSPolygonMesh(*mesh, optionsCopy, attrCopy, transform);
}

int countFaces(GMANObject* object) {
  if (object == nullptr || object->getBody() == nullptr) {
    return 0;
  }
  GMANSurface* surface = object->getBody()->getSurface();
  int count = 0;
  for (GMANFace* face = surface ? surface->getFace() : nullptr; face != nullptr; face = face->getNext()) {
    ++count;
  }
  return count;
}

std::vector<GMANVertex*> vertexChain(GMANObject* object) {
  std::vector<GMANVertex*> chain;
  for (GMANVertex* v = object->getVert(); v != nullptr; v = v->getNext()) {
    chain.push_back(v);
  }
  return chain;
}

double distanceToSegment(GMANPoint const& p, GMANPoint const& a, GMANPoint const& b) {
  const double abx = (double)b.getX() - a.getX();
  const double aby = (double)b.getY() - a.getY();
  const double abz = (double)b.getZ() - a.getZ();
  const double apx = (double)p.getX() - a.getX();
  const double apy = (double)p.getY() - a.getY();
  const double apz = (double)p.getZ() - a.getZ();
  const double lengthSquared = abx * abx + aby * aby + abz * abz;
  const double along = std::clamp((apx * abx + apy * aby + apz * abz) / lengthSquared, 0.0, 1.0);
  const double dx = apx - along * abx;
  const double dy = apy - along * aby;
  const double dz = apz - along * abz;
  return std::sqrt(dx * dx + dy * dy + dz * dz);
}

double edgeLength(GMANPoint const& a, GMANPoint const& b) {
  const double dx = (double)b.getX() - a.getX();
  const double dy = (double)b.getY() - a.getY();
  const double dz = (double)b.getZ() - a.getZ();
  return std::sqrt(dx * dx + dy * dy + dz * dz);
}

int verticesOnEdge(std::vector<GMANVertex*> const& chain, GMANPoint const& a, GMANPoint const& b) {
  const double tolerance = kEdgeTolerance * edgeLength(a, b);
  int count = 0;
  for (GMANVertex* v : chain) {
    if (distanceToSegment(v->getLocation(), a, b) <= tolerance) {
      ++count;
    }
  }
  return count;
}

// One triangle diced under options and attr: each edge whose endpoints are
// finite carries counts[edge] + 1 vertices, and the facet count sits within
// [a + b + c - 2, max^2], at max^2 exactly when the counts agree.
void checkTriangle(std::string const& label, Corners const& corners, GMANOptions const& options,
                   GMANAttributes const& attr, Counts const& counts) {
  auto prim = runTriangle(corners, options, attr);
  GMANObject* object = dynamic_cast<GMANObject*>(prim.get());
  check(object != nullptr, label + ": getRSPolygonMesh returns an object");
  if (object == nullptr) {
    return;
  }

  const std::vector<GMANVertex*> chain = vertexChain(object);
  for (int edge = 0; edge < 3; ++edge) {
    GMANPoint const& a = corners[edge];
    GMANPoint const& b = corners[(edge + 1) % 3];
    const bool finite = std::isfinite(edgeLength(a, b));
    if (!finite) {
      continue;
    }
    const int onEdge = verticesOnEdge(chain, a, b);
    check(onEdge == counts[edge] + 1, label + ": edge " + std::to_string(edge) + " carries " +
                                          std::to_string(counts[edge] + 1) + " vertices (got " +
                                          std::to_string(onEdge) + ")");
  }

  const int largest = *std::max_element(counts.begin(), counts.end());
  const int boundary = counts[0] + counts[1] + counts[2];
  const int faces = countFaces(object);
  const bool equalCounts = counts[0] == counts[1] && counts[1] == counts[2];
  check(faces <= largest * largest,
        label + ": at most " + std::to_string(largest * largest) + " facets (got " + std::to_string(faces) + ")");
  check(faces >= boundary - 2,
        label + ": at least " + std::to_string(boundary - 2) + " facets (got " + std::to_string(faces) + ")");
  if (equalCounts) {
    check(faces == largest * largest, label + ": equal counts dice to " + std::to_string(largest * largest) +
                                          " facets (got " + std::to_string(faces) + ")");
  }
}

} // namespace

int main() {
  const GMANOptions options = makeOptions(/*nonDefaultScreenWindow=*/false);
  const GMANAttributes defaultAttr; // ShadingRate = 1
  const double scale = rasterScale(false);

  // Legs and hypotenuse under one pixel: every edge one division, one facet.
  {
    const RtFloat legX = legFor(0.4, false);
    const RtFloat legY = legFor(0.3, false);
    checkTriangle("edges under 1px, count 1", rightTriangle(legX, legY, kDepth), options, defaultAttr,
                  rightTriangleCounts(legX, legY, scale, 1.0));
  }

  // 7.2px legs sit just past an integer: ceil(7.2) = 8, and the 10.18px
  // hypotenuse takes 11.
  {
    const RtFloat leg = legFor(7.2, false);
    checkTriangle("7.2px legs, just past an integer", rightTriangle(leg, leg, kDepth), options, defaultAttr,
                  rightTriangleCounts(leg, leg, scale, 1.0));
  }

  // 20px legs: every edge capped at 16, the equal-counts grid.
  {
    const RtFloat leg = legFor(20.0, false);
    checkTriangle("20px legs, capped at 16", rightTriangle(leg, leg, kDepth), options, defaultAttr,
                  rightTriangleCounts(leg, leg, scale, 1.0));
  }

  // The three edges of one triangle each divide on their own: 5.4px, 10.75px
  // and 9.3px edges take 6, 11 and 10.
  const RtFloat legX = legFor(5.4, false);
  const RtFloat legY = legFor(9.3, false);
  checkTriangle("three different counts", rightTriangle(legX, legY, kDepth), options, defaultAttr,
                rightTriangleCounts(legX, legY, scale, 1.0));

  // The same triangle under ShadingRate 4: each count halves, rounded up.
  GMANAttributes shadingRate4;
  shadingRate4.setShadingRate(4.0f);
  checkTriangle("three different counts, ShadingRate 4", rightTriangle(legX, legY, kDepth), options, shadingRate4,
                rightTriangleCounts(legX, legY, scale, 4.0));

  // A halved ScreenWindow doubles the raster scale. These legs and hypotenuse
  // take 5, 9 and 10 divisions under it and 3, 5 and 5 at the default window,
  // so a window that went unread fails each edge.
  {
    const GMANOptions windowedOptions = makeOptions(/*nonDefaultScreenWindow=*/true);
    const RtFloat windowedLegX = legFor(4.6, true);
    const RtFloat windowedLegY = legFor(8.3, true);
    checkTriangle("halved ScreenWindow", rightTriangle(windowedLegX, windowedLegY, kDepth), windowedOptions,
                  defaultAttr, rightTriangleCounts(windowedLegX, windowedLegY, rasterScale(true), 1.0));
  }

  // Orthographic at 64 pixels per world unit puts a leg of 0.125 units on
  // exactly 8 pixels: the count is 8, not 9, and the 11.3px hypotenuse takes 12.
  {
    const GMANOptions orthographicOptions = makeOrthographicOptions();
    checkTriangle("orthographic leg on exactly 8px", rightTriangle(0.125f, 0.125f, kDepth), orthographicOptions,
                  defaultAttr, rightTriangleCounts(0.125f, 0.125f, kOrthographicScale, 1.0));
  }

  // One corner behind the eye: the two edges at it fall back to 16 and the
  // third keeps the count its own length gives.
  {
    const RtFloat leg = legFor(5.4, false);
    Corners corners = rightTriangle(leg, leg, kDepth);
    corners[2] = GMANPoint(0, leg, -1.0f);
    const Counts counts = {oracleCount((double)leg * scale, 1.0), kDiceCap, kDiceCap};
    checkTriangle("corner behind the eye", corners, options, defaultAttr, counts);
  }

  // A non-positive ShadingRate sizes every edge at the cap.
  {
    const RtFloat leg = legFor(1.5, false);
    GMANAttributes shadingRate0;
    shadingRate0.setShadingRate(0.0f);
    checkTriangle("ShadingRate 0", rightTriangle(leg, leg, kDepth), options, shadingRate0,
                  {kDiceCap, kDiceCap, kDiceCap});
    GMANAttributes shadingRateNeg1;
    shadingRateNeg1.setShadingRate(-1.0f);
    checkTriangle("ShadingRate -1", rightTriangle(leg, leg, kDepth), options, shadingRateNeg1,
                  {kDiceCap, kDiceCap, kDiceCap});
  }

  // Edges finite and past INT_MAX pixels (a huge but legitimate triangle): the
  // clamp to [1, 16] happens before the ceil'd ratio becomes an RtInt, or
  // the conversion is undefined behaviour that only a sanitizer catches.
  {
    const RtFloat leg = legFor(3.0e9, false);
    checkTriangle("edges past INT_MAX pixels, capped at 16", rightTriangle(leg, leg, kDepth), options, defaultAttr,
                  {kDiceCap, kDiceCap, kDiceCap});
  }

  // A corner whose y and z are infinite projects to a NaN raster point, as
  // does every edge at it: those edges take the fallback of 16, and the edge
  // between the finite corners keeps its own count.
  {
    const RtFloat leg = legFor(5.4, false);
    const RtFloat inf = std::numeric_limits<RtFloat>::infinity();
    const Corners corners = {GMANPoint(0, 0, kDepth), GMANPoint(leg, 0, kDepth), GMANPoint(0, inf, inf)};
    const Counts counts = {oracleCount((double)leg * scale, 1.0), kDiceCap, kDiceCap};
    checkTriangle("an endpoint projecting to NaN", corners, options, defaultAttr, counts);
  }

  return checkSummary("polygondicecount holds");
}
