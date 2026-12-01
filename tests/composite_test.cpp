/* SPDX-License-Identifier: LGPL-2.1-or-later */

/* This is part of GMAN, a RenderMan-compatible renderer.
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
 * The front-to-back composite step of libgman: composeBehind clamps each
 * channel of the layer's opacity to [0, 1] before it shrinks the transmission,
 * and the transmission and colour it returns are exactly what that clamp
 * leaves. GMANColor's channel-wise product and difference are checked beside
 * it.
 */

#include <cmath>
#include <limits>
#include <string>

#include "check.h"
#include "gmancolor.h"
#include "gmancomposite.h"
#include "ri.h"

namespace {

constexpr RtFloat kNaN = std::numeric_limits<RtFloat>::quiet_NaN();
constexpr RtFloat kInfinity = std::numeric_limits<RtFloat>::infinity();

bool identical(GMANColor const& a, GMANColor const& b) {
  return a.getRed() == b.getRed() && a.getGreen() == b.getGreen() && a.getBlue() == b.getBlue();
}

std::string describe(GMANColor const& c) {
  return "(" + std::to_string(c.getRed()) + ", " + std::to_string(c.getGreen()) + ", " + std::to_string(c.getBlue()) +
         ")";
}

void checkComposeBehind(GMANColor const& Oi, GMANColor const& transmission, std::string const& label) {
  const auto Ci = GMANColor(0.1f, 0.2f, 0.3f);
  const auto composite = gman::composeBehind(gman::Composite{}, Ci, Oi);
  check(identical(composite.transmission, transmission),
        label + ": transmission " + describe(composite.transmission) + " is " + describe(transmission));
  check(identical(composite.colour, Ci), label + ": colour is the layer's Ci through full transmission");
}

void testComposeBehindClampsOpacity() {
  checkComposeBehind(GMANColor(1.5f, -0.5f, 0.25f), GMANColor(0.0f, 1.0f, 0.75f),
                     "a finite Oi above 1 reads 1 and one below 0 reads 0");
  checkComposeBehind(GMANColor(kNaN, kNaN, kNaN), GMANColor(0.0f, 0.0f, 0.0f), "a NaN Oi reads 1");
  checkComposeBehind(GMANColor(kInfinity, -kInfinity, 0.5f), GMANColor(0.0f, 1.0f, 0.5f),
                     "+infinity reads 1 and -infinity reads 0");
  checkComposeBehind(GMANColor(0.0f, 0.25f, 1.0f), GMANColor(1.0f, 0.75f, 0.0f),
                     "an Oi inside [0, 1] is used as given");
}

void testChannelwiseProduct() {
  const auto a = GMANColor(0.5f, 0.25f, 2.0f);
  const auto b = GMANColor(0.5f, 8.0f, 0.375f);
  const auto expected = GMANColor(0.25f, 2.0f, 0.75f);
  check(identical(a * b, expected), "the product of two colours multiplies each channel: " + describe(a * b));
  check(identical(b * a, expected), "the product of two colours commutes: " + describe(b * a));
}

void testChannelwiseDifference() {
  const auto opacity = GMANColor(0.25f, 0.5f, 1.0f);
  const auto remainder = GMANColor(1) - opacity;
  check(identical(remainder, GMANColor(0.75f, 0.5f, 0.0f)),
        "GMANColor(1) minus a colour leaves 1 - c per channel: " + describe(remainder));
  const auto difference = GMANColor(3.0f, 2.0f, 1.0f) - GMANColor(1.0f, 0.5f, 0.25f);
  check(identical(difference, GMANColor(2.0f, 1.5f, 0.75f)),
        "the difference of two colours subtracts the right from the left in each channel: " + describe(difference));
}

void testPartlyOpaque() {
  check(!gman::partlyOpaque(GMANAlpha(1.0f, 1.0f, 1.0f)), "an alpha of 1 in every channel is not partly opaque");
  check(gman::partlyOpaque(GMANAlpha(0.5f, 1.0f, 1.0f)), "a red alpha of 0.5 is partly opaque");
  check(gman::partlyOpaque(GMANAlpha(1.0f, 0.5f, 1.0f)), "a green alpha of 0.5 is partly opaque");
  check(gman::partlyOpaque(GMANAlpha(1.0f, 1.0f, 0.5f)), "a blue alpha of 0.5 is partly opaque");
  check(gman::partlyOpaque(GMANAlpha(0.0f, 0.0f, 0.0f)), "an alpha of 0 in every channel is partly opaque");
  const auto belowOne = std::nextafter(1.0f, 0.0f);
  check(gman::partlyOpaque(GMANAlpha(1.0f, 1.0f, belowOne)), "the largest value below 1 is partly opaque");
  check(gman::partlyOpaque(GMANAlpha(-0.5f, 1.0f, 1.0f)), "a negative alpha is partly opaque");
  check(gman::partlyOpaque(GMANAlpha(1.0f, -kInfinity, 1.0f)), "an alpha of -infinity is partly opaque");
  check(!gman::partlyOpaque(GMANAlpha(2.0f, kInfinity, 1.0f)), "an alpha above 1 is not partly opaque");
  check(!gman::partlyOpaque(GMANAlpha(kNaN, kNaN, kNaN)), "a NaN alpha reads as 1 and is not partly opaque");
  check(gman::partlyOpaque(GMANAlpha(kNaN, 0.5f, 1.0f)), "a NaN channel leaves a partial channel partly opaque");
}

void checkClampCoverage(GMANColor const& opacity, GMANColor const& expected, std::string const& label) {
  const auto clamped = gman::clampCoverage(opacity);
  check(identical(clamped, expected), label + ": " + describe(clamped) + " is " + describe(expected));
}

void testClampCoverage() {
  checkClampCoverage(GMANColor(kNaN, 0.25f, 0.5f), GMANColor(1.0f, 0.25f, 0.5f), "a NaN red channel reads 1");
  checkClampCoverage(GMANColor(0.25f, kNaN, 0.5f), GMANColor(0.25f, 1.0f, 0.5f), "a NaN green channel reads 1");
  checkClampCoverage(GMANColor(0.25f, 0.5f, kNaN), GMANColor(0.25f, 0.5f, 1.0f), "a NaN blue channel reads 1");
  checkClampCoverage(GMANColor(kInfinity, 0.25f, 0.5f), GMANColor(1.0f, 0.25f, 0.5f), "+infinity in red reads 1");
  checkClampCoverage(GMANColor(0.25f, kInfinity, 0.5f), GMANColor(0.25f, 1.0f, 0.5f), "+infinity in green reads 1");
  checkClampCoverage(GMANColor(0.25f, 0.5f, kInfinity), GMANColor(0.25f, 0.5f, 1.0f), "+infinity in blue reads 1");
  checkClampCoverage(GMANColor(-kInfinity, 0.25f, 0.5f), GMANColor(0.0f, 0.25f, 0.5f), "-infinity in red reads 0");
  checkClampCoverage(GMANColor(0.25f, -kInfinity, 0.5f), GMANColor(0.25f, 0.0f, 0.5f), "-infinity in green reads 0");
  checkClampCoverage(GMANColor(0.25f, 0.5f, -kInfinity), GMANColor(0.25f, 0.5f, 0.0f), "-infinity in blue reads 0");
  checkClampCoverage(GMANColor(1.5f, 0.25f, 0.5f), GMANColor(1.0f, 0.25f, 0.5f), "a finite red above 1 reads 1");
  checkClampCoverage(GMANColor(0.25f, 1.5f, 0.5f), GMANColor(0.25f, 1.0f, 0.5f), "a finite green above 1 reads 1");
  checkClampCoverage(GMANColor(0.25f, 0.5f, 1.5f), GMANColor(0.25f, 0.5f, 1.0f), "a finite blue above 1 reads 1");
  checkClampCoverage(GMANColor(-0.5f, 0.25f, 0.5f), GMANColor(0.0f, 0.25f, 0.5f), "a finite red below 0 reads 0");
  checkClampCoverage(GMANColor(0.25f, -0.5f, 0.5f), GMANColor(0.25f, 0.0f, 0.5f), "a finite green below 0 reads 0");
  checkClampCoverage(GMANColor(0.25f, 0.5f, -0.5f), GMANColor(0.25f, 0.5f, 0.0f), "a finite blue below 0 reads 0");
  checkClampCoverage(GMANColor(0.0f, 0.25f, 1.0f), GMANColor(0.0f, 0.25f, 1.0f),
                     "a value inside [0, 1] is used as given");
}

GMANColor withChannel(int channel, RtFloat value, RtFloat others) {
  const auto at = [channel, value, others](int c) { return c == channel ? value : others; };
  return GMANColor(at(0), at(1), at(2));
}

void testTransmissionNegligible() {
  constexpr RtFloat cutoff = (RtFloat)(1.0 / 255.0);
  constexpr RtFloat halfCount = (RtFloat)(0.5 / 255.0);
  constexpr RtFloat twoCounts = (RtFloat)(2.0 / 255.0);
  const auto belowCutoff = std::nextafter(cutoff, 0.0f);
  const auto aboveCutoff = std::nextafter(cutoff, 1.0f);
  const std::string names[3] = {"red", "green", "blue"};
  for (int channel = 0; channel < 3; ++channel) {
    const auto where = "in " + names[channel];
    check(gman::transmissionNegligible(withChannel(channel, halfCount, 0.0f)), "half a count is negligible " + where);
    check(gman::transmissionNegligible(withChannel(channel, belowCutoff, 0.0f)),
          "just below 1/255 is negligible " + where);
    check(!gman::transmissionNegligible(withChannel(channel, cutoff, 0.0f)),
          "exactly 1/255 is not negligible " + where);
    check(!gman::transmissionNegligible(withChannel(channel, aboveCutoff, 0.0f)),
          "just above 1/255 is not negligible " + where);
    check(!gman::transmissionNegligible(withChannel(channel, twoCounts, 0.0f)),
          "two counts are not negligible " + where);
    check(!gman::transmissionNegligible(withChannel(channel, 0.1f, 0.0f)), "a tenth is not negligible " + where);
    check(!gman::transmissionNegligible(withChannel(channel, belowCutoff, 1.0f)),
          "one negligible channel beside two that are not leaves the transmission visible, " + where);
  }
  check(gman::transmissionNegligible(GMANColor(0.0f, 0.0f, 0.0f)), "no transmission is negligible");
  check(gman::transmissionNegligible(GMANColor(belowCutoff, belowCutoff, belowCutoff)),
        "just below 1/255 in every channel is negligible");
  check(!gman::transmissionNegligible(GMANColor(1.0f, 1.0f, 1.0f)), "full transmission is not negligible");
}

void testComposeBehindStacksLayers() {
  const auto fresh = gman::Composite{};
  check(identical(fresh.colour, GMANColor(0.0f, 0.0f, 0.0f)) && identical(fresh.transmission, GMANColor(1.0f)),
        "a fresh composite is black with full transmission");
  const auto first = gman::composeBehind(fresh, GMANColor(0.5f, 0.25f, 0.125f), GMANColor(0.5f, 0.25f, 0.75f));
  check(identical(first.colour, GMANColor(0.5f, 0.25f, 0.125f)) &&
            identical(first.transmission, GMANColor(0.5f, 0.75f, 0.25f)),
        "a first layer adds its Ci and leaves 1 - Oi: " + describe(first.colour) + " and " +
            describe(first.transmission));
  const auto second = gman::composeBehind(first, GMANColor(0.25f, 0.5f, 1.0f), GMANColor(0.5f, 1.0f, 0.0f));
  check(identical(second.colour, GMANColor(0.625f, 0.625f, 0.375f)),
        "a layer behind adds its Ci through the transmission left: " + describe(second.colour));
  check(identical(second.transmission, GMANColor(0.25f, 0.0f, 0.25f)),
        "a layer behind multiplies the transmission left by 1 - Oi: " + describe(second.transmission));
  check(identical(first.colour, GMANColor(0.5f, 0.25f, 0.125f)) &&
            identical(first.transmission, GMANColor(0.5f, 0.75f, 0.25f)),
        "composeBehind leaves the composite it was given unchanged");
  const auto opaque = gman::composeBehind(fresh, GMANColor(0.5f, 0.25f, 0.125f), GMANColor(1.0f));
  const auto hidden = gman::composeBehind(opaque, GMANColor(1.0f), GMANColor(1.0f));
  check(identical(opaque.transmission, GMANColor(0.0f)) && identical(hidden.colour, opaque.colour),
        "an opaque layer leaves no transmission, so a layer behind it adds nothing");
}

} // namespace

int main() {
  testComposeBehindClampsOpacity();
  testChannelwiseProduct();
  testChannelwiseDifference();
  testPartlyOpaque();
  testClampCoverage();
  testTransmissionNegligible();
  testComposeBehindStacksLayers();
  return checkSummary("the composite step and the colour operators hold");
}
