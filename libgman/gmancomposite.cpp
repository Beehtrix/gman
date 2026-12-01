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

#include <cmath>

#include "gmancolor.h"
#include "gmancomposite.h"
#include "gmanmath.h"
#include "ri.h"

namespace {

// A transmission below this in every channel is invisible in an 8-bit
// image.
constexpr RtFloat kTransmissionCutoff = (RtFloat)(1.0 / 255.0);

GMANColor coverageOf(GMANColor const& opacity) {
  auto const channel = [](GMANColor::ColorSampleType v) {
    if (std::isfinite(v)) {
      return v;
    }
    return GMANMax<GMANColor::ColorSampleType>(GMANMin<GMANColor::ColorSampleType>(v, 1.0), 0.0);
  };
  return GMANColor(channel(opacity.getRed()), channel(opacity.getGreen()), channel(opacity.getBlue()));
}

} // namespace

namespace gman {

GMANColor multiplyChannels(GMANColor const& a, GMANColor const& b) {
  return GMANColor(a.getRed() * b.getRed(), a.getGreen() * b.getGreen(), a.getBlue() * b.getBlue());
}

GMANColor oneMinus(GMANColor const& c) { return GMANColor(1.0f - c.getRed(), 1.0f - c.getGreen(), 1.0f - c.getBlue()); }

bool transmissionNegligible(GMANColor const& transmission) {
  return transmission.getRed() < kTransmissionCutoff && transmission.getGreen() < kTransmissionCutoff &&
         transmission.getBlue() < kTransmissionCutoff;
}

Composite composeBehind(Composite const& running, GMANColor const& Ci, GMANColor const& Oi) {
  auto result = running;
  result.colour += multiplyChannels(running.transmission, Ci);
  result.transmission = multiplyChannels(running.transmission, oneMinus(coverageOf(Oi)));
  return result;
}

} // namespace gman
