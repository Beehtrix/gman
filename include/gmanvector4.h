/* SPDX-License-Identifier: LGPL-2.1-or-later */

/* This is part of GMAN, a RenderMan-compatible renderer.
 *
 * Copyright (c) 2001, 2000, 1999 by John Cairns
 *
 * Author: John Cairns <john@2ad.com>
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

#pragma once

#include <array>
#include <cmath>
#include <type_traits>

#include "gman/export.h"
#include "gmanhpoint.h"
#include "gmanmatrix4.h"
#include "gmanpoint.h"
#include "gmanreal.h"
#include "gmanvector.h"
#include "ri.h"

/* forward declaration of the viewing system */
class GMANViewingSystem;

namespace gman {

/// A four-component vector over the real scalar T; GMANVector4 names the instance for the RenderMan scalar. A pointer
/// to any arithmetic type builds a Vector4, and a 4x4 array of any arithmetic type projects a point or a vector into
/// one.
///
/// A Vector4 is a value: built while the scene is built and frozen at RiWorldEnd, so threads share it without locks.
/// withX, withY, withZ and withW return a Vector4 with one component replaced.

template <typename T> class GMAN_EXPORT Vector4 : public Vector<T> {
private:
  T w; // the w-axis coord

  // cross product disabled for now

  // compute the cross product of this vector with another
  Vector4 cross(Vector<T> const& /*vec*/) { return *this; };

public:
  Vector4(); // default constructor

  Vector4(T xval, T yval, T zval, T wval) : Vector<T>(xval, yval, zval), w(wval) {};

  template <typename U>
    requires std::is_arithmetic_v<U>
  explicit Vector4(U const* pts) : Vector<T>(pts), w(static_cast<T>(pts[3])) {}

  Vector4(HPoint<T> const& p) : Vector<T>(p), w(p.getW()) {}

  template <typename U> explicit Vector4(Vector4<U> const& v) : Vector<T>(v), w(static_cast<T>(v.getW())) {}

  ~Vector4(); // default destructor

  /* Same as Vector: the destructor above deprecates the implicit copy
   * constructor, which gcc rejects under -Werror=deprecated-copy. Copy
   * assignment is user-provided below. */
  Vector4(Vector4 const&) = default;

  // get and set w
  T getW() const { return w; };
  void setW(T wval) { w = wval; };

  Vector4 withX(T xval) const { return Vector4(xval, this->y, this->z, w); }
  Vector4 withY(T yval) const { return Vector4(this->x, yval, this->z, w); }
  Vector4 withZ(T zval) const { return Vector4(this->x, this->y, zval, w); }
  Vector4 withW(T wval) const { return Vector4(this->x, this->y, this->z, wval); }

  /* The Euclidean length over four components, within 4 ulps for a finite
   * vector at any scale: zero only for the zero vector and infinite only when
   * the true length exceeds the largest finite value. A vector with a
   * non-finite component has the root of its squared sum: infinity for an
   * infinite component and NaN when any component is NaN. */
  T magnitude() {
    const auto squaredSum = this->x * this->x + this->y * this->y + this->z * this->z + w * w;
    if (std::isnormal(squaredSum)) {
      return std::sqrt(squaredSum);
    }
    return Vector<T>::scaledLength(std::array<T, 4>{this->x, this->y, this->z, w}, squaredSum);
  }

  // mul/assign vector
  //
  // Vector(*this) *= Vector(v) would build a temporary Vector
  // slice, mutate that, and discard it, so x,y,z of *this would stay
  // unchanged and only w would change. Assign the components directly
  // instead.
  Vector4& operator*=(Vector4 const& v) {
    this->setX(this->getX() * v.getX());
    this->setY(this->getY() * v.getY());
    this->setZ(this->getZ() * v.getZ());
    w *= v.w;

    return *this;
  }

  // multiply vector by scaler
  Vector4& operator*=(T s) {
    this->setX(this->getX() * s);
    this->setY(this->getY() * s);
    this->setZ(this->getZ() * s);
    w *= s;
    return *this;
  }

  // add this vector and another
  Vector4 operator+(Vector4 const& v) const {
    Vector4 res(this->x + v.x, this->y + v.y, this->z + v.z, w + v.w);

    return res;
  };

  // sub this vector and another
  Vector4 operator-(Vector4 const& v) const {
    Vector4 res(this->x - v.x, this->y - v.y, this->z - v.z, w - v.w);

    return res;
  };

  // turn off some methods
  // assign a scaler to each vector value
  Vector4& operator=(T s) {
    this->setX(s);
    this->setY(s);
    this->setZ(s);
    w = s;
    return *this;
  };

  Vector4& operator=(Vector<T> const& v) {
    this->setX(v.getX());
    this->setY(v.getY());
    this->setZ(v.getZ());
    w = 1.0;
    return *this;
  }

  Vector4& operator=(Vector4 const& v) {
    this->setX(v.getX());
    this->setY(v.getY());
    this->setZ(v.getZ());
    w = v.w;
    return *this;
  }

  // subtract/assign vector
  Vector4& operator-=(Vector4 const& v) {
    this->setX(this->getX() - v.getX());
    this->setY(this->getY() - v.getY());
    this->setZ(this->getZ() - v.getZ());
    w -= v.w;
    return *this;
  }

  // divide vector by scaler
  Vector4& operator/=(T s) {
    this->setX(this->getX() / s);
    this->setY(this->getY() / s);
    this->setZ(this->getZ() / s);
    w /= s;
    return *this;
  }
  // multiply by a scaler
  Vector4 operator*(const T s) const { return Vector4(this->x * s, this->y * s, this->z * s, w * s); }

  // divide by a scaler
  Vector4 operator/(const T s) const { return Vector4(this->x / s, this->y / s, this->z / s, w / s); }

  Vector4& operator*=(Matrix4<T> const& m);

  /// The row-vector product (x, y, z, w) * m over all four components.
  Vector4 operator*(Matrix4<T> const& m) const;

  operator HPoint<T>() {
    HPoint<T> res(this->getX(), this->getY(), this->getZ(), getW());

    return res;
  }

  /* Scales this to unit length and returns it. The zero vector and a vector
   * with a non-finite component stay as they are, so no NaN forms. Every other
   * vector becomes a unit vector, however short or long, a length that
   * overflows included. */
  Vector4& normalize() {
    const auto length = magnitude();
    if (std::isnormal(length)) {
      *this /= length;
      return *this;
    }
    const auto peak = Vector<T>::finitePeak(std::array<T, 4>{this->x, this->y, this->z, w});
    if (!(peak > 0)) {
      return *this;
    }
    *this /= peak;
    *this /= magnitude();
    return *this;
  }

  // compute the dot product of this vector with another
  T dot(Vector4 const& vec) {
    const auto sDot = Vector<T>(*this).dot(Vector<T>(vec));
    return sDot + w * vec.w;
  }

  // premultiply point by projective matrix
  template <typename U>
    requires std::is_arithmetic_v<U>
  void projTransform(Point<T> const& p, U const (&ptm)[4][4]) {
    Vector<T> v(p);

    projTransform(v, ptm);
  }

  // premultiply vector by projective matrix
  template <typename U>
    requires std::is_arithmetic_v<U>
  void projTransform(Vector<T> const& p, U const (&ptm)[4][4]) {
    this->x = static_cast<T>(ptm[0][0] * p.getX() + ptm[0][1] * p.getY() + ptm[0][2] * p.getZ() + ptm[0][3]);

    this->y = static_cast<T>(ptm[1][0] * p.getX() + ptm[1][1] * p.getY() + ptm[1][2] * p.getZ() + ptm[1][3]);

    this->z = static_cast<T>(ptm[2][0] * p.getX() + ptm[2][1] * p.getY() + ptm[2][2] * p.getZ() + ptm[2][3]);

    w = static_cast<T>(ptm[3][0] * p.getX() + ptm[3][1] * p.getY() + ptm[3][2] * p.getZ() + ptm[3][3]);
  }

  // perform perspective division on point
  void perspective(Point<T>& p) {
    p.setX(this->x / w);
    p.setY(this->y / w);
    p.setZ(this->z / w);
  }

  // perform perspective division on vector
  void perspective(Vector<T>& v) const {
    v.setX(this->x / w);
    v.setY(this->y / w);
    v.setZ(this->z / w);
  }
};

} // namespace gman

using GMANVector4 = gman::Vector4<RtFloat>;

extern template class gman::Vector4<RtFloat>;
extern template class gman::Vector4<gman::PartnerReal>;
