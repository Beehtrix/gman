/* SPDX-License-Identifier: LGPL-2.1-or-later */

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
#include <cstddef>
#include <limits>
#include <utility>

namespace gman::lu {

template <typename T, std::size_t N> bool allFinite(T const (&m)[N][N]) {
  for (std::size_t i = 0; i < N; ++i) {
    for (std::size_t j = 0; j < N; ++j) {
      if (!std::isfinite(m[i][j])) {
        return false;
      }
    }
  }
  return true;
}

template <typename T, std::size_t N> struct Factors {
  T lu[N][N];
  std::array<std::size_t, N> row;
  T sign;
  bool singular;
};

template <typename T, std::size_t N> Factors<T, N> factor(T const (&m)[N][N]) {
  Factors<T, N> f;
  f.sign = 1;
  f.singular = false;
  for (std::size_t i = 0; i < N; ++i) {
    f.row[i] = i;
    for (std::size_t j = 0; j < N; ++j) {
      f.lu[i][j] = m[i][j];
    }
  }
  for (std::size_t k = 0; k < N; ++k) {
    auto pivotRow = k;
    auto largest = std::abs(f.lu[k][k]);
    for (std::size_t i = k + 1; i < N; ++i) {
      const auto candidate = std::abs(f.lu[i][k]);
      if (candidate > largest) {
        largest = candidate;
        pivotRow = i;
      }
    }
    if (largest == 0) {
      f.singular = true;
      return f;
    }
    if (pivotRow != k) {
      for (std::size_t j = 0; j < N; ++j) {
        std::swap(f.lu[k][j], f.lu[pivotRow][j]);
      }
      std::swap(f.row[k], f.row[pivotRow]);
      f.sign = -f.sign;
    }
    for (std::size_t i = k + 1; i < N; ++i) {
      const auto multiplier = f.lu[i][k] / f.lu[k][k];
      f.lu[i][k] = multiplier;
      for (std::size_t j = k + 1; j < N; ++j) {
        f.lu[i][j] -= multiplier * f.lu[k][j];
      }
    }
  }
  return f;
}

template <typename T, std::size_t N> bool anyNaN(T const (&m)[N][N]) {
  for (std::size_t i = 0; i < N; ++i) {
    for (std::size_t j = 0; j < N; ++j) {
      if (std::isnan(m[i][j])) {
        return true;
      }
    }
  }
  return false;
}

template <typename T, std::size_t N> T pivotProduct(Factors<T, N> const& f) {
  auto d = f.sign;
  for (std::size_t k = 0; k < N; ++k) {
    d *= f.lu[k][k];
  }
  return d;
}

template <typename T, std::size_t N> T determinantWithNonFiniteEntry(T const (&m)[N][N]) {
  constexpr T nan = std::numeric_limits<T>::quiet_NaN();
  if (anyNaN(m)) {
    return nan;
  }
  const auto f = factor(m);
  if (f.singular) {
    return nan;
  }
  const auto d = pivotProduct(f);
  return std::isfinite(d) ? nan : d;
}

template <typename T, std::size_t N> T determinant(T const (&m)[N][N]) {
  if (!allFinite(m)) {
    return determinantWithNonFiniteEntry(m);
  }
  const auto f = factor(m);
  if (f.singular) {
    return 0;
  }
  return pivotProduct(f);
}

template <typename T, std::size_t N> bool invert(T const (&m)[N][N], T (&inverse)[N][N]) {
  if (!allFinite(m)) {
    return false;
  }
  const auto f = factor(m);
  if (f.singular) {
    return false;
  }
  T solved[N][N];
  for (std::size_t c = 0; c < N; ++c) {
    T x[N] = {};
    for (std::size_t i = 0; i < N; ++i) {
      auto sum = f.row[i] == c ? T(1) : T(0);
      for (std::size_t j = 0; j < i; ++j) {
        sum -= f.lu[i][j] * x[j];
      }
      x[i] = sum;
    }
    for (std::size_t i = N; i-- > 0;) {
      auto sum = x[i];
      for (std::size_t j = i + 1; j < N; ++j) {
        sum -= f.lu[i][j] * x[j];
      }
      x[i] = sum / f.lu[i][i];
      if (!std::isfinite(x[i])) {
        return false;
      }
    }
    for (std::size_t i = 0; i < N; ++i) {
      solved[i][c] = x[i];
    }
  }
  for (std::size_t i = 0; i < N; ++i) {
    for (std::size_t j = 0; j < N; ++j) {
      inverse[i][j] = solved[i][j];
    }
  }
  return true;
}

} // namespace gman::lu
