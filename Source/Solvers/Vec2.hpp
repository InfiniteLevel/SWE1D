#pragma once
#include <vector>

/**
 * Vec2 stores two elements of the same type. In essence, a pair where both elements have to be of the same type.
 */
template <class RT>
using Vec2 = std::pair<RT, RT>;

template <class RT>
/**
 * @brief vector subtraction: l - r
 * 
 * @param l the left vector (minuend)
 * @param r the right vector (subtrahend)
 * @return Vec2<RT> the resulting vector
 */
Vec2<RT> operator-(const Vec2<RT> l, const Vec2<RT> r) {
  return Vec2<RT>{l.first - r.first, l.second - r.second};
}

template <class RT>
Vec2<RT> operator+(const Vec2<RT> l, const Vec2<RT> r) {
  return Vec2<RT>{l.first + r.first, l.second + r.second};
}

template <class RT>
Vec2<RT> operator*(const Vec2<RT> vec, const RT scalar) {
  return Vec2<RT>{scalar * vec.first, scalar * vec.second};
}

template <class RT>
Vec2<RT> operator*(const RT scalar, const Vec2<RT> vec) {
  return Vec2<RT>{scalar * vec.first, scalar * vec.second};
}