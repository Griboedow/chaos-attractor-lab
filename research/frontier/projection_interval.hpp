// Directed binary64 intervals for the posterior circle and torus return proofs.
// Use strict C++20 with -ffp-contract=off -fno-fast-math.
#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>
#if defined(__FAST_MATH__) || defined(NDEBUG)
#error "Use strict arithmetic and enable assertions."
#endif
static_assert(FLT_EVAL_METHOD == 0 && std::numeric_limits<double>::is_iec559 && sizeof(double) == 8 &&
              DBL_MANT_DIG == 53);
using namespace std;

double up(double x) {
  assert(isfinite(x));
  if (x == 0)
    return 0x1p-1074;
  return bit_cast<double>(bit_cast<uint64_t>(x) + (x > 0 ? 1 : -1));
}
double down(double x) { return -up(-x); }
struct I {
  double l, h;
  I() : l(0), h(0) {}
  I(double x) : l(x), h(x) {}
  I(double a, double b) : l(a), h(b) {}
  double mag() const { return max(abs(l), abs(h)); }
  double mid() const { return (l + h) * .5; }
  double rad() const { return up(max(h - mid(), mid() - l)); }
};
I operator+(I x, I y) { return {down(x.l + y.l), up(x.h + y.h)}; }
I operator-(I x, I y) { return {down(x.l - y.h), up(x.h - y.l)}; }
I operator*(I x, I y) {
  double a = x.l * y.l, b = x.h * y.l, c = x.l * y.h, d = x.h * y.h;
  return {down(min(min(a, b), min(c, d))), up(max(max(a, b), max(c, d)))};
}
I operator/(I x, I y) {
  assert(y.l > 0);
  return {down(x.l / (x.l > 0 ? y.h : y.l)), up(x.h / (x.h > 0 ? y.l : y.h))};
}
I root(I x) {
  assert(x.l > 0);
  return {down(sqrt(x.l)), up(sqrt(x.h))};
}
I square(I x) { return x * x; }
I ex(I t) {
  assert(t.l >= -40 && t.h <= 8);
  I u = t / 512;
  I p = 1 + u / 11;
  for (int k = 10; k >= 1; k--)
    p = 1 + u * p / k;
  p = p + I(-0x1p-70, 0x1p-70);
  for (int i = 0; i < 9; i++)
    p = square(p);
  return p;
}

struct Vec {
  I x, y, z;
  Vec operator+(Vec q) const { return {x + q.x, y + q.y, z + q.z}; }
  Vec operator-(Vec q) const { return {x - q.x, y - q.y, z - q.z}; }
  Vec operator*(I a) const { return {x * a, y * a, z * a}; }
  I operator*(Vec q) const { return x * q.x + y * q.y + z * q.z; }
  Vec mid() const { return {x.mid(), y.mid(), z.mid()}; }
  Vec rad() const { return {x.rad(), y.rad(), z.rad()}; }
  Vec pos() const { return {x.mag(), y.mag(), z.mag()}; }
  Vec error() const { return {I(-x.mag(), x.mag()), I(-y.mag(), y.mag()), I(-z.mag(), z.mag())}; }
  double maximum() const { return max(x.mag(), max(y.mag(), z.mag())); }
};
Vec cross(Vec a, Vec b) {
  return {a.y * b.z - b.y * a.z, a.z * b.x - b.z * a.x, a.x * b.y - b.x * a.y};
}
I read_number() {
  uint64_t bits;
  assert(cin >> bits);
  double x = bit_cast<double>(bits);
  assert(isfinite(x));
  return x;
}
Vec read_point() { return {read_number(), read_number(), read_number()}; }
