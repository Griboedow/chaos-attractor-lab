// Strict interval trapping in three dimensions. See docs/projection-closures.md.
// Compile with -std=c++20 -ffp-contract=off -fno-fast-math and binary64 arithmetic.
#include <cfenv>
#include <cfloat>
#include <limits>
#if defined(__FAST_MATH__) || defined(NDEBUG)
#error "Use strict arithmetic and enable assertions."
#endif
static_assert(FLT_EVAL_METHOD == 0 && std::numeric_limits<double>::is_iec559 && sizeof(double) == 8 &&
              DBL_MANT_DIG == 53);
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <deque>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
struct I {
  double l, h;
  I() : l(0), h(0) {}
  I(double x) : l(x), h(x) {}
  I(double l, double h) : l(l), h(h) {}
};
double up(double x) {
  if (x == 0)
    return 0x1p-1074;
  return bit_cast<double>(bit_cast<uint64_t>(x) + (x > 0 ? 1 : -1));
}
double down(double x) { return -up(-x); }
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
I sq(I x) {
  return {x.l <= 0 && x.h >= 0 ? 0 : down(min(x.l * x.l, x.h * x.h)), up(max(x.l * x.l, x.h * x.h))};
}
I root(I x) { return {down(sqrt(max(0., x.l))), up(sqrt(x.h))}; }
I cut(I x, I y) { return {max(x.l, y.l), min(x.h, y.h)}; }
I unit(I x, I d2) {
  // x/sqrt(x^2+d2) increases with x and moves toward zero with d2.
  auto f = [](double t, double d) {
    if (t == 0)
      return I(0);
    auto r = root(sq(t) + d);
    if (r.l <= 0)
      return I(-1., 1.);
    return t / r;
  };
  return I(f(x.l, max(0., x.l >= 0 ? d2.h : d2.l)).l, f(x.h, max(0., x.h >= 0 ? d2.l : d2.h)).h);
}
// Taylor at t/512, with a relative pad applied in weight() after squaring.
double ex(double t) {
  assert(t >= -40 && t <= 8);
  double u = t / 512.;
  double p = 1 + u / 11;
  for (int k = 10; k >= 1; k--)
    p = 1 + u * p / k;
  for (int i = 0; i < 9; i++)
    p *= p;
  return p;
}
I weight(double a, double b) {
  if (b < -40)
    return {0, 5e-18};
  return {a < -40 ? 0 : ex(a) * (1 - 1.e-10), ex(b) * (1 + 1.e-10)};
}
using V = array<double, 3>;
using Box = array<I, 3>;
constexpr int ns = 4;
int kind;
double relax, inv, rho;
V site[ns], start;
int ordered[3][ns];
#define FOR for (int j = 0; j < 3; j++)
I gammaCoeff;
// Ratios to one fixed reference site throughout each input box.
bool posterior(const Box &x, Box &m) {
  double h[ns], mx = -1e100;
  int k = 0;
  for (int i = 0; i < ns; i++) {
    double s = 0.;
    FOR s += site[i][j] * (x[j].l + x[j].h - site[i][j]);
    h[i] = inv * s;
    if (h[i] > mx) {
      mx = h[i];
      k = i;
    }
  }
  double a[ns], b[ns];
  double sa = 0, sb = 0;
  for (int i = 0; i < ns; i++) {
    I v = 1;
    if (i != k) {
      double d = 0;
      FOR d += abs(site[i][j] - site[k][j]) * (x[j].h - x[j].l);
      d = d * inv + 1e-8;
      if (h[i] - mx + d > 8)
        return false;
      v = weight(h[i] - mx - d, h[i] - mx + d);
    }
    a[i] = v.l;
    b[i] = v.h;
    sa += v.l;
    sb += v.h;
  }
  if (kind == 3) {
    I pp = (I(a[0], b[0]) + I(a[1], b[1])) / I(sa - 1e-8, sb + 1e-8);
    I yz = x[1] + x[2];
    I t = I(1.6) * I(1.6) / I(0.1);
    gammaCoeff = pp * t * I((I(1) / (1 + I(16.01) * max(abs(yz.l), abs(yz.h)))).l, 1.);
  }
  FOR {
    // Coordinate extrema occur at prefixes of the sorted sites.
    double u = 0, v = 0;
    for (int i = 0; i < ns; i++) {
      u += a[i] * site[i][j];
      v += a[i] * site[i][j];
    }
    double l = u / sa, h = v / sa, da = sa, db = sa;
    for (int t = 0; t < ns; t++) {
      int i = ordered[j][t];
      double d = b[i] - a[i], f = d * site[i][j];
      u += f;
      da += d;
      int e = ordered[j][ns - 1 - t];
      double g = b[e] - a[e];
      v += g * site[e][j];
      db += g;
      l = min(l, u / da);
      h = max(h, v / db);
    }
    m[j] = {l - 1e-9, h + 1e-9};
  }
  return true;
}
double Lmin = 1.e6;
// Exact second-circle coordinates. The first direction is the Cartesian x axis.
Box circle_chart(Box point) {
  I co = site[1][1] + I(-1e-14, 1e-14), si = site[1][2] + I(-1e-14, 1e-14);
  I u = point[0] - site[0][0], v = point[1] - site[0][1], w = point[2] - site[0][2];
  return {u, v * co + w * si, w * co - v * si};
}
bool circles(const Box &x, Box &y, double &rmin) {
  I C = site[1][1] + I(-1e-14, 1e-14), S = site[1][2] + I(-1e-14, 1e-14);
  double X = site[0][0], Y = site[0][1], Z = site[0][2], R = site[1][0], B = relax;
  I u = x[0], w = x[1], h = x[2], d = root(sq(u) + sq(w));
  if (d.l <= 0)
    return false;
  I a = unit(u, sq(w)), b = unit(w, sq(u));
  I f = 2 * R - d;
  I U = X + cut(a * f, 2 * R * a - u);
  I W = Y + C * cut(b * f, 2 * R * b - w) + S * h;
  I e = root(sq(U) + sq(W));
  if (e.l <= 0)
    return false;
  rmin = min(d.l, e.l);
  I A = unit(U, sq(W)) - X;
  I D = unit(W, sq(U)) - Y;
  I M = B * d + (1 - 2 * I(B)) * R;
  y[0] = cut(a * M, B * u + (1 - 2 * I(B)) * R * a) + B * A;
  y[1] = cut(b * M, B * w + (1 - 2 * I(B)) * R * b) + B * (C * D - S * Z);
  y[2] = B * (h - S * D - C * Z);
  return true;
}

bool image(const Box &x, Box &y, double &rmin) {
  if (kind == 4)
    return circles(x, y, rmin);
  Box m;
  rmin = 1e5;
  if (!posterior(x, m))
    return false;
  Box v, p;
  FOR v[j] = 2 * m[j] - x[j];
  I xy = sq(v[0]) + sq(v[1]), z2 = kind == 3 ? sq(v[2]) : I(0), r = root(xy + z2);
  if (r.l <= 0)
    return false;
  rmin = min(rmin, r.l);
  if (kind == 3) {
    double ll = 1e6;
    for (double w : {r.l, r.h})
      for (double g : {gammaCoeff.l, gammaCoeff.h}) {
        I a = I(relax) / w;
        I L = relax - a + (1 - 2 * I(relax) + 2 * a) * g;
        ll = min(ll, L.l);
      }
    Lmin = min(ll, Lmin);
  }
  I factor = 1;
  if (kind == 5) {
    auto w = root(sq(r - 1) + sq(v[2]));
    if (w.l <= 0)
      return false;
    factor = 1 + rho * unit(r - 1, sq(v[2]));
    rmin = min(rmin, w.l);
    p[2] = rho * unit(v[2], sq(r - 1));
  } else if (kind == 3)
    p[2] = unit(v[2], xy);
  p[0] = factor * unit(v[0], sq(v[1]) + z2);
  p[1] = factor * unit(v[1], sq(v[0]) + z2);
  I c = 0.5 - relax + relax * factor / r;
  // Intersect the direct enclosure with a regrouping in terms of v.
  FOR {
    y[j] = relax * x[j] + relax * p[j] + (1 - 2 * I(relax)) * m[j];
    if (j < 2 || kind == 3)
      y[j] = cut(y[j], 0.5 * x[j] + v[j] * c);
    if (kind == 5 && j == 2)
      y[j] =
          cut(y[j], 0.5 * x[j] + v[j] * (0.5 - relax + I(relax) * rho / root(sq(r - 1) + sq(v[2]))));
  }
  return true;
}
struct Tile {
  uint64_t w[64]{};
};
Tile *block[128 * 128 * 128];
int stride, depth;
int scale[3];
double h[3];
array<int, 3> offset;
deque<uint64_t> todo;
uint64_t ncell = 0, neval = 0, nleaf = 0;
double rmin = 1e10;
bool cell(int i, int j, int k, bool add) {
  if (((i | j | k) & ~2047) != 0) {
    cerr << "out " << i << " " << j << " " << k << "\n";
    exit(2);
  }
  auto &b = block[(i / 16) * 16384 + (j / 16) * 128 + k / 16];
  int t = ((i % 16) * 256 + (j % 16) * 16 + k % 16);
  uint64_t mask = 1ULL << (t % 64);
  if (b && (b->w[t / 64] & mask))
    return true;
  if (!add)
    return false;
  if (!b)
    b = new Tile;
  b->w[t / 64] |= mask;
  todo.push_back(((uint64_t)i * 2048 + j) * 2048 + k);
  ncell++;
  return true;
}
struct C {
  int lo[3], hi[3];
};
C rangebox(Box b) {
  C r;
  FOR {
    assert(isfinite(b[j].l) && isfinite(b[j].h) && b[j].l <= b[j].h && abs(b[j].h) < 20 &&
           abs(b[j].l) < 20);
    r.lo[j] = int(floor((b[j].l - 1e-10) * scale[j])) - offset[j];
    r.hi[j] = int(floor((b[j].h + 1e-10) * scale[j])) - offset[j];
  }
  return r;
}
bool visit(C w, bool add) {
  for (int i = w.lo[0]; i <= w.hi[0]; i++)
    for (int j = w.lo[1]; j <= w.hi[1]; j++)
      for (int k = w.lo[2]; k <= w.hi[2]; k++)
        if (!cell(i, j, k, add))
          return false;
  return true;
}
// If the current enclosure fits, stop. Otherwise refine or insert every missing tile.
void expand(Box x, int d) {
  double rr;
  Box y;
  neval++;
  if (image(x, y, rr)) {
    C r = rangebox(y);
    if (visit(r, d <= 0)) {
      nleaf++;
      rmin = min(rmin, rr);
      return;
    }
  } else if (d <= -6) {
    cerr << "bad " << ncell << " " << neval << " ";
    FOR cerr << x[j].l << " ";
    cerr << endl;
    exit(1);
  }
  double m[3];
  FOR m[j] = (x[j].l + x[j].h) * .5;
  for (int i = 0; i < 8; i++) {
    Box xx = x;
    FOR if (i >> j & 1) xx[j].l = m[j];
    else xx[j].h = m[j];
    expand(xx, d - 1);
  }
}
struct Strip {
  int a, b, c, d;
};
const Strip R{-10, 23, -9, 8}, T{-120, -71, -4, 9};
uint64_t tests = 0;
Box chart(I u, I v) {
  I x = (u + v) / 1000, y = (v - 7 * u / 10) / 1000;
  return {x, y, I(0) - y};
}
void check_strip(const Strip &target, int sign, int side, I u, I v, int d) {
  tests++;
  Box x = chart(u, v), y;
  double rr;
  if (image(x, y, rr)) {
    I U = (y[0] - y[1]) * 10000 / 17, V = (y[1] * 10 + 7 * y[0]) * 1000 / 17;
    if ((!side && V.l > target.c && V.h < target.d) || (sign * side > 0 && U.l > target.b) ||
        (sign * side < 0 && U.h < target.a))
      return;
  }
  if (d == 0)
    throw runtime_error("strip inequality failed");
  if (u.h - u.l > v.h - v.l) {
    double m = (u.h + u.l) * .5;
    check_strip(target, sign, side, I(u.l, m), v, d - 1);
    check_strip(target, sign, side, I(m, u.h), v, d - 1);
  } else {
    double m = (v.h + v.l) * .5;
    check_strip(target, sign, side, u, I(v.l, m), d - 1);
    check_strip(target, sign, side, u, I(m, v.h), d - 1);
  }
}
void prove(Strip s, Strip t, int sign) {
  for (int side : {-1, 0, 1})
    check_strip(t, sign, side, I(side > 0 ? s.b : s.a, side < 0 ? s.a : s.b), I(s.c, s.d), 30);
}
void embed(Strip s, bool add) {
  for (int i = s.a; i < s.b; i++)
    for (int j = s.c; j < s.d; j++) {
      Box xx = chart(I(i, i + 1), I(j, j + 1));
      if (!visit(rangebox(xx), add))
        throw runtime_error("outside trap");
    }
}

double binary64() {
  uint64_t bits;
  if (!(cin >> bits))
    throw runtime_error("truncated binary64 input");
  double v = bit_cast<double>(bits);
  if (!isfinite(v))
    throw runtime_error("nonfinite scalar");
  return v;
}

int main() {
  assert(fegetround() == FE_TONEAREST);
  int nt;
  if (!(cin >> kind >> stride >> nt))
    throw runtime_error("missing grid parameters");
  assert((kind == 3 && stride == 256 && nt == 3) || (kind == 5 && stride == 128 && nt == 5) ||
         (kind == 4 && stride == 256 && nt == 4));
  FOR {
    scale[j] = (kind == 4 && j == 2) ? 128 : stride;
    h[j] = 1. / scale[j];
  }
  depth = 2;
  relax = binary64();
  inv = binary64();
  rho = binary64();
  FOR start[j] = binary64();
  for (int i = 0; i < ns; i++)
    FOR {
      site[i][j] = binary64();
      assert(abs(site[i][j]) <= 2);
    }
  if (kind == 3) {
    assert(inv == 0.1 && rho == 0.);
    inv = 1 / inv;
  }
  assert(inv > 0 && inv <= 10 && relax > .5 && relax < 1 && rho >= 0 && rho < 1);
  FOR {
    for (int i = 0; i < ns; i++)
      ordered[j][i] = i;
    sort(ordered[j], ordered[j] + ns, [j](int a, int b) { return site[a][j] < site[b][j]; });
  }
  FOR offset[j] = -1024;
  if (kind == 4) {
    offset[1] += 128;
    offset[2] -= 627;
  }
  Box x;
  FOR x[j] = start[j];
  if (kind == 4)
    x = circle_chart(x);
  visit(rangebox(x), true);
  if (kind == 3) {
    prove({-8, 5, -9, 8}, R, -1);
    prove({14, 21, -9, 8}, T, -1);
    prove(T, R, 1);
    assert(tests > 0);
    Lmin = 1e6;
    embed(R, true);
    embed(T, true);
  }
  uint64_t processed = 0;
  while (!todo.empty()) {
    auto t = todo.front();
    todo.pop_front();
    int k = t % 2048, j = t / 2048 % 2048, i = t / (2048 * 2048);
    int L[3] = {i, j, k};
    FOR { x[j] = I((L[j] + offset[j]) * h[j], (L[j] + offset[j] + 1) * h[j]); }
    expand(x, depth);

    processed++;
    if (ncell > 15000000)
      throw runtime_error("grid budget exceeded");
  }
  assert(processed == ncell && 8 * nleaf == 7 * neval + ncell);
  for (int i = 0; i < nt; i++) {
    Box p;
    FOR p[j] = binary64();
    // In Cases 1483 and 516308 also retain 1e-5 in every coordinate about every return center.
    if (kind == 5 || kind == 4)
      FOR p[j] = p[j] + I(-1.01e-5, 1.01e-5);
    if (kind == 4)
      p = circle_chart(p);
    if (!visit(rangebox(p), false))
      throw runtime_error("periodic enclosure outside trap");
  }
  if (kind == 3)
    assert(Lmin > .4 && rmin > .36);
  else
    assert(rmin > (kind == 4 ? .016 : .06));
  cout << ncell << " " << neval << " " << nleaf << " " << tests << " " << nt << endl;
}
