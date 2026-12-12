#include <unordered_set>
// Posterior torus Cases 301027 and 370279. See docs/frontier-projection-scroll.md.
#include "projection_interval.hpp"

#ifdef RIBBED_FANS
constexpr bool fan = true;
#else
constexpr bool fan = false;
#endif
constexpr int num_sites = fan ? 4 : 8;
I relax, inv, rho;
Vec sites[num_sites], dif[num_sites];
I offs[num_sites];
void load() {
  relax = read_number();
  inv = read_number();
  rho = read_number();
  for (int i = 0; i < num_sites; i++) {
    sites[i] = read_point();
    dif[i] = (sites[i] - sites[0]) * (2 * inv);
    offs[i] = .5 * (dif[i] * (sites[0] + sites[i]));
  }
}

constexpr int steps = 8;
constexpr int stride = 1024;
constexpr double h = 1. / stride, pad = 0x1p-38;
uint64_t neval = 0;
struct Set {
  Vec c, d[3 * steps + 3];
  int n = 3;
  double minr = 2., mine = 2., radius = 0;
  Set(Vec x, double h) : c(x) {
    d[0] = {h, 0, 0};
    d[1] = {0, h, 0};
    d[2] = {0, 0, h};
  }
  Vec size() const {
    Vec r{};
    for (int i = 0; i < n; i++)
      r = r + d[i].pos();
    return r;
  }
  Vec box() const { return c + size().error(); }
  bool step() {
    neval++;
    I w[num_sites];
    Vec m{};
    I den = 0;
    for (int i = 0; i < num_sites; i++) {
      w[i] = ex(c * dif[i] - offs[i]);
      den = den + w[i];
      m = m + sites[i] * w[i];
    }
    m = m * (1 / den);
    Vec v = m * 2 - c;
    I r = root(square(v.x) + square(v.y)), ell = root(square(r - 1) + square(v.z));
    radius = r.mid();
    if (r.l < .00002 || ell.l < .05)
      return false;
    Vec N = Vec{v.x, v.y, 0} * (1 / r), T = {0 - N.y, N.x, 0};
    I qx = (r - 1) / ell, qz = v.z / ell, L = 1 + rho * qx;
    Vec a[num_sites];
    I R[num_sites];
    Vec D = size();
    if (D.maximum() > .05)
      return false;
    for (int i = 0; i < num_sites; i++) {
      w[i] = w[i] / den;
      a[i] = sites[i] - m;
      I s = 2 * inv * (a[i].pos() * D);
      if (s.h > 1.8)
        return false;
      R[i] = I(0, (w[i] * square(s) * .5 / (1 - s / 3)).h);
    }
    I A = 0, B = 0, A1 = 0, B1 = 0;
    Vec H{};
    I alpha = 1 - 2 * relax;
    for (int j = 0; j < n; j++) {
      Vec x = d[j], h{};
      for (int i = 0; i < num_sites; i++)
        h = h + a[i] * (w[i] * (x * a[i]));
      h = h * (2 * inv);
      H = H + h.pos();
      Vec f = h * 2 - x;
      I b = (f * T) / r, an = f * N, be = (qx * f.z - qz * an) / ell;
      A = A + (an / r).mag();
      B = B + b.mag();
      A1 = A1 + ((qx * an + qz * f.z) / ell).mag();
      B1 = B1 + be.mag();
      d[j] = x * relax + h * alpha + T * (b * relax * L) +
             Vec{0 - N.x * qz, 0 - N.y * qz, qx} * (be * rho * relax);
    }
    Vec e{};
    for (int i = 0; i < num_sites; i++)
      e = e + (a[i] + H.error()) * R[i];
    // Horizontal unit vector and radius.
    I ez = 2 * e.z, en = 2 * (e * N), eb = 2 * (e * T) / r;
    A = A + (en / r).mag();
    B = B + eb.mag();
    if (A.h > .25 || B.h > .25)
      return false;
    minr = min(minr, (r * (1 - A)).l);
    I E = .5 * square(B / (1 - A)), F = B * (A + E) / (1 - A);
    I er = en + I(0, (.5 * r * B * B / (1 - A)).h);
    Vec eN = N * I(-E.h, 0) + T * (eb + I(-F.h, F.h));

    // The second unit vector is evaluated in the meridian plane.
    I es = (ez * qx - er * qz) / ell;
    A1 = A1 + ((qx * er + qz * ez) / ell).mag();
    B1 = B1 + es.mag();
    if (A1.h > .3 || B1.h > .3)
      return false;
    mine = min(mine, (ell * (1 - A1)).l);
    I E1 = .5 * square(B1 / (1 - A1)), F1 = B1 * (A1 + E1) / (1 - A1);
    I ex = I(-E1.h, 0) * qx - (es + I(-F1.h, F1.h)) * qz;
    I eq = I(-E1.h, 0) * qz + (es + I(-F1.h, F1.h)) * qx;
    // Bound the product of the two increments separately.
    Vec dN = N.pos() * E + T.pos() * (B / (1 - A));
    I dQ = qx.mag() * E1 + I(qz.mag()) * B1 / (1 - A1);
    Vec point =
        (N + eN) * L + N * (rho * ex) + Vec{0, 0, rho * (qz + eq)} + (dN * (rho * dQ)).error();
    Vec center = c * relax + (m + e) * alpha + point * relax;
    c = center.mid();
    Vec U = center.rad();
    assert(n + 3 <= 3 * steps + 3);
    d[n++] = {U.x, 0, 0};
    d[n++] = {0, U.y, 0};
    d[n++] = {0, 0, U.z};
    return true;
  }
};

struct Tile {
  uint64_t w[64]{};
};
Tile *block[128 * 128 * 128];
constexpr array<int, 3> offset =
    fan ? array<int, 3>{0, -410, -410} : array<int, 3>{-1515, -1126, -1126};
vector<uint64_t> todo;
uint64_t nleaf = 0;
double rmin = 1e10, emin = 1e10;
map<int, int> returns;
bool cell(int i, int j, int k, bool add) {
  assert(((i | j | k) & ~2047) == 0);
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
  return true;
}

int index(double x) {
  assert(-2 < x && x < 2);
  return int(floor(x * stride));
}
bool visit(const Set &z, bool add) {
  Vec box = z.box() + Vec{pad, pad, pad}.error();
  int i0 = index(box.x.l), j0 = index(box.y.l), k0 = index(box.z.l);
  int i1 = index(box.x.h), j1 = index(box.y.h), k1 = index(box.z.h);
  Vec w[12];
  double d[12];
  int n = 0;
  if (add)
    for (int e = 0; e < 3; e++) {
      Vec x = z.d[e];
      auto axis = [&](Vec s) {
        s = s.mid();
        I r = s.pos() * Vec{.5 * h + pad, .5 * h + pad, .5 * h + pad};
        for (int f = 0; f < z.n; f++)
          r = r + (s * z.d[f]).mag();
        w[n] = s;
        d[n++] = r.h;
      };
      axis(cross(x, z.d[(e + 1) % 3]));
      axis({0, 0 - x.z, x.y});
      axis({0 - x.z, 0, x.x});
      axis({0 - x.y, x.x, 0});
    }
  for (int i = i0; i <= i1; i++)
    for (int j = j0; j <= j1; j++)
      for (int k = k0; k <= k1; k++) {
        if (cell(i - offset[0], j - offset[1], k - offset[2], false))
          continue;
        if (!add)
          return false;
        Vec delta = Vec{(i + .5) * h, (j + .5) * h, (k + .5) * h} - z.c;
        int p = 0;
        while (p < n) {
          I q = delta * w[p];
          if (q.l > d[p] || q.h < -d[p])
            break;
          p++;
        }
        if (p == n)
          cell(i - offset[0], j - offset[1], k - offset[2], true);
      }
  return true;
}

I rad_sq(I x) {
  I q = square(x);
  if (q.l < 0)
    q.l = 0;
  return q;
}
I observable(const Set &z) {
  Vec X = z.box();
  I a = rad_sq(X.x + I(412) / 1000) + rad_sq(X.y + I(97) / 1000);
  return I(max(0., down(sqrt(max(0., a.l)))), up(sqrt(a.h))) - I(518) / 1000;
}

struct Counts {
  int lo[2] = {99, 0}, hi[2] = {-99, 0};
  void update(I y) {
    int a[2] = {99, 99}, b[2] = {-99, -99};
    for (int j = 0; j < 2; j++)
      if (j == 0 ? y.l <= 0 : y.h > 0) {
        for (int k = 0; k < 2; k++)
          if (lo[k] <= hi[k]) {
            int cut = (k == 0 && j == 1) ? 1 : 0;
            a[j] = min(a[j], lo[k] + cut);
            b[j] = max(b[j], hi[k] + cut);
          }
      }
    for (int j = 0; j < 2; j++) {
      lo[j] = a[j];
      hi[j] = b[j];
    }
  }
};
struct Path {
  int length = 0, least = 0, most = 0;
  double gap = 2;
};

Path first(Set &z) {
  if constexpr (fan) {
    auto side = [](const Set &z) { return z.box() * Vec{-54, -22.5, 100} + 44.5; };
    if (side(z).h >= 0 || !z.step() || side(z).l <= 0 || !z.step())
      return {};
    return {2, 0, 0, 2};
  }
  Counts counts;
  I a = observable(z), b;
  assert(a.l > 0);
  double gap = 2;
  for (int i = 1; i < steps; i++) {
    if (!z.step())
      return {};
    I c = observable(z);
    counts.update(c);
    if (i >= 2)
      gap = min(gap, (rad_sq(b) - a * c).l);
    if (i >= 2 && z.radius <= .26) {
      if (c.l <= 0)
        return {};
      Set q = z;
      if (!q.step())
        return {};
      gap = min(gap, (rad_sq(c) - b * observable(q)).l);
      if (gap <= 0)
        return {};
      return {i, counts.lo[1], counts.hi[1], gap};
    }
    if (i > 1)
      a = b;
    b = c;
  }
  return {};
}

// Group adjacent cells in 8-by-8-by-8 blocks for the period tests.
using Edge = array<int, 4>;
constexpr int scale = 8;
int block_id(int i, int j, int k) { return ((i / scale) * 256 + (j / scale)) * 256 + k / scale; }
int source;
double mingap = 2;
unordered_set<uint64_t> graph;
void record(const Set &z, Path path) {
  mingap = min(mingap, path.gap);
  Vec b = z.box() + Vec{pad, pad, pad}.error();
  int i0 = index(b.x.l) - offset[0], j0 = index(b.y.l) - offset[1], k0 = index(b.z.l) - offset[2];
  int i1 = index(b.x.h) - offset[0], j1 = index(b.y.h) - offset[1], k1 = index(b.z.h) - offset[2];
  assert(min({i0, j0, k0}) >= 0 && max({i1, j1, k1}) < 2048);
  assert(path.least >= 0 && path.most <= steps && path.least <= path.most);
  for (int i = i0 / scale; i <= i1 / scale; i++)
    for (int j = j0 / scale; j <= j1 / scale; j++)
      for (int k = k0 / scale; k <= k1 / scale; k++) {
        int target = (i * 256 + j) * 256 + k;
        for (int n = path.least; n <= path.most; n++) {
          graph.insert((uint64_t(source) << 32) | (uint64_t(target) << 8) | (path.length << 4) | n);
        }
      }
}
void averages() {
  map<int, int> ids;
  for (uint64_t u : graph) {
    int key = u >> 32;
    if (!ids.contains(key))
      ids[key] = int(ids.size());
  }
  vector<Edge> edges;
  for (uint64_t u : graph) {
    int a = u >> 32, b = (u >> 8) & 0xffffff;
    if (ids.contains(b))
      edges.push_back({ids.at(a), ids.at(b), int((u >> 4) & 15), int(u & 15)});
  }
  cout << "Grouped graph " << ids.size() << " sources " << edges.size() << " edges\n";
  if constexpr (fan) {
    vector<set<int>> adjacency(ids.size());
    for (auto [i, j, t, n] : edges) {
      assert(t == 2);
      adjacency[i].insert(j);
    }
    for (auto [i, j, t, n] : edges) {
      assert(i != j && !adjacency[j].contains(i));
      for (int k : adjacency[j])
        assert(!adjacency[k].contains(i));
    }
    return;
  }
  auto certify = [&](int factor, int offset) {
    vector<int> p(ids.size(), 0);
    for (int k = 0; k < 100; k++) {
      bool changed = false;
      for (auto [i, j, t, n] : edges) {
        if (p[j] < -10000000)
          return false;
        int v = 64 * (factor * t + offset * n) - 1 + p[j];
        if (v < p[i]) {
          p[i] = v;
          changed = true;
        }
      }
      if (!changed)
        return true;
    }
    return false;
  };
  assert(certify(8, -25));
  assert(certify(-9, 31));
}
void expand(Vec x, double d, int level = 0) {
  Set z(x, d);
  Path path = first(z);
  int t = path.length;
  if (t > 0 && z.size().maximum() < 25 * h &&
      visit(z, z.d[z.n - 3].maximum() + z.d[z.n - 2].maximum() < h * .8)) {
    record(z, path);
    returns[t]++;
    nleaf++;
    rmin = min(rmin, z.minr);
    emin = min(emin, z.mine);
    return;
  }
  if (level >= 8) {
    cerr << "bad " << x.x.l << " " << x.y.l << " " << x.z.l << " " << todo.size() << " " << rmin
         << " " << t << " " << z.minr << "\n";
    exit(4);
  }
  for (int i = 0; i < 8; i++) {
    Vec v{x.x.l + ((i & 1) ? .5 : -.5) * d, x.y.l + ((i & 2) ? .5 : -.5) * d,
          x.z.l + ((i & 4) ? .5 : -.5) * d};
    expand(v, .5 * d, level + 1);
  }
}
Vec center(uint64_t u) {
  int k = u % 2048, j = u / 2048 % 2048, i = u / (2048 * 2048);
  return {(i + offset[0] + .5) * h, (j + offset[1] + .5) * h, (k + offset[2] + .5) * h};
}
void test_components() {
  using Cell = array<int, 3>;
  const vector<array<int, 5>> links = {{-412, 505, -31, 2, 1},   {-164, 658, -92, 3, 1},
                                       {-1077, -45, -61, 1, 2},  {-689, 677, -88, 2, 3},
                                       {-1167, 463, -109, 3, 4}, {-1088, 435, -91, 3, 5},
                                       {-1068, 529, -140, 2, 6}};
  map<Cell, int> marks;
  if (!fan)
    for (auto [i, j, k, n, l] : links) {
      Cell start = {i, j, k};
      Set s({(i + .5) * h, (j + .5) * h, (k + .5) * h}, 0);
      for (int p = 0; p < n; p++)
        assert(s.step());
      Vec b = s.box();
      Cell u = {index(b.x.l), index(b.y.l), index(b.z.l)},
           v = {index(b.x.h), index(b.y.h), index(b.z.h)};
      assert(u == v);
      assert(!marks.contains(start) || marks.at(start) == 1);
      marks[start] = 1;
      assert(!marks.contains(u) || marks.at(u) == l);
      marks[u] = l;
    }
  auto take = [](int i, int j, int k) {
    assert(((i | j | k) & ~2047) == 0);
    auto &b = block[(i / 16) * 16384 + (j / 16) * 128 + k / 16];
    int t = ((i % 16) * 256 + (j % 16) * 16 + k % 16);
    uint64_t mask = 1ULL << (t % 64);
    if (!b || !(b->w[t / 64] & mask))
      return false;
    b->w[t / 64] ^= mask;
    return true;
  };
  vector<uint64_t> queue;
  int n = 0;
  for (auto t : todo) {
    int k = t % 2048, j = t / 2048 % 2048, i = t / (2048 * 2048);
    if (!take(i, j, k))
      continue;
    n++;
    queue.clear();
    queue.push_back(t);
    for (size_t p = 0; p < queue.size(); p++) {
      uint64_t u = queue[p];
      int c = u % 2048, b = u / 2048 % 2048, a = u / (2048 * 2048);
      Cell here = {a + offset[0], b + offset[1], c + offset[2]};
      if (marks.contains(here)) {
        assert(marks.at(here) == n);
        marks.erase(here);
      }
      for (int ii = a - 1; ii <= a + 1; ii++)
        for (int jj = b - 1; jj <= b + 1; jj++)
          for (int kk = c - 1; kk <= c + 1; kk++)
            if (take(ii, jj, kk))
              queue.push_back(((uint64_t)ii * 2048 + jj) * 2048 + kk);
    }
    cout << "component " << n << " " << queue.size() << "\n";
  }
  assert(marks.empty() && n == (fan ? 1 : 6));
}

int main() {
  assert(fegetround() == FE_TONEAREST);
  load();
  Set start(read_point(), pad);
  visit(start, true);
  for (size_t i = 0; i < todo.size(); i++) {
    assert(todo.size() < 4000000);
    uint64_t key = todo[i];
    source = block_id(key / (2048 * 2048), key / 2048 % 2048, key % 2048);
    expand(center(todo[i]), .5 * h);
  }
  cout << "Cubes " << todo.size() << " radial bound " << rmin << " meridian bound " << emin
       << " leaves " << nleaf << " evaluations " << neval << "\n";
  if constexpr (fan) {
    assert(rmin > .0576 && emin > .1996);
  } else {
    cout << "Angular bound " << mingap << "\n";
    assert(rmin > .000275 && emin > .208 && mingap > .0026);
  }
  for (auto [k, t] : returns)
    cout << "length " << k << " leaves " << t << "\n";

  int count;
  assert(cin >> count);
  for (int i = 0; i < count; i++) {
    int delay;
    assert(cin >> delay && 0 <= delay && delay <= steps);
    Vec p = read_point();
    I b = read_number();
    Set s(p, b.h);
    for (int j = 0; j < delay; j++)
      assert(s.step());
    assert(visit(s, false));
  }
  averages();
  test_components();
}
