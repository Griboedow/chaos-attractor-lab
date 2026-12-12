// Posterior circle Case 29. See docs/frontier-projection-return.md.
// Compile with -std=c++20 -ffp-contract=off -fno-fast-math and binary64 arithmetic.
#include "projection_interval.hpp"

I relax, inv;
Vec sites[4], dif[4];
I offs[4];
void load() {
  relax = read_number();
  inv = 1 / read_number();
  for (int i = 0; i < 4; i++) {
    sites[i] = read_point();
    dif[i] = (sites[i] - sites[0]) * (2 * inv);
    offs[i] = .5 * (dif[i] * (sites[0] + sites[i]));
  }
}

// Contain a set by c + sum_j d[j] * [-1,1], keeping correlations across steps.
constexpr int steps = 18;
struct Set {
  Vec c, d[3 * steps + 3];
  int n = 3;
  double minr = 2.;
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
    I w[4];
    Vec m{};
    I den = 0;
    for (int i = 0; i < 4; i++) {
      w[i] = ex(c * dif[i] - offs[i]);
      den = den + w[i];
      m = m + sites[i] * w[i];
    }
    m = m * (1 / den);
    Vec v = m * 2 - c;
    I r = root(square(v.x) + square(v.y));
    if (r.l < .012)
      return false;
    Vec N = Vec{v.x, v.y, 0} * (1 / r), T = {0 - N.y, N.x, 0};
    Vec a[4];
    I R[4];
    Vec D = size();
    if (D.maximum() > .05)
      return false;
    for (int i = 0; i < 4; i++) {
      w[i] = w[i] / den;
      a[i] = sites[i] - m;
      I s = 2 * inv * (a[i].pos() * D);
      if (s.h > 1.8)
        return false;
      R[i] = I(0, (w[i] * square(s) * .5 / (1 - s / 3)).h);
    }
    I A = 0, B = 0;
    Vec H{};
    I alpha = 1 - 2 * relax;
    for (int j = 0; j < n; j++) {
      Vec x = d[j], h{};
      for (int i = 0; i < 4; i++)
        h = h + a[i] * (w[i] * (x * a[i]));
      h = h * (2 * inv);
      H = H + h.pos();
      Vec f = h * 2 - x;
      I b = (f * T) / r;
      A = A + ((f * N) / r).mag();
      B = B + b.mag();
      d[j] = x * relax + h * alpha + T * (b * relax);
    }
    // Posterior error E lies in sum_i [0,R_i] (a_i - Dm * displacement).
    Vec e{};
    for (int i = 0; i < 4; i++)
      e = e + (a[i] + H.error()) * R[i];
    A = A + ((e * N) * 2 / r).mag();
    B = B + ((e * T) * 2 / r).mag();
    if (A.h > .82 || B.h > .9)
      return false;
    minr = min(minr, (r * (1 - A)).l);
    // Normal error is one-sided. The tangent error is measured after
    // removing its entire first-order term, including the posterior error.
    I E = .5 * square(B / (1 - A)), F = B * (A + E) / (1 - A);
    Vec center = c * relax + (m + e) * alpha + N * (relax * (1 + I(-E.h, 0))) +
                 T * (relax * (2 * (e * T) / r + I(-F.h, F.h)));
    c = center.mid();
    Vec U = center.rad();
    assert(n + 3 <= 3 * steps + 3);
    d[n++] = {U.x, 0, 0};
    d[n++] = {0, U.y, 0};
    d[n++] = {0, 0, U.z};
    return true;
  }
};

int stride = 512;
double h = 1. / stride;
constexpr double pad = 0x1p-35;
using Cell = array<int, 3>;
set<Cell> cells;
map<Cell, int> codes;
int source_id = 0, lag = 0;
bool fine = false;
vector<array<int, 3>> graph;
vector<Cell> todo;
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
  // An axis may discard only a cube strictly separated from the padded image.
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
        Cell key = {i, j, k};
        if (!add) {
          if (cells.contains(key))
            continue;
          return false;
        }
        if (fine && !cells.contains(key))
          continue;
        Vec delta = Vec{(i + .5) * h, (j + .5) * h, (k + .5) * h} - z.c;
        int p = 0;
        while (p < n) {
          I q = delta * w[p];
          if (q.l > d[p] || q.h < -d[p])
            break;
          p++;
        }
        if (p == n) {
          if (!cells.contains(key)) {
            cells.insert(key);
            codes[key] = int(todo.size());
            todo.push_back(key);
          }
          if (lag > 0)
            graph.push_back({source_id, codes.at(key), lag});
        }
      }
  return true;
}

double rmin = 1e10;
map<int, int> returns;
using Plane = array<I, 2>;
I support(const Set &z, Vec b, I shift) {
  I r = 0;
  for (int i = 0; i < z.n; i++)
    r = r + (z.d[i] * b).mag();
  return z.c * b + shift + I(-r.h, r.h);
}
Plane project(const Set &z, int side) {
  if (side == 0)
    return {support(z, {-293, -252, 958}, -163), support(z, {1220, -420, 526}, -1146)};
  return {support(z, {132, -210, 1400}, -812), support(z, {-529, -866, 51}, -294)};
}
double rotation = 1e10;
double turn(Plane a, Plane b) { return (a[1] * b[0] - a[0] * b[1]).l; }
struct Crossings {
  int lo[2] = {99, 99}, hi[2] = {-99, -99};
  void update(I y, bool initial = false) {
    int a[2] = {99, 99}, b[2] = {-99, -99};
    for (int j = 0; j < 2; j++)
      if (j == 0 ? y.l <= 0 : y.h > 0) {
        if (initial)
          a[j] = b[j] = 0;
        else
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
  bool one() const { return min(lo[0], lo[1]) == 1 && max(hi[0], hi[1]) == 1; }
};

int first(Set &z) {
  Crossings count;
  bool prev = z.c.x.l >= .825;
  double gap = 1e10;
  Plane p[2];
  for (int i = 0; i <= steps - 1; i++) {
    Vec b = z.box();
    if (b.maximum() > 2)
      return 0;
    if (i % 2 == 0 ? b.y.l <= -.15625 : b.y.h >= -.1875)
      return 0;
    Plane u = project(z, i % 2);
    if (i >= 2)
      gap = min(gap, turn(p[i % 2], u));
    p[i % 2] = u;
    if (i % 2 == 0)
      count.update(u[1], i == 0);
    if (gap <= 5)
      return 0;
    if (i % 2 == 0) {
      bool now = z.c.x.l >= .825;
      if (i >= 6 && prev && !now) {
        Set z1 = z;
        if (!z1.step())
          return 0;
        gap = min(gap, turn(p[1], project(z1, 1)));
        if (gap <= 5)
          return 0;
        if (!count.one())
          return 0;
        rotation = min(rotation, gap);
        return i;
      }
      prev = now;
    }
    if (!z.step())
      return 0;
  }
  return 0;
}
void expand(Vec x, double d, int level = 0) {
  Set z(x, d);
  int t = first(z);
  lag = t;
  if (t > 0 && z.size().maximum() < 10 * h && visit(z, true)) {
    returns[t]++;
    rmin = min(rmin, z.minr);
    return;
  }
  if (level >= 5) {
    cerr << "bad " << x.x.l << " " << x.y.l << " " << x.z.l << " " << todo.size() << " " << rmin
         << "\n";
    exit(4);
  }
  for (int i = 0; i < 8; i++) {
    Vec v{x.x.l + ((i & 1) ? .5 : -.5) * d, x.y.l + ((i & 2) ? .5 : -.5) * d,
          x.z.l + ((i & 4) ? .5 : -.5) * d};
    expand(v, .5 * d, level + 1);
  }
}
Vec center(Cell t) { return {(t[0] + .5) * h, (t[1] + .5) * h, (t[2] + .5) * h}; }
void test_components() {
  map<Cell, int> components;
  int tag = 0;
  for (Cell seed : todo)
    if (!components.contains(seed)) {
      ++tag;
      vector<Cell> queue = {seed};
      components[seed] = tag;
      for (size_t i = 0; i < queue.size(); i++) {
        auto [a, b, c] = queue[i];
        for (int j = a - 1; j <= a + 1; j++)
          for (int k = b - 1; k <= b + 1; k++)
            for (int l = c - 1; l <= c + 1; l++) {
              Cell t = {j, k, l};
              if (cells.contains(t) && !components.contains(t)) {
                components[t] = tag;
                queue.push_back(t);
              }
            }
      }
      cout << "component " << tag << " cells " << queue.size() << "\n";
    }
  assert(tag == 2);
  auto link = [&](Cell start, int count, int target) {
    assert(components.at(start) == 1);
    Set z(center(start), 0);
    for (int j = 0; j < count; j++)
      assert(z.step());
    Vec b = z.box();
    Cell u = {index(b.x.l), index(b.y.l), index(b.z.l)},
         v = {index(b.x.h), index(b.y.h), index(b.z.h)};
    assert(u == v && components.at(u) == target);
  };
  link({422, 100, 278}, 2, 1);
  link({339, 116, 348}, 10, 2);
}

// For each edge i -> j insist that p[i] <= cost + p[j].
vector<int> potential(int slope, int offset) {
  vector<int> p(todo.size(), 0);
  for (int k = 0; k < 100; k++) {
    bool changed = false;
    for (auto [i, j, t] : graph) {
      assert(p[j] > -1000000);
      int v = slope * t + offset + p[j];
      if (v < p[i]) {
        p[i] = v;
        changed = true;
      }
    }
    if (!changed)
      return p;
  }
  throw runtime_error("Unresolved graph potential");
}

// Delete vertices without an incoming or outgoing zero-cost edge.
// Every cyclic walk of zero total cost survives all deletions.
vector<char> core(const vector<int> &p, int slope, int offset) {
  size_t n = p.size();
  vector<char> live(n, 1);
  for (int it = 0; it < 100; it++) {
    vector<char> left(n, 0), right(n, 0);
    for (auto [i, j, t] : graph) {
      if (!live[i] || !live[j] || p[i] != slope * t + offset + p[j])
        continue;
      left[i] = right[j] = 1;
    }
    bool changed = false;
    for (size_t i = 0; i < n; ++i)
      if (live[i] && !(left[i] && right[i])) {
        live[i] = 0;
        changed = true;
      }
    if (!changed)
      return live;
  }
  throw runtime_error("Unresolved cyclic core");
}

void period_bounds() {
  cout << "coarse edges " << graph.size() << "\n";
  vector<char> upper = core(potential(-7, 88), -7, 88);
  assert(count(upper.begin(), upper.end(), 1) == 0);
  vector<int> p = potential(1, -12);
  for (int round = 0; round <= 5; round++) {
    vector<char> live = core(p, 1, -12);
    int remaining = count(live.begin(), live.end(), 1);
    cout << "level " << round << " cyclic candidates " << remaining << "\n";
    if (!remaining)
      return;
    // Refine only the region where equality might still hold.
    vector<Cell> coarse = todo;
    vector<int> parent = p;
    fine = true;
    cells.clear();
    codes.clear();
    todo.clear();
    graph.clear();
    p.clear();
    stride *= 2;
    h *= .5;
    for (size_t t = 0; t < coarse.size(); t++)
      if (live[t]) {
        auto [i, j, k] = coarse[t];
        for (int c = 0; c < 8; c++) {
          Cell b = {2 * i + (c & 1), 2 * j + ((c >> 1) & 1), 2 * k + ((c >> 2) & 1)};
          codes[b] = int(todo.size());
          todo.push_back(b);
          cells.insert(b);
          p.push_back(parent[t]);
        }
      }
    for (int id = 0; id < int(todo.size()); id++) {
      source_id = id;
      Set s(center(todo[id]), .5 * h);
      for (int j = 1; j <= 14; j++) {
        assert(s.step());
        if (j == 10 || j == 12 || j == 14) {
          lag = j;
          visit(s, true);
        }
      }
    }
  }
  throw runtime_error("Unresolved lower bound");
}

int main() {
  assert(fegetround() == FE_TONEAREST);
  load();
  Set start(read_point(), pad);
  visit(start, true);
  for (size_t i = 0; i < todo.size(); i++) {
    assert(todo.size() < 500000);
    source_id = i;
    expand(center(todo[i]), .5 * h);
  }
  cout << "success " << cells.size() << " " << rmin << " " << rotation << "\n";
  for (auto [k, t] : returns)
    cout << "length " << k << " leaves " << t << "\n";
  assert(cells.size() == 45431 && rmin > .0385 && rotation > 1000);
  assert(returns.size() == 3 && returns.at(10) == 6800 && returns.at(12) == 26021 &&
         returns.at(14) == 12953);
  test_components();
  int count;
  assert(cin >> count && count == 42);  // Nine cycle witnesses and 33 initial cubes.
  for (int i = 0; i < count; i++) {
    int delay;
    assert(cin >> delay && 0 <= delay && delay <= steps);
    Vec p = read_point();
    I b = read_number();
    assert(b.l > 0);
    Set s(p, b.h);
    for (int j = 0; j < delay; j++)
      assert(s.step());
    assert(visit(s, false));
    cout << "point " << i << " admitted after " << delay << " steps\n";
  }
  period_bounds();
}
