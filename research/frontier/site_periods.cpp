// Eliminate short periodic site codes on bounded full orbits.
// Build with -std=c++20 -ffp-contract=off. See site_periods.py.
#include "../closures/outward.hpp"
#include <vector>

using std::vector;
struct Box { Ball x, y; };
struct Site { Ball x, y, z; };
struct Plane { Ball a, b, c; };

Ball sq(Ball x) {
    auto y = x*x;
    return {std::max(0., y.l), y.h};
}

void enlarge(Ball &x, Ball y) {
    x.l = std::min(x.l, y.l);
    x.h = std::max(x.h, y.h);
}

bool intersect(Ball &x, Ball y) {
    x.l = std::max(x.l, y.l);
    x.h = std::min(x.h, y.h);
    return x.l <= x.h;
}

Ball part(Ball x, int i, int count) {
    auto cut = [&](int k) {
        if (k == 0) return x.l;
        if (k == count) return x.h;
        return std::clamp(x.l+(x.h-x.l)*k/count, x.l, x.h);
    };
    return {cut(i), cut(i+1)};
}

Ball read_value() {
    std::uint64_t bits;
    std::cin >> bits;
    need(bool(std::cin));
    return std::bit_cast<double>(bits);
}

Box image(Box q, Site h, Ball b, Ball d) {
    auto u = 2*h.x-q.x, v = 2*h.y-q.y, r = sq(u)+sq(v);
    Ball l(-1,1), t(-1,1);
    if (r.l > 0) {
        auto inv = reciprocal(Ball(dn(std::sqrt(r.l)), up(std::sqrt(r.h))));
        need(intersect(l, u*inv) && intersect(t, v*inv));
    }
    return {b*(q.x+l)+d*h.x, b*(q.y+t)+d*h.y};
}

bool survives(const vector<int> &word, const vector<Site> &sites, Ball b, Ball d) {
    const int p = word.size();
    Ball z = 0, m = 1;
    for (auto index : word) {
        z = b*z+d*sites[index].z;
        m = m*b;
    }
    z = z*reciprocal(1-m);
    vector<vector<Plane>> planes(p);
    for (int k = 0; k < p; k++) {
        auto h = sites[word[k]];
        for (int i = 0; i < int(sites.size()); i++) if (i != word[k]) {
            auto q = sites[i];
            auto c = sq(q.x)+sq(q.y)+sq(q.z)-sq(h.x)-sq(h.y)-sq(h.z)+2*z*(h.z-q.z);
            planes[k].push_back({2*(h.x-q.x), 2*(h.y-q.y), c});
        }
        z = b*z+d*h.z;
    }
    Ball range(-256,256);
    vector<Box> boxes(p, Box{range,range});
    for (int pass = 0; pass < 85; pass++) {
        int count = pass < 32 ? 3 : pass < 48 ? 8 : pass < 65 ? 24 : pass < 78 ? 96 : 384;
        int horizon = pass < 32 ? 1 : 13;
        for (int k = 0; k < p; k++) {
            Ball nx(10000,-10000), ny = nx;
            for (int ix = 0; ix < count; ix++) for (int iy = 0; iy < count; iy++) {
                Box q{part(boxes[k].x, ix, count), part(boxes[k].y, iy, count)}, next;
                bool ok = true;
                for (int step = 0; step < horizon && ok; step++) {
                    int j = (k+step)%p;
                    for (auto line : planes[j]) {
                        if ((line.a*q.x+line.b*q.y+line.c).h < 0) {
                            ok = false;
                            break;
                        }
                    }
                    if (!ok) break;
                    q = image(q, sites[word[j]], b, d);
                    auto dest = boxes[(j+1)%p];
                    ok = intersect(q.x,dest.x) && intersect(q.y,dest.y);
                    if (step == 0) next = q;
                }
                if (!ok) continue;
                enlarge(nx, next.x);
                enlarge(ny, next.y);
            }
            if (nx.l > nx.h || ny.l > ny.h) return false;
            boxes[(k+1)%p] = {nx, ny};
        }
    }
    return true;
}

int main() {
    need(std::fegetround() == FE_TONEAREST);
    int id, n, limit;
    while (std::cin >> id >> n >> limit) {
        auto b = read_value(), d = 1-2*b;
        need(b.l > 0 && b.h < 1);
        vector<Site> sites(n);
        for (auto &q : sites) {
            q = {read_value(), read_value(), read_value()};
            auto amplitude = std::max(q.x.mag(),q.y.mag());
            need((b*256+b+d*Ball(-amplitude,amplitude)).h < 256);
        }
        for (int p = 2, count = n*n; p <= limit; p++, count *= n) {
            int live = 0, total = 0;
            for (int j = 0; j < count; j++) {
                vector<int> word(p);
                int t = j;
                for (auto &v : word) { v = t%n; t /= n; }
                bool first = true;
                for (int k = 1; k < p; k++) {
                    auto x = word;
                    std::rotate(x.begin(), x.begin()+k, x.end());
                    if (x <= word) { first = false; break; }
                }
                if (!first) continue;
                total++;
                if (survives(word, sites, b, d)) {
                    live++;
                    for (auto x : word) std::cout << std::hex << x;
                    std::cout << std::dec << " ";
                }
            }
            std::cout << "Case " << id << " period " << p << " left " << live
                      << " of " << total << std::endl;
        }
    }
}
