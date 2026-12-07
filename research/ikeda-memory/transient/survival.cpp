#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>

// Iterations are right-censored at cap. A capture requires 101 consecutive
// returns, six iterations apart, to a neighborhood of one known cycle phase.
template<class Real>
int capture(Real x, Real y, Real u, bool distribute, int cap) {
    constexpr Real r = Real(.105L), b = Real(.96L), theta = Real(2.7L);
    int last = -10, visits = 0;
    for (int n = 1; n <= cap; ++n) {
        u = r*u + (1-r)*(x*x+y*y);
        const Real phase = theta - 27/(1+u);
        const Real co = std::cos(phase), si = std::sin(phase);
        if (distribute) {
            const Real bx = b*x, by=b*y;
            x = 1+(bx*co-by*si);
            y = bx*si+by*co;
        } else {
            const Real nx = 1+b*(x*co-y*si);
            y = b*(x*si+y*co);
            x = nx;
        }
        if (std::abs(x-Real(3.8500963331L)) >= Real(1e-8L) ||
            std::abs(y-Real(2.090732595L)) >= Real(1e-8L) ||
            std::abs(u-Real(12.9221683283L)) >= Real(1e-8L)) continue;
        visits = n-last == 6 ? visits+1 : 1;
        last = n;
        if (visits == 101) return n-600;
    }
    return 0;
}
double uniform(std::uint32_t &state) {
    state ^= state<<13;
    state ^= state>>17;
    state ^= state<<5;
    return double(state)/4294967296.0;
}
template<class Real>
void ensemble(const char *label, std::uint32_t seed, double span, bool distribute) {
    constexpr int cap = 4000000;
    for (int i=0; i<128; ++i) {
        const double x=span*(2*uniform(seed)-1);
        const double y=span*(2*uniform(seed)-1);
        const double u=span*uniform(seed);
        std::cout << label << ',' << std::numeric_limits<Real>::digits << ',' << i << ','
                  << x << ',' << y << ',' << u << ','
                  << capture(Real(x),Real(y),Real(u),distribute,cap) << ',' << cap << '\n';
    }
}
int main() {
    std::cout << std::setprecision(17) << "ensemble,bits,seed_index,x,y,u,capture,cap\n";
    ensemble<double>("near",41247,.001,false);
    ensemble<double>("near-distributed",41247,.001,true);
    ensemble<double>("wide",394867,1,false);
    ensemble<long double>("near",41247,.001,false);
    ensemble<long double>("wide",394867,1,false);
}
