// Case 39 peak return. All proof endpoints are fixed-point at scale 2^46.
// C++20 with a signed 128-bit integer type.
#include <algorithm>
#include <array>
#include <cmath>
#include <string>
#include <source_location>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <cstdint>

using i64 = std::int64_t;
using wide = __int128;
using std::max;
using std::min;
constexpr int shift = 46;
constexpr i64 Q = i64(1) << shift;
constexpr i64 cap = i64(1) << 61;

static void require(bool test, const std::source_location location = std::source_location::current()) {
    if (!test) throw std::runtime_error("incomplete peak proof on line "+std::to_string(location.line()));
}
static i64 checked(wide x) {
    require(-cap < x && x < cap);
    return static_cast<i64>(x);
}
static i64 down(wide product) { return checked(product >> shift); }
static i64 up(wide product) { return checked((product+Q-1) >> shift); }
static i64 radical(i64 x) {
    require(x >= 0);
    wide n = wide(x)*Q;
    i64 r = static_cast<i64>(std::sqrt(static_cast<double>(n)));
    while (wide(r)*r > n) --r;
    while (wide(r+1)*(r+1) <= n) ++r;
    return r;
}

struct Interval {
    i64 l, h;
    Interval(i64 lo, i64 hi) : l(lo), h(hi) {
        require(-cap < l && l <= h && h < cap);
    }
    Interval operator+(Interval z) const { return {l+z.l, h+z.h}; }
    Interval operator-() const { return {-h, -l}; }
    Interval operator-(Interval z) const { return *this+(-z); }
    Interval operator*(Interval z) const {
        if (l >= 0 && z.l >= 0) return {down(wide(l)*z.l), up(wide(h)*z.h)};
        if (l >= 0 && z.h <= 0) return {down(wide(h)*z.l), up(wide(l)*z.h)};
        if (l >= 0) return {down(wide(h)*z.l), up(wide(h)*z.h)};
        if (z.l >= 0) return z*(*this);
        if (h <= 0) return (-*this)*(-z);
        if (z.h <= 0) return (-z)*(-*this);
        return {down(min(wide(l)*z.h, wide(h)*z.l)),
                up(max(wide(l)*z.l, wide(h)*z.h))};
    }
    Interval operator/(Interval z) const {
        require(z.l > 0);
        wide q2 = wide(Q)*Q;
        return (*this)*Interval(checked(q2/z.h), checked((q2+z.l-1)/z.l));
    }
    Interval squared() const {
        wide u=wide(l)*l, v=wide(h)*h;
        return {l <= 0 && h >= 0 ? 0 : down(min(u,v)), up(max(u,v))};
    }
    Interval root() const { return {radical(l), radical(h)+1}; }
    i64 width() const { return h-l; }
};
using I = Interval;

static I number(i64 n, i64 d=1) {
    require(n >= 0 && d > 0);
    return {checked(wide(n)*Q/d), checked((wide(n)*Q+d-1)/d)};
}
static I cover(I x, I y) { return {min(x.l,y.l), max(x.h,y.h)}; }
const I zero(0,0), one(Q,Q);
const I b=cover(number(98912460,100000000),number(98912468,100000000));
const I c=cover(number(4454789,10000000),number(4454790,10000000));
const I e=cover(number(6933,100000000),number(6938,100000000));
const I k=cover(number(244662,100),number(244664,100));
const I a=one-b, g=one-c;
const I speed=cover(one,number(100000001,100000000));
const I low=number(36,1000), shoulder=number(39,1000);
const I floor_ratio=number(30,100), ceiling=number(156,100);
const I ceiling_step=number(1555,1000), large_square=number(5,10000);

// On [0,16], interpolate certified grid values. |tanh''| <= 2 gives
// interpolation error <= spacing^2 / 4. For larger inputs use monotonicity.
struct Tanh {
    static constexpr int grid=4096, n=16*grid;
    static constexpr i64 spacing=Q/grid;
    static constexpr i64 error=Q/(4*grid*grid);
    std::vector<I> samples;
    Tanh() {
        for (int j=0; j<=n; ++j) {
            i64 r=j*spacing/(1<<15);
            // r - r^3/3 <= tanh(r) <= r. Use a slightly wider lower bound.
            i64 L=r-up(wide(up(wide(r)*r))*r), H=r;
            for (int i=0; i<15; ++i) {
                // 2t/(1+t^2) is increasing on [0,1].
                wide Ld=wide(Q)*Q+wide(L)*L, Hd=wide(Q)*Q+wide(H)*H;
                // Avoid forming a numerator wider than 128 bits.
                // Round the denominator in the adverse direction first.
                i64 dl=up(Ld), dh=down(Hd);
                L=checked(2*wide(Q)*L/dl);
                H=min(Q,checked((2*wide(Q)*H+dh-1)/dh));
            }
            samples.emplace_back(L,H);
        }
        require(samples.back().l > number(999,1000).h);
    }
    I at(i64 x) const {
        if (x < 0) return -at(-x);
        if (x >= 16*Q) return {samples.back().l,Q};
        int j=int(x/spacing);
        i64 t=(x%spacing)*grid;
        I l=samples[j], h=samples[j+1];
        return {max(i64(0),down(wide(Q-t)*l.l+wide(t)*h.l)-error),
                min(Q,up(wide(Q-t)*l.h+wide(t)*h.h)+error)};
    }
    I operator()(I x) const { return {at(x.l).l, at(x.h).h}; }
};
const Tanh activation;

static I voltage(I v, I p, I scale) {
    I V=v-g*activation(k*scale*(v-p))*p;
    V.l=max(V.l,(c*v).l);
    V.h=min(V.h,max(v.h,(ceiling_step*p).h));
    if ((p*scale).l>large_square.h) V.l=max(V.l,(c*p).l);
    require(V.l<=V.h);
    return V;
}

static bool small_peak(I P,I t,I f) {
    // Scale x,m by P and v by P^2. First m = a*P*t/b.
    I x=-one,m=zero,v=f,S=P.squared();
    for (int j=0; j<20; ++j) {
        if (j>0 && (x*P).l>shoulder.h && v.h<(ceiling*x.squared()).l) return true;
        I M=j?b*m+a*x:-(a*(one-t));
        if (j>0 && M.h>=0) {
            // If M can be nonnegative then the current state may be the peak.
            if ((x*P).l<=low.h || v.h>=(ceiling*x.squared()).l ||
                ((x*P).l<=shoulder.h && v.l<=(floor_ratio*x.squared()).h)) return false;
            if (M.l>=0) return true;
            M.h=0;
        }
        v=voltage(v,x.squared(),S);
        if (v.l<=0) return false;
        m=M;
        x=x-speed*m/(P*v.root()+e);
        if (x.width()>Q || v.width()>Q || m.width()>Q/20) return false;
    }
    return false;
}

static bool ascent(I W,I t,I f) {
    // Scale x by sqrt(W), m and v by W. The crossing has m=-W.
    I s=W.root(),y=t*number(2),w=one,v=f;
    if (v.l>0 && y.l>(speed/(v.root()+e/s)).h) return true;
    for (int j=0; j<20; ++j) {
        // The discarded part already satisfies both inequalities above.
        y.h=min(y.h,max((shoulder/s).h,(v/ceiling).root().h));
        if (y.h<y.l) return true;
        I next=b*w-a*y/s;
        if (next.l<=0) return false;
        v=voltage(v,y.squared(),W);
        w=next;
        y=y+speed*w/(v.root()+e/s);
    }
    return false;
}

static i64 prove(I range,I ratio,bool rising) {
    using Box=std::array<I,3>;
    std::vector<Box> queue={{range,cover(zero,one),ratio}};
    i64 count=0;
    while (!queue.empty()) {
        Box box=queue.back();
        queue.pop_back();
        ++count;
        if ((rising?ascent:small_peak)(box[0],box[1],box[2])) continue;
        i64 weight[] = {rising?500:150,rising?1:2,rising?1:5};
        int axis=0;
        for (int j=1; j<3; ++j)
            if (box[j].width()*weight[j]>box[axis].width()*weight[axis]) axis=j;
        I value=box[axis];
        require(value.width()>512 && count<100000000);
        i64 mid=(value.l+value.h)/2;
        box[axis]=I(value.l,mid);
        queue.push_back(box);
        box[axis]=I(mid,value.h);
        queue.push_back(box);
    }
    return count;
}

int main() {
    require((g*activation(k*large_square)).l>c.h && (one+g).h<ceiling_step.l);
    const int peaks[]={36,39,45,50,60,67,73};
    const int slopes[]={115,235,300,1000,3000};
    for (int j=0;j<4;++j) {
        I W=cover(number(slopes[j],100000),number(slopes[j+1],100000));
        I ratio=cover(zero,number(j==0?324:456,100));
        std::cout<<"Ascent "<<j<<" cells "<<prove(W,ratio,true)<<std::endl;
    }
    for (int j=0;j<6;++j) {
        I P=cover(number(peaks[j],1000),number(peaks[j+1],1000));
        I ratio=cover(j==0?floor_ratio:zero,ceiling);
        std::cout<<"Peak "<<j<<" cells "<<prove(P,ratio,false)<<std::endl;
    }
}
