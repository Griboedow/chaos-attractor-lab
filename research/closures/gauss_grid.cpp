// Outward-rounded, first-order box images for finite Gaussian FastICA.
// Invoked by return_blocks.py. Compile without contraction or fast math.
#include <algorithm>
#include <array>
#include <bit>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <unordered_set>
#include <vector>

using Cell = std::array<int,3>;
using Key = std::int64_t;
static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double)==8);
#ifdef __FAST_MATH__
#error "Fast math invalidates the interval check"
#endif

static void need(bool ok) {
    if (!ok) throw std::runtime_error("FastICA grid condition failed");
}

// Adjacent floats, including both signed zeros.
static inline double up(double v) {
    if (v == 0) return std::numeric_limits<double>::denorm_min();
    auto bits = std::bit_cast<std::uint64_t>(v);
    return std::bit_cast<double>(v > 0 ? bits+1 : bits-1);
}
static inline double dn(double v) { return -up(-v); }

struct Ball {
    double l, h;
    Ball(double x=0) : l(x),h(x) {}
    Ball(double x,double y) : l(x),h(y) {}
    double mag() const { return std::max(std::abs(l),std::abs(h)); }
};
static inline Ball operator+(Ball x,Ball y) { return {dn(x.l+y.l),up(x.h+y.h)}; }
static inline Ball operator-(Ball x,Ball y) { return {dn(x.l-y.h),up(x.h-y.l)}; }
static inline Ball operator*(Ball x,Ball y) {
    const double a=x.l*y.l,b=x.l*y.h,c=x.h*y.l,d=x.h*y.h;
    return {dn(std::min({a,b,c,d})),up(std::max({a,b,c,d}))};
}
static inline Ball reciprocal(Ball x) {
    need(x.l>0 || x.h<0);
    return {dn(1/x.h),up(1/x.l)};
}
static Ball gaussian(Ball r) {
    // exp(-r/2), r is the square of a normalized projection.
    Ball x=r*(-1./128);
    need(x.mag()<=0.125);
    Ball e(1);
    for(int k=10;k>0;k--) e=1+(x*e)*reciprocal(k);
    e=e+Ball(-0x1p-57,0x1p-57); // (1/8)^11 / 11! < 2^-57
    for(int k=0;k<6;k++) e=e*e;
    return e;
}

static Key key(Cell c) {
    return (Key(c[0])*100000+c[1])*100000+c[2];
}
using Row=std::array<double,4>;
struct Trap {
    int n, scale, sign;
    std::vector<Row> rows;
    std::vector<Cell> queue;
    std::unordered_set<Key> cells;
    double clearance=1000;
    void add(Cell c) {
        for(auto v:c) need(-2*scale<=v && v<2*scale);
        if(cells.insert(key(c)).second) queue.push_back(c);
        need(queue.size()<=10000000);
    }
    void image(Cell c) {
        if(n==16) need(c[1]+1<scale/2);  // opposite side from the two fixed sinks
        const double half=.5/scale;
        double v[4]={(c[0]+.5)/scale,(c[1]+.5)/scale,(c[2]+.5)/scale,1};
        Ball norm2=1;
        for(int i=0;i<3;i++) norm2=norm2+Ball(v[i])*v[i];
        const Ball inv=reciprocal(norm2);
        Ball H[4],D[4][3];
        for(auto const& a:rows) {
            Ball t=a[3];
            for(int i=0;i<3;i++) t=t+Ball(v[i])*a[i];
            const Ball g=t*inv, r=t*g, e=gaussian(r);
            Ball grad[3];
            for(int k=0;k<3;k++) grad[k]=g*(a[k]-g*v[k]);
            for(int i=0;i<4;i++) {
                const Ball b=a[i]*t+(r-1)*v[i];
                H[i]=H[i]+e*b;
                for(int k=0;k<3;k++) {
                    const Ball d=Ball(a[i])*a[k]+(i==k ? r-1 : Ball(0))+(2*v[i]-b)*grad[k];
                    D[i][k]=D[i][k]+e*d;
                }
            }
        }
        // Euclidean remainder from ||D²H|| <= 21 n on the chart.
        const double error=32*n*half*half;
        Ball denom=sign*H[3]-error;
        for(int j=0;j<3;j++) denom=denom-Ball(half)*D[3][j].mag();
        need(denom.l>0);
        clearance=std::min(clearance,denom.l);
        Cell lo,hi;
        for(int i=0;i<3;i++) {
            const Ball z=H[i]*reciprocal(H[3]);
            Ball e=error*(Ball(1)+z.mag());
            for(int j=0;j<3;j++) e=e+Ball(half)*(D[i][j]-z*D[3][j]).mag();
            const Ball q=scale*(z+Ball(-e.h,e.h)*reciprocal(denom));
            need(-2*scale<q.l && q.l<=q.h && q.h<2*scale);
            lo[i]=int(std::floor(dn(q.l)));
            hi[i]=int(std::floor(up(q.h)));
        }
        for(int i=lo[0];i<=hi[0];i++) for(int j=lo[1];j<=hi[1];j++)
            for(int k=lo[2];k<=hi[2];k++) add({i,j,k});
    }
    void cover(Cell a,Cell b,bool insert) {
        for(int j=0;j<3;j++) need(-2*scale<=a[j] && b[j]<2*scale && a[j]<=b[j] && b[j]-a[j]<=5);
        for(int i=a[0];i<=b[0];i++) for(int j=a[1];j<=b[1];j++)
            for(int k=a[2];k<=b[2];k++) {
                if(insert) add({i,j,k});
                else need(cells.contains(key({i,j,k})));
            }
    }
    void connected() {
        // Count components of the union of closed voxels (corners included).
        size_t components=0;
        std::vector<Cell> stack;
        for(Cell p:queue) {
            if(!cells.erase(key(p))) continue;
            components++;
            stack.push_back(p);
            while(!stack.empty()) {
                auto [i,j,k]=stack.back();
                stack.pop_back();
                for(int x=i-1;x<=i+1;x++) for(int y=j-1;y<=j+1;y++)
                    for(int z=k-1;z<=k+1;z++) if(cells.erase(key({x,y,z})))
                        stack.push_back({x,y,z});
            }
        }
        std::cout << "components " << components << std::endl;
        need(components==1);
    }
};

int main() {
    need(std::fegetround()==FE_TONEAREST);
    need(up(1)>1 && dn(-1)<-1 && dn(0)<0 && up(0)>0);
    Trap t;
    std::cin >> t.n >> t.scale >> t.sign;
    need((t.n==16 || t.n==32) && t.sign*t.sign==1 &&
         t.scale>0 && t.scale<=8192 && (t.scale&(t.scale-1))==0);
    t.rows.resize(t.n);
    for(auto& row:t.rows) for(auto& v:row) {
        std::uint64_t bits;
        need(bool(std::cin>>bits));
        v = std::bit_cast<double>(bits);
        need(std::isfinite(v));
    }
    int count=0;
    std::cin>>count;
    need(count>=2);
    for(int i=0;i<count;i++) {
        Cell a,b;
        for(auto& v:a) std::cin>>v;
        for(auto& v:b) std::cin>>v;
        need(std::cin.good());
        if(!i) {
            t.cover(a,b,true);
            for(size_t j=0;j<t.queue.size();j++) t.image(t.queue[j]);
            need(t.clearance>(t.n==16?1.26:2.23));
            need(t.queue.size()==(t.n==16?1693920:1406642));
            std::cout<<"cells "<<t.queue.size()<<std::endl;
        } else t.cover(a,b,false);
    }
    t.connected();
}
