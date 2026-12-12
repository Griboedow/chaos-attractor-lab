// Reproducible numerical discovery for the cyclic single-twist map.
// No proof depends on floating point classifications from this program.
// g++ -O3 -std=c++20 -ffp-contract=off rotor_search.cpp -o rotor_search
// rotor_search first_index one_past_last > candidates.tsv
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numbers>

namespace {
struct State {
    double x,y,z;
    State operator-(const State& p) const { return {x-p.x,y-p.y,z-p.z}; }
    double norm2() const { return x*x+y*y+z*z; }
};
struct Map {
    double r,a,b;
    State operator()(State p, State* tangent=nullptr) const {
        const double t=a+b*p.z, s=std::sin(t), c=std::cos(t);
        const double X=r*p.x+(1-r), Y=r*p.y;
        State q{r*p.z, c*X-s*Y, s*X+c*Y};
        if(tangent) {
            State v=*tangent;
            *tangent={r*v.z, r*(c*v.x-s*v.y)-b*q.z*v.z,
                              r*(s*v.x+c*v.y)+b*q.y*v.z};
        }
        return q;
    }
};
// Odd multiplier permutes all 26-bit words. A short run still spans the grid.
unsigned key(unsigned i) { return (i*39852163u+11939u)&((1u<<26)-1); }
void scout(unsigned index) {
    unsigned code=key(index);
    Map f{(96+(code>>18))/384., (code>>12&63)*std::numbers::pi/32, (1+(code&4095))/32.};
    State p{.1,.2,.3}, v{1,0,0};
    for(int i=0;i<1152;i++) p=f(p);
    constexpr int n=1344;
    std::array<State,n> x;
    double sum=0;
    for(int i=0;i<n;i++) {
        p=f(p,&v);
        x[i]=p;
        if(i%8==7) {
            double length=std::sqrt(v.norm2());
            v={v.x/length,v.y/length,v.z/length};
            if(i>=64) sum+=std::log(length);
        }
        if(i==383 && sum<-.2) return;
    }
    const double hint=sum/(n-64);
    if(!(hint>.006 && hint<.29)) return;
    // A long coherent return should outperform every shorter lag.
    double best=1e10;
    int period=0;
    for(int k=1;k<=64;k++) {
        double score=0;
        for(int i=0;i<24;i++) score+=(x[i*53+k]-x[i*53]).norm2();
        if(k>1 && score<best*.28) period=k;
        best=std::min(best,score);
    }
    if(!period) return;
    const int k=period;
    double rad[64]={}, total=0, cross=0;
    State centers[64]={}, mean{};
    int count=n/k;
    for(int i=0;i<count*k;i++) {
        State d=x[i];
        auto& center=centers[i%k];
        center.x+=d.x/count; center.y+=d.y/count; center.z+=d.z/count;
        mean.x+=d.x/(count*k); mean.y+=d.y/(count*k); mean.z+=d.z/(count*k);
    }
    for(int i=0;i<count*k;i++) {
        double r=(x[i]-centers[i%k]).norm2();
        rad[i%k]=std::max(rad[i%k],std::sqrt(r));
        total+=(x[i]-mean).norm2();
        cross+=r;
    }
    if(cross<1.e-16 || cross>0.25*total) return;
    double sep=1e12;
    for(int i=0;i<k;i++) for(int j=0;j<i;j++)
        sep=std::min(sep,std::sqrt((centers[i]-centers[j]).norm2())/(rad[i]+rad[j]));
    if(sep<.65 && k<10) return;
    std::printf("%u\t%u\t%d\t%.8g\t%.8g\t%.8g\t%.8g\n",index,code,k,hint,sep,
                std::sqrt(cross/total),std::sqrt(total/(k*count)));
}
}
int main(int argc,char** argv) {
    if(argc!=3) return 1;
    auto first=std::strtoul(argv[1],nullptr,10), end=std::strtoul(argv[2],nullptr,10);
    if(first>=end || end>1u<<26) return 2;
    for(auto i=first;i<end;i++) {
        scout(i);
        if((i+1)%65536==0) {
            std::fflush(stdout);
            std::fprintf(stderr,"%lu\n",i+1);
        }
    }
}
