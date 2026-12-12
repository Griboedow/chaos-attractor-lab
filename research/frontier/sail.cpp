// Outward-rounded grid for the folded sail. Called by twist.py with the
// original binary64 coefficients, then all entry and marker cell ranges.
#include "../closures/outward.hpp"
#include <unordered_map>
#include <vector>

using Cell = std::array<int,3>;
using Key = std::uint64_t;
using Vec = std::array<double,3>;
constexpr int S=2048;
struct Block { Key bits[8]={}; };
static std::unordered_map<Key,Block> cells;
static std::vector<Cell> queue;
static std::uint64_t evaluations=0;
static double p[7];

static bool occupy(int x,int y,int z,bool add) {
    need(-S<x && x<S && -S/16<y && y<S && -S<z && z<S);
    const Key key=(Key((x+S)>>3)<<20)+(Key((y+S)>>3)<<10)+Key((z+S)>>3);
    auto& word=cells[key].bits[z&7];
    const Key mask=Key(1)<<(((x&7)<<3)+(y&7));
    if(word&mask) return true;
    if(add) {
        word|=mask;
        queue.push_back({x,y,z});
        need(queue.size()<4000000);
    }
    return false;
}

static std::pair<Ball,Ball> trig(Ball input) {
    const Ball x=input*(1./16), m=Ball(0)-x*x;
    need(x.mag()<=.5);
    Ball s(1),c(1);
    for(int i=14;i>=2;i-=2) {
        s=1+s*m*reciprocal(i*(i+1));
        c=1+c*m*reciprocal(i*(i-1));
    }
    // Degree 15, with 1/(2^16 16!) < 2^-60.
    Ball tail(-0x1p-60,0x1p-60);
    s=x*s+tail;
    c=c+tail;
    for(int i=0;i<4;i++) {
        const Ball next=2*s*c;
        c=c*c-s*s;
        s=next;
    }
    return {s,c};
}

static double radius(double a,double b) {
    return up(std::sqrt(up(up(a*a)+up(b*b))));
}

static void visit(Vec t,double h,bool divide) {
    ++evaluations;
    const Ball r(p[0]);
    Ball u[]={r*t[0]+(1-r),r*t[1],r*t[2]};
    Ball J[3][3]={{r,0,0},{0,r,0},{0,0,r}};
    Ball error=0;
    for(int i=0;i<3;i++) {
        const int j=(i+1)%3,k=(i+2)%3;
        const double g=p[4+i];
        auto [s,c]=trig(p[1+i]+g*u[k]);
        const Ball x=c*u[i]-s*u[j], y=s*u[i]+c*u[j];
        Ball width[3];
        for(int d=0;d<3;d++)
            for(const auto& v:J[d]) width[d]=width[d]+v.mag();
        const Ball A=std::abs(g)*(h*width[k]+error);
        const Ball R=radius(x.mag(),y.mag());
        const Ball L=radius(width[i].h,width[j].h);
        error=error+std::abs(g)*R*error+A*(h*L+error)+.5*A*A*R;
        for(int d=0;d<3;d++) {
            const Ball a=c*J[i][d]-s*J[j][d]-g*y*J[k][d];
            J[j][d]=s*J[i][d]+c*J[j][d]+g*x*J[k][d];
            J[i][d]=a;
        }
        u[i]=x;
        u[j]=y;
    }
    Cell lo,hi;
    for(int i=0;i<3;i++) {
        Ball d=error+0x1p-36;
        for(auto v:J[i]) d=d+Ball(h)*v.mag();
        const Ball range=S*(u[i]+Ball(-d.h,d.h));
        need(-S<range.l && range.l<=range.h && range.h<S);
        lo[i]=int(std::floor(range.l));
        hi[i]=int(std::floor(range.h));
    }
    for(int x=lo[0];x<=hi[0];x++) for(int y=lo[1];y<=hi[1];y++)
        for(int z=lo[2];z<=hi[2];z++) {
            if(!occupy(x,y,z,!divide) && divide) {
                for(int a:{-1,1}) for(int b:{-1,1}) for(int c:{-1,1})
                    visit({t[0]+a*h/2,t[1]+b*h/2,t[2]+c*h/2},h/2,false);
                return;
            }
        }
}

int main() {
    need(std::fegetround()==FE_TONEAREST && up(1)>1 && up(0)>0 && dn(0)<0);
    for(auto& coefficient:p) {
        Key bits;
        need(bool(std::cin>>bits));
        coefficient=std::bit_cast<double>(bits);
        need(std::isfinite(coefficient));
    }
    int count=0;
    need(bool(std::cin>>count) && count>1);
    for(int n=0;n<count;n++) {
        Cell lo,hi;
        for(auto& t:lo) need(bool(std::cin>>t));
        for(auto& t:hi) need(bool(std::cin>>t));
        for(int k=0;k<3;k++)
            need(-S<lo[k] && hi[k]<S && lo[k]<=hi[k] && hi[k]-lo[k]<10);
        for(int x=lo[0];x<=hi[0];x++) for(int y=lo[1];y<=hi[1];y++)
            for(int z=lo[2];z<=hi[2];z++) need(occupy(x,y,z,n==0)||n==0);
        if(n==0) {
            for(size_t i=0;i<queue.size();i++) {
                auto [x,y,z]=queue[i];
                visit({(x+.5)/S,(y+.5)/S,(z+.5)/S},.5/S,true);
            }
            need(queue.size()==1168288 && evaluations==8596856);
            std::cout<<"Closed cubes "<<queue.size()<<", evaluations "<<evaluations<<std::endl;
        }
    }
}
