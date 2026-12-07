#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <iomanip>
#include <limits>
#include <string>
template<class R> using Point=std::array<R,3>;
template<class R> Point<R> step(Point<R> p) {
    auto [x,y,u]=p;
    const R U=R(.1L)*u+(1-R(.1L))*(x*x+y*y), phase=R(2.7L)-27/(1+U);
    const R co=std::cos(phase), si=std::sin(phase);
    return {1+R(.96L)*(x*co-y*si), R(.96L)*(x*si+y*co), U};
}
template<class R> int classify(Point<R> p,int n) {
    // Capture only after 41 consecutive returns to a known phase.
    constexpr Point<R> a{R(3.848072325507933L),R(2.110718822139731L),R(13.030880924991923L)};
    constexpr Point<R> b{R(-1.581259446733461L),R(1.1150504903756044L),R(9.343190910945271L)};
    auto near=[](auto p,auto q) {
        return std::abs(p[0]-q[0])<R(1e-8L) && std::abs(p[1]-q[1])<R(1e-8L) && std::abs(p[2]-q[2])<R(1e-8L);
    };
    int lasta=-100,lastb=-100,na=0,nb=0;
    for(int k=1;k<=n;k++){
        p=step(p);
        if(near(p,a)){ na=k-lasta==6 ? na+1:1; lasta=k; if(na==41) return 6; }
        if(near(p,b)){ nb=k-lastb==18 ? nb+1:1; lastb=k; if(nb==41) return 18; }
    }
    return 0;
}
template<class R> void grid(int m, int n) {
    for(int i=0;i<m;i++) for(int j=0;j<m;j++) {
        const double x=.002*i/(m-1)-.001, y=.002*j/(m-1)-.001, u=.0005;
        std::cout << std::numeric_limits<R>::digits << ',' << i << ',' << j << ',' << x << ',' << y << ',' << classify(Point<R>{R(x),R(y),R(u)},n) << '\n';
    }
}
int main(int argc,char** argv){
    const int m=argc==2 ? std::atoi(argv[1]):61;
    if(m<2) return 2;
    std::cout << std::setprecision(17) << "bits,i,j,x,y,period\n";
    grid<double>(m,200000);
    grid<long double>(m,200000);
}
