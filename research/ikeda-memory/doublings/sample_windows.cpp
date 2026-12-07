#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
using P=std::array<double,3>;
P step(P p,double r) {
    auto [x,y,u]=p;
    const double v=r*u+(1-r)*(x*x+y*y), a=2.7-27/(1+v);
    const double C=std::cos(a),S=std::sin(a);
    return {1+.96*(x*C-y*S),.96*(x*S+y*C),v};
}
double dist(P a,P b){
    return std::max({std::abs(a[0]-b[0]),std::abs(a[1]-b[1]),std::abs(a[2]-b[2])});
}
int main(){
    struct Window{ int n; double lo,hi; P p; };
    const Window windows[]={
        {18, .0961715122984283,.10068,{-1.581259446733461,1.1150504903756044,9.343190910945271}},
        {36, .0954565222779778,.0961715122984283,{.261073026587252,4.084153245883245,18.088031455379646}},
        {72, .0953604117870480,.0954565222779778,{.210260652342599,4.081587469496281,18.156611756707093}},
        {144,.0953464336188307,.0953604117870480,{-.419561338427612,3.901598083981637,18.179178308753820}},
        {288,.09534585,.0953464336188307,{3.591542070437577,-.960927439119502,7.910650946206725}}
    };
    std::cout << std::setprecision(16) << "period,r,x,y,u\n";
    for(auto w:windows){
        for(int i=0;i<120;i++){
            // Exclude the exact endpoints, where convergence can be arbitrarily slow.
            const double r=w.lo+(w.hi-w.lo)*(i+.5)/120;
            P p=w.p;
            for(int j=0;j<32000;j++) p=step(p,r);
            P end=p, half=p;
            for(int j=1;j<=w.n;j++){
                end=step(end,r);
                if(j==w.n/2)half=end;
            }
            if(dist(p,end)>1e-8 || dist(p,half)<1e-5)continue;
            for(int j=0;j<w.n;j++){
                if(p[0]>.12 && p[0]<.35 && p[1]>4.05)
                    std::cout << w.n << ',' << r << ',' << p[0] << ',' << p[1] << ',' << p[2] << '\n';
                p=step(p,r);
            }
        }
    }
}
