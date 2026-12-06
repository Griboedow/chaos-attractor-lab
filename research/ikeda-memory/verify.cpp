#include <array>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <type_traits>
using std::array;
template<class R> using V = array<R,3>;
template<class R> R dot(V<R> a,V<R> b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
template<class R> V<R> scale(V<R> a,R s){for(R& x:a)x*=s;return a;}
template<class R> V<R> sub(V<R> a,V<R> b){for(int i=0;i<3;i++)a[i]-=b[i];return a;}
template<class R> void run(V<R> p,R b,R r,R theta,R c,int n,int seed) {
 constexpr int warm=20000;
 array<V<R>,3> Q{{{1,0,0},{0,1,0},{0,0,1}}};
 V<R> total{}, block{};
 R minBlock=std::numeric_limits<R>::max(),maxR=0,minU=std::numeric_limits<R>::max(),maxU=0;
 for(int k=0;k<warm+n;k++){
  auto [x,y,u]=p;
  R U=r*u+(1-r)*(x*x+y*y), phase=theta-c/(1+U), co=std::cos(phase), si=std::sin(phase);
  R X=1+b*(x*co-y*si),Y=b*(x*si+y*co);
  R a=c/((1+U)*(1+U)), ux=2*(1-r)*x,uy=2*(1-r)*y;
  array<V<R>,3> J{{{b*co-Y*a*ux,-b*si-Y*a*uy,-Y*a*r},
                   {b*si+(X-1)*a*ux,b*co+(X-1)*a*uy,(X-1)*a*r},
                   {ux,uy,r}}};
  p={X,Y,U};
  array<V<R>,3> T;
  for(int j=0;j<3;j++)for(int i=0;i<3;i++)T[j][i]=dot(J[i],Q[j]);
  for(int j=0;j<3;j++){
   V<R> v=T[j];
   for(int l=0;l<j;l++)v=sub(v,scale(Q[l],dot(Q[l],v)));
   R norm=std::sqrt(dot(v,v));Q[j]=scale(v,1/norm);
   if(k>=warm){R e=std::log(norm);total[j]+=e;block[j]+=e;}
  }
  if(k>=warm){maxR=std::max(maxR,std::hypot(X,Y));minU=std::min(minU,U);maxU=std::max(maxU,U);
   if((k-warm+1)%(n/4)==0){minBlock=std::min(minBlock,4*block[0]/n);block={};}}
 }
 R err=(total[0]+total[1]+total[2])/n-std::log(b*b*r);
 std::cout<<std::setprecision(12)<<b<<','<<r<<','<<theta<<','<<c<<','<<seed<<','<<std::numeric_limits<R>::digits<<','<<n
          <<','<<total[0]/n<<','<<total[1]/n<<','<<total[2]/n<<','<<minBlock<<','<<maxR<<','<<minU<<','<<maxU<<','<<err<<'\n';
}
int main(int argc,char** argv){
 if(argc!=6){std::cerr<<"usage: verify b r theta c measured_steps_divisible_by_4\n";return 2;}
 auto b=std::strtold(argv[1],nullptr),r=std::strtold(argv[2],nullptr),t=std::strtold(argv[3],nullptr),c=std::strtold(argv[4],nullptr);
 int n=std::atoi(argv[5]);if(!(b>0&&b<1&&r>0&&r<1&&n>0&&n%4==0))return 2;
 const V<long double> starts[]={{0,0,0},{.4L,-.2L,.3L},{1.4L,.7L,2.1L},{-.6L,-1.L,1.8L},{1.1L,-.1L,.9L},{-.2L,.1L,.1L}};
 std::cout<<"b,r,theta,c,seed,mantissa_bits,n,L1,L2,L3,min_quarter_L1,max_radius,min_u,max_u,log_det_error\n";
 for(int i=0;i<6;i++){
  auto s=starts[i];run(V<double>{double(s[0]),double(s[1]),double(s[2])},double(b),double(r),double(t),double(c),n,i);
  run(s,b,r,t,c,n,i);
 }
}
