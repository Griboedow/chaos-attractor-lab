#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
using namespace std;
template<class R> using V=array<R,3>;
template<class R> void run(V<R> p,int seed,R r,int n,string prefix) {
 const R b=R(.96L),theta=R(2.7L),c=27;
 int bits=numeric_limits<R>::digits;
 string key=prefix+"/"+to_string(seed)+"-"+to_string(bits);
 ofstream stats(key+".csv"); stats<<"step,leading_window_rate,lag6_residual\n"<<setprecision(16);
 ofstream points;
 if(seed==0 && bits==53){points.open(key+"-points.csv");points<<"step,x,y,u\n"<<setprecision(17);}
 array<V<R>,6> trail{};
 V<R> v{1,0,0};
 int stable=0,closure=0;R sum=0,lag=0;
 for(int k=1;k<=n;k++){
  auto [x,y,u]=p;
  R U=r*u+(1-r)*(x*x+y*y),phase=theta-c/(1+U),co=cos(phase),si=sin(phase);
  if constexpr(numeric_limits<R>::digits>53){co=std::cos(phase);si=std::sin(phase);}
  R X=1+b*(x*co-y*si),Y=b*(x*si+y*co);
  R a=c/((1+U)*(1+U)),du=2*(1-r)*(x*v[0]+y*v[1])+r*v[2];
  V<R> w={b*(co*v[0]-si*v[1])-Y*a*du,b*(si*v[0]+co*v[1])+(X-1)*a*du,du};
  R norm=std::sqrt(w[0]*w[0]+w[1]*w[1]+w[2]*w[2]);
  for(int j=0;j<3;j++)v[j]=w[j]/norm;
  sum+=std::log(norm);
  p={X,Y,U};auto &q=trail[k%6];
  lag=std::max(std::abs(X-q[0]),std::max(std::abs(Y-q[1]),std::abs(U-q[2])));q=p;
  stable=k>6&&lag<R(1e-8L)?stable+1:0;
  if(stable==600&&!closure)closure=k-599;
  if(k%100000==0){stats<<k<<','<<sum/100000<<','<<lag<<'\n';sum=0;}
  if(points && ((k>20000&&k<=120000)||k>n-6)) points<<k<<','<<X<<','<<Y<<','<<U<<'\n';
 }
 cout<<seed<<','<<bits<<','<<setprecision(12)<<r<<','<<n<<','<<closure<<','<<lag<<','<<p[0]<<','<<p[1]<<','<<p[2]<<'\n';
}
int main(int argc,char**argv){
 if(argc!=4)return 2;
 int n=atoi(argv[2]); if(n<=0||n%100000)return 2;
 long double r=strtold(argv[1],nullptr);
 cout<<"seed,bits,r,n,first_sustained_lag6,final_lag6,x,y,u\n";
 V<long double> starts[]={{0,0,0},{.9048L,3.0835L,10.3268L},{.4L,-.2L,.3L},{1.4L,.7L,2.1L},{-.6L,-1.L,1.8L},{1.1L,-.1L,.9L}};
 for(int i=0;i<6;i++){auto s=starts[i]; run(V<double>{double(s[0]),double(s[1]),double(s[2])},i,double(r),n,argv[3]);run(s,i,r,n,argv[3]);}
}
