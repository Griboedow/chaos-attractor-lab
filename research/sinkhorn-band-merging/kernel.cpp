#include <cmath>
#include <algorithm>
#include <cstdint>
template<class T> void impl(const double* logk,double WX,double WY,const double* start,int warm,int n,int stride,double* xyz,double* res){
  T wx=WX, wy=WY, rx=1-wx, ry=1-wy, K[3][2],a[3],b[2]={}, x=start[0],z=start[1],y=start[2];
  for(int j=0;j<3;j++){for(int k=0;k<2;k++){K[j][k]=std::exp(T(logk[j*2+k]));b[k]+=K[j][k];}a[j]=K[j][0]+K[j][1];}
  T q[3][3]={{1,0,0},{0,1,0},{0,0,1}}, sum[3]={}, zm=0; int idx=0;
  for(int i=-warm;i<n;i++){
    T e=std::exp(y), d0=K[0][0]+K[0][1]*e, d1=K[1][0]+K[1][1]*e, d2=K[2][0]+K[2][1]*e;
    T f1=wx*e*(K[0][1]/d0-K[1][1]/d1), f2=wx*e*(K[0][1]/d0-K[2][1]/d2);
    x=rx*x+wx*std::log((a[1]/a[0])*(d0/d1)); z=rx*z+wx*std::log((a[2]/a[0])*(d0/d2));
    T ex=std::exp(x),ez=std::exp(z), c0=K[0][0]+K[1][0]*ex+K[2][0]*ez, c1=K[0][1]+K[1][1]*ex+K[2][1]*ez;
    T g1=wy*ex*(K[1][0]/c0-K[1][1]/c1),g2=wy*ez*(K[2][0]/c0-K[2][1]/c1);
    y=ry*y+wy*std::log((b[1]/b[0])*(c0/c1));
    T m=std::max({std::abs(x),std::abs(z),std::abs(y)});
    if(!std::isfinite(m)||m>300){res[0]=res[1]=res[2]=NAN;res[3]=m;res[4]=i;return;}
    if(i>=0){zm=std::max(zm,m);if(stride&&i%stride==0){xyz[idx++]=x;xyz[idx++]=z;xyz[idx++]=y;}}
    for(auto &v:q){v[0]=rx*v[0]+f1*v[2];v[1]=rx*v[1]+f2*v[2];v[2]=ry*v[2]+g1*v[0]+g2*v[1];}
    for(int j=0;j<3;j++){
      auto& v=q[j];
      for(int k=0;k<j;k++){auto& u=q[k];T p=v[0]*u[0]+v[1]*u[1]+v[2]*u[2];for(int c=0;c<3;c++)v[c]-=p*u[c];}
      T t=std::sqrt(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]);for(auto& c:v)c/=t;if(i>=0)sum[j]+=std::log(t);
    }
  }
  for(int j=0;j<3;j++)res[j]=sum[j]/n;res[3]=zm;res[4]=n;
}
extern "C" void run(const double* a,double wx,double wy,const double* s,int warm,int n,int stride,double* xyz,double* out,int extended){
  if(extended)impl<long double>(a,wx,wy,s,warm,n,stride,xyz,out);else impl<double>(a,wx,wy,s,warm,n,stride,xyz,out);
}
