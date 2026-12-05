#include <array>
#include <cmath>
#include <limits>
#include <vector>
#include <iostream>
#ifdef BINARY64
using R=double;
#else
using R=long double;
#endif
using V=std::array<R,3>;
constexpr V parity{9.0413057113L,16.6581047648L,-.7839534600L};
constexpr V w[2]={{9.5321383451L,-6.8051391366L,-12.5212672795L},{-6.2900956803L,5.7301053976L,1.1515290807L}};
constexpr R hi[2]={.4765420257L,-.1640339899L},lo[2]={-.0518565981L,-.6720895127L};
R dot(V a,V b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
V step(V a,R alpha){
 auto [x,z,y]=a;
 R h=std::log((2+4*std::exp(y))/6);
 x=(1-alpha)*x+alpha*h; z=(1-alpha)*z+alpha*(h-y);
 y=-R(.9L)*y+R(1.9L)*std::log(7*(2+3*std::exp(x))/(5*(4+3*std::exp(z))));
 return {x,z,y};
}
void run(V s,R a,int n,int seed){
 for(int i=0;i<20000;i++)s=step(s,a);
 V u=s;int vote=0;
 for(int i=0;i<1000;i++){int p=dot(u,parity)>=1.7239426096L?0:1;vote+=p==(i%2)?1:-1;u=step(u,a);}
 int swap=vote<0, previous[2]={-1,-1};
 std::vector<int> flips[2]; std::vector<std::vector<int>> groups;
 V ring[4];
 for(int i=0;i<n;i++,s=step(s,a)){
  const int p=(i%2)^swap; const R q=dot(s,w[p]);
  const int side=q>=hi[p]?0:(q<=lo[p]?1:-1);
  if(side>=0){
   const int phase=side^((i/2)%2);
   if(previous[p]>=0 && previous[p]!=phase && i>=40 && i<n-40)flips[p].push_back(i);
   previous[p]=phase;
  }
  if(i>=44 && i<n-36){
   auto [x,z,y]=ring[i%4]; V d{x-s[0],z-s[1],y-s[2]};
   if(x>=.308L&&x<=.327L&&z>=.400L&&z<=.444L&&y>=-.030L&&y<=-.021L&&dot(d,d)<=.0452L*.0452L){
    const int t=i-4;
    if(groups.empty()||t-groups.back().back()>36)groups.push_back({});
    groups.back().push_back(t);
   }
  }
  ring[i%4]=s;
 }
 std::vector<int> paired;
 size_t j=0;
 for(int t:flips[0]){
  while(j<flips[1].size() && flips[1][j]<t-8)++j;
  if(j<flips[1].size() && flips[1][j]<=t+8){paired.push_back(t);++j;}
 }
 std::vector<bool> ev(paired.size()),hit(groups.size());
 int min=1000,max=0;
 for(size_t g=0;g<groups.size();g++)for(size_t e=0;e<paired.size();e++){
  for(int t:groups[g]){int l=paired[e]-t;if(l>=8&&l<=40){ev[e]=hit[g]=true;l-=4;if(l<min)min=l;if(l>max)max=l;break;}}
 }
 int ne=0,ng=0;for(bool b:ev)ne+=b;for(bool b:hit)ng+=b;
 std::cout<<double(a)<<','<<seed<<','<<n<<','<<vote<<','<<flips[0].size()<<','<<flips[1].size()<<','<<paired.size()<<','<<groups.size()<<','<<ne<<','<<ng<<','<<(ne?min:0)<<','<<max<<std::endl;
}
int main(){
 std::cout<<"# mantissa bits: "<<std::numeric_limits<R>::digits<<'\n';
 std::cout<<"row_rate,seed,steps,alignment_vote,flips_0,flips_1,paired_events,flag_groups,events_matched,groups_matched,min_lead,max_lead\n";
 constexpr V starts[]={{.18L,-.07L,.04L},{-.13L,.37L,-.21L},{.04L,.01L,.09L},{-.14L,-.27L,.33L},{.41L,-.09L,-.36L},{.21L,.25L,.18L}};
 for(int i=0;i<6;i++)run(starts[i],2.0195L,1500000,i+1);
 for(R a:{2.0194L,2.01945L,2.01955L,2.020L})for(int i=0;i<3;i++)run(starts[i],a,600000,i+1);
}
