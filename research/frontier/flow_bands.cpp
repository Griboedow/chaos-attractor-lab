// Validated bands, cycles and smooth closed braids. Use flow_bands.py.
// See docs/frontier-flow-bands.md for the proof, coordinates and input records.
#include "flow_eight_intervals.hpp"
#define VARIABLE_RESONANCE
I p[11],phaseC,phaseS,curve[6];
int id,sg;
double dt;
using Real=double;
constexpr int N=14, M=8, TrigOrder=20;
constexpr Real TrigError=2e-20;
int nearest(Real x){return lround(x);}
Real approxRoot(Real x){return sqrt(x);}
#include "flow_eight_solver.hpp"

I readOne(){double a;check(scanf("%la",&a)==1,"input");return a;}
I span(I a,I b){return _mm_max_pd(a.z,b.z);}
I million(int a){return I(a)/I(1000000);}
I shape(I z){I a=curve[5];for(int i=4;i>=1;i--)a=curve[i]+(z-curve[0])*a;return a;}
I derivative(I z){I a=curve[5]*4;for(int i=3;i>=1;i--)a=curve[i+1]*i+(z-curve[0])*a;return a;}
Set beginSet(vec c,mat A,vec radius){
    vec U=unit(series<1>(mid(c))[1]);
    vec W=unit(cross(U,transpose(mid(A))[1]));
    mat B=transpose({U,mid(cross(W,U)),W});
    mat Bi=inverse(B);
    vec e=symmetrize(action(Bi,(c-mid(c))+action(A-mid(A),radius)));
    return {mid(c),mid(A),B,radius,e,Bi};
}
Set band(I z,I d){
    I a=z.mid();
    mat A=eye();A[0][1]=derivative(z);
    return beginSet({shape(a)+d.mid(),a,0},A,{sym((d-d.mid()).mag()),sym((z-a).mag()),0});
}
struct Event {I t,l,z,d;mat J;};
I ratio(I num,I den){return sg>0?num/den:(-num)/(-den);}
int lower,upper,diameter;
bool meets(I a,I b){return a.lo()<=b.hi()&&b.lo()<=a.hi();}
I fullDomain(){return span(million(lower),million(upper));}
I divergence(vec x){
    auto [l,z,q]=x;
    I u=l*l;
    return I(.5)*((I(2)-I(3)*u)*(p[1]+p[2]*z)-I(3)*u)
           -p[7]-(I(1)+I(4)*u)*p[6]*(u*u*l)*trig(q).first;
}
constexpr int K=256;
vec positions[2*K];
bool filled[2*K];
void record(vec x,vec b,vec f){
    for(int k=0;k<2*K;k++){
        I wall=pi()*(2*sg)*I(k,k+1)/I(K);
        if(!meets(wall,b[2]))continue;
        vec y;
        for(int j=0;j<2;j++){
            y[j]=x[j]+ratio(f[j],f[2])*(wall-x[2]);
            positions[k][j]=filled[k]?span(positions[k][j],y[j]):y[j];
        }
        filled[k]=true;
    }
}
Event fly(Set X,bool tangent=false){
    I integral=0;
    I target=pi()*(id==26471?24:4*sg);
    for(double time=0;time<4.2;time+=dt){
        auto S=Step(X,I(0,dt));
        auto b=X.box()+S.slab.f*I(0,dt);
        auto f=series<1>(b)[1];
        if(id!=26471){
            check((I(sg)*f[2]).lo()>0,"non-monotone");
            if(tangent)record(X.box(),b,f);
            if(id!=28756){
                I wall=pi()*(2*sg);
                if(meets(b[2],wall)){
                    auto x=X.box();
                    I z=x[1]+ratio(f[1],f[2])*(wall-x[2]);
                    check(!meets(z,fullDomain()),"wrong section");
                }
            }
            if(time==0)check(f[2].mag()<14,"flux");
            I length=(I(time)+I(dt)).hi()<(id==200949?2.:3.7)?I(dt):I(0,dt);
            integral=integral+length*divergence(b);
        }
        if(time>1. && (sg*S.at(dt)[2].mid()>=sg*target.mid())){
            double t=.5*dt;
            for(int j=0;j<4;j++){
                auto x=S.at(t);
                t=clamp(t+(target.mid()-x[2].mid())/series<1>(x)[1][2].mid(),0.,dt);
            }
            check(t>=0 && t<=dt,"step time");
            Set Y=S.advance(X,t,tangent);
            auto x=Y.box();
            double speed=id==26471?60.:2.;
            double w=(x[2]-target).mag()/speed+1e-14;
            auto event=tube(x,sym(w));
            check((I(sg)*event.f[2]).lo()>speed && (I(w)*speed).lo()>(x[2]-target).mag(),"event");
            if(id!=26471){
                if(tangent)record(x,event.x,event.f);
                I duration=I(time)+I(t)+sym(w);
                check(duration.lo()>(id==200949?2.:3.7) &&
                      duration.hi()<(id==200949?2.5:3.9),"duration");
                check((event.x[2]*I(sg)).lo()>(pi()*3).hi(),"last sector");
                integral=integral+I(0,w)*divergence(event.x);
                check(integral.hi()<-2,"volume");
            }
            auto project=[&](I base,I u,I v){
                I m=-ratio(u*event.f[0]+v*event.f[1],event.f[2]);
                vec row={u,v,m};
                return base+m*(Y.c[2]-target)+dot(action(transpose(Y.A),row),Y.radius)
                    +dot(action(transpose(Y.B),row),Y.error);
            };
            I z=project(Y.c[1],0,1);
            I l=project(Y.c[0],1,0);
            I d=project(Y.c[0]-shape(Y.c[1]),1,-derivative(span(z,Y.c[1])));
            mat J=eye();
            if(tangent){
                mat P=eye();
                for(int i=0;i<2;i++)P[i][2]=-ratio(event.f[i],event.f[2]);
                P[2][2]=0;
                J=compose(compose(P,compose(event.variational,Y.B)),Y.tangents);
            }
            return {I(time)+I(t)+sym(w),l,z,d,J};
        }
        X=S.advance(X,dt,tangent);
    }
    throw runtime_error("timeout");
}
void emit(I x){
    check(x.valid(),"invalid result");
    printf(" %a %a",x.lo(),x.hi());
}
vec center(){
    if(id==28756)return {.9696579853699975,.8602351835251286,0};
    if(id==180844)return {.9281441154813824,.9064952524412219,0};
    if(id==200949)return {.9404933636572231,-.2327594194066876,0};
    return {1.3304113743185277,-27.63810948287178,0};
}
void setup(){
    for(auto &x:p)x=readOne();
    I ca=readOne(),cb=readOne(),sa=readOne(),sb=readOne();
    phaseC=span(ca,cb);phaseS=span(sa,sb);
    for(auto &x:curve)x=readOne();
    sg=id==200949?-1:1;
    check(p[0].lo()==(id==26471?8:7),"symmetry");
    dt=id==26471?h/128:(id==200949?h/2:h);
    if(id==180844){lower=875500;upper=924900;diameter=45;}
    if(id==200949){lower=-283000;upper=-134000;diameter=10;}
}

long nSteps=0;
Event area(I z,I d){
    int n=1+int((z.hi()-z.lo())/(id==180844?32e-6:36e-6));
    int m=1+int((d.hi()-d.lo())/(id==180844?9.1e-6:21e-6));
    auto split=[](I x,int k,int count){
        return I(x.lo())+(I(x.hi())-I(x.lo()))*I(k,k+1)/I(count);
    };
    Event u;
    for(int i=0;i<n;i++)for(int j=0;j<m;j++){
        I cell=split(z,i,n),offset=split(d,j,m);
        auto r=fly(band(cell,offset));
        nSteps++;
        check(r.z.lo()>million(lower).hi() && r.z.hi()<million(upper).lo()
              && r.d.mag()<million(diameter).lo(),"band inclusion");
        if(i==0&&j==0)u=r;
        else u={span(u.t,r.t),span(u.l,r.l),span(u.z,r.z),span(u.d,r.d),eye()};
    }
    return u;
}

int braid(){
    vec diff[2*K];
    for(int k=0;k<2*K;k++){
        check(filled[k],"missing strip");
        for(int j=0;j<2;j++)diff[k][j]=positions[k][j]-positions[(k+K)%(2*K)][j];
    }
    int w=0;
    for(int k=0;k<2*K;k++){
        int next=(k+1)%(2*K);
        I l=span(diff[k][0],diff[next][0]),z=span(diff[k][1],diff[next][1]);
        if(!meets(z,0))continue;
        check(!meets(l,0),"strand collision");
        if(l.lo()>0)w+=int(diff[next][1].mid()>0)-int(diff[k][1].mid()>0);
    }
    return w;
}
void core(){
    auto c=center();
    double r=1e-8;
    fill(filled,filled+2*K,false);
    auto point=fly(beginSet(c,eye(),{0,0,0}));
    auto u=fly(beginSet(c,eye(),{sym(r),sym(r),0}),true);
    mat A=eye()-u.J;
    auto d=A[0][0]*A[1][1]-A[0][1]*A[1][0];
    auto B=eye();
    B[0][0]= A[1][1]/d;B[0][1]=-A[0][1]/d;
    B[1][0]=-A[1][0]/d;B[1][1]= A[0][0]/d;
    B=mid(B);
    mat U=eye()-compose(B,A);
    auto w=action(B,vec{point.l-c[0],point.z-c[1],0});
    check((B[0][0]*B[1][1]-B[0][1]*B[1][0]).lo()>0,"preconditioner");
    for(int i=0;i<2;i++){
        check(w[i].mag()<1e-10,"Newton offset");
        check((I(U[i][0].mag())+I(U[i][1].mag())).hi()<.1,"Newton norm");
    }
    check(d.lo()>0,"unit root");
    if(id==28756){
        check((u.l-c[0]).mag()<r && (u.z-c[1]).mag()<r,"stable inclusion");
        for(int i=0;i<2;i++)check((I(u.J[i][0].mag())+I(u.J[i][1].mag())).hi()<.67,
                                   "stable norm");
    }else{
        check((d+2*(u.J[0][0]+u.J[1][1])).hi()<0,"saddle");
        I z=c[1]+sym(r),l=c[0]+sym(r);
        check(z.lo()>million(lower).hi()&&z.hi()<million(upper).lo()
              && (l-shape(z)).mag()<million(diameter).lo(),"core in band");
    }
    int winding=braid();
    check(abs(winding)==1,"braid");
    printf("core %d %d",id,winding);emit(u.t*7);
    puts("");fflush(stdout);
}

void cover(){
    nSteps=0;
    auto hull=area(fullDomain(),sym(million(diameter).hi()));
    printf("band %d %ld",id,nSteps);
    emit(hull.t);emit(hull.z);emit(hull.d);
    puts("");fflush(stdout);

    int locations[]={881552,890444,890690,900694,-233830,-179072,-178328,-136235};
    int j=id==180844?0:4;
    for(int k=j;k<j+4;k++){
        I z=million(locations[k]),d=sym(million(diameter).hi());
        for(int i=0;i<(id==180844?4:2);i++){
            auto u=area(z,d);z=u.z;d=u.d;
        }
        if(k==j || k==j+3)check(z.hi()<million(locations[j]).lo(),"lower face");
        else check(z.lo()>million(locations[j+3]).hi(),"upper face");
        printf("face %d %d",id,locations[k]);
        emit(z);puts("");fflush(stdout);
    }
}

void seed(){
    I x=readOne(),y=readOne(),z=readOne();
    printf("xyz %d",id);emit(x);emit(y);emit(z);puts("");
    I a=id==26471?(-y)/(-x):I(sg)*x/(-I(sg)*y);
    // Negative y for 28756 and 180844. Positive y for 200949.
    check(a.mag()<.1,"initial angle");
    I v=0;
    for(int k=16;k>=0;k--)v=inverse(I(2*k+1))-v*a*a;
    I angle=id==26471?a*v:(-I(sg))*pi()*.5+a*v;
    I q=p[0]*(angle+sym(1e-30));
    I target=pi()*(id==28756?-2:id==26471?2:id==200949?-2:0);
    Set X=entry({radial(sqrtI(x*x+y*y)),z,q});
    for(double t=0;t<4;t+=dt){
        auto S=Step(X,I(0,dt));
        if((S.at(dt)[2].mid()-target.mid())*sg<0){X=S.advance(X,dt);continue;}
        double u=dt*.5;
        for(int j=0;j<4;j++){
            auto b=S.at(u);
            u=clamp(u+(target.mid()-b[2].mid())/series<1>(b)[1][2].mid(),0.,dt);
        }
        check(0<=u && u<=dt,"seed event time");
        auto b=S.advance(X,u).box();
        double w=(b[2]-target).mag()+1e-12;
        auto event=tube(b,sym(w));
        check((event.f[2]*sg).lo()>1&&w>(b[2]-target).mag(),"entry");
        I l=b[0]+ratio(event.f[0],event.f[2])*(target-b[2]);
        I hgt=b[1]+ratio(event.f[1],event.f[2])*(target-b[2]);
        if(id==28756||id==26471){
            auto c=center();
            double radius=id==28756?1e-8:1e-9;
            check((l-c[0]).mag()<radius && (hgt-c[1]).mag()<radius,"entry to cycle");
        }else{
            check(hgt.lo()>million(lower).hi() && hgt.hi()<million(upper).lo()
                  && (l-shape(hgt)).mag()<million(diameter).lo(),"entry to band");
        }
        printf("seed %d",id);emit(I(t)+I(u)+sym(w));puts("");fflush(stdout);
        return;
    }
    throw runtime_error("initial");
}
// Four trefoils. Straighten the angular lift by a smooth shear before
// recording a complete twelve-strand diagram in small angular intervals.
namespace Four {
constexpr int K=512;
constexpr int L=12*K;
vec fiber[L];
bool have[L];
I range(I a,I b){I r=_mm_min_pd(a.z,b.z);check(r.valid(),"range");return r;}
I grid(int j){return pi()*2*I(j)/I(K);}

void fillFiber(Set X,Step &S,double t){
    const vec row={37.,-.014,1};
    auto x=X.box(), b=x+S.slab.f*I(0,dt);
    auto f=series<1>(withJac(b))[1];
    auto c=mid(b);
    // Bound the derivative of the angular shear in centered form.
    auto qdot=dot(row,series<1>(c)[1])+dot(action(transpose(Jac(f)),row),b-c);

    check(qdot.lo()>.07,"sheared speed");
    auto Q=dot(row,x)-I(49.8);
    auto values=Q+qdot*I(0,dt);
    int left=max(0,int(values.lo()*K/6.283185307)-2);
    int right=min(L,int(values.hi()*K/6.283185307)+3);
    check(left==0||grid(left).hi()<values.lo(),"start");
    check(right==L||grid(right).lo()>values.hi(),"end");
    if(t==0)check(Q.hi()<0,"first");
    for(int j=left;j<right;j++){
        I wall=span(grid(j),grid(j+1));
        if(wall.lo()>values.hi()||wall.hi()<values.lo())continue;
        I s=range(I(0,dt),(wall-Q)/qdot);
        for(int i=0;i<2;i++){
            I a=range(b[i],x[i]+s*f[i].v);
            fiber[j][i]=have[j]?span(fiber[j][i],a):a;
        }
        have[j]=true;
    }
}
void words(){
    int links[4][4]={},wcount[4]={},word[4][8*K]={};
    for(auto ok:have)check(ok,"missing cell");
    for(int j=0;j<K;j++)for(int x=0;x<12;x++)for(int y=0;y<x;y++){
        auto a=fiber[x*K+j],b=fiber[y*K+j],c=fiber[(x*K+j+1)%L],d=fiber[(y*K+j+1)%L];
        I h=span(a[1]-b[1],c[1]-d[1]);
        if(h.hi()<0||h.lo()>0)continue;
        I v=span(a[0]-b[0],c[0]-d[0]);
        // The hull encloses every straight-line homotopy from the smooth
        // difference to the corresponding linear interpolation of midpoints.
        check(v.lo()>0 || v.hi()<0,"possible collision");
        check(a[1].mid()!=b[1].mid(),"vertex");
        if((a[1].mid()<b[1].mid())==(c[1].mid()<d[1].mid()))continue;
        int sig=(v.lo()>0?1:-1)*(a[1].mid()>b[1].mid()?1:-1);
        // A sector advances physical azimuth by pi/4. The strands of
        // copy i have sample indices congruent to sector-i modulo four.
        for(int sector=0;sector<8;sector++){
            int i=(sector-x+12)%4,k=(sector-y+12)%4;
            if(i==k){
                int z=3*(x%4)+12-x-y;
                auto u=fiber[z*K+j],p=fiber[(z*K+j+1)%L];
                double l=min({a[1].mid(),b[1].mid(),c[1].mid(),d[1].mid()});
                double r=max({a[1].mid(),b[1].mid(),c[1].mid(),d[1].mid()});
                int type=max(u[1].mid(),p[1].mid())<l?2:min(u[1].mid(),p[1].mid())>r?1:0;
                check(type!=0,"third strand");
                check(word[i][sector*K+j]==0 && sig==1,"braid sign");
                word[i][sector*K+j]=type;
                wcount[i]++;
            }
            else links[min(i,k)][max(i,k)]+=sig;
        }
    }
    for(int i=0;i<4;i++){
        check(wcount[i]==4,"crossing count");
        for(int j=i+1;j<4;j++)check(links[i][j]==12,"linking");
        int prev=0;
        for(int t:word[i])if(t){
            check(prev!=t,"alternating generator");
            prev=t;
        }
    }
}
void prove(){
    double r=1e-9;
    auto c=center();
    auto X=beginSet(c,eye(),{sym(r),sym(r),0});
    auto u=fly(X,true);
    for(int i=0;i<2;i++){
        check((I(u.J[i][0].mag())+I(u.J[i][1].mag())).hi()<.02,"trefoil derivative");
    }
    check((u.l-c[0]).mag()<r && (u.z-c[1]).mag()<r,"trefoil inclusion");
    fill(have,have+L,false);
    for(double t=0;t<2.925;t+=dt){
        auto S=Step(X,I(0,dt));
        fillFiber(X,S,t);
        X=S.advance(X,dt);
    }
    check((dot({37.,-.014,1},X.box())-I(49.8)).lo()>grid(L).hi(),"last");
    words();
    printf("four %d",id);emit(u.t*2);puts("");fflush(stdout);
}
}

int main(){
    _mm_setcsr(_MM_MASK_MASK | _MM_ROUND_UP);
    check((I(1)/I(3)).lo()<(I(1)/I(3)).hi(),"rounding");
    while(scanf("%d",&id)==1){
        setup();
        printf("inputs %d",id);
        for(auto x:p)emit(x);
        emit(phaseC);emit(phaseS);emit(piMain);emit(piTail);
        for(auto x:curve)emit(x);
        puts("");
        seed();
        if(id==26471)Four::prove();
        else{
            core();
            if(id!=28756)cover();
        }
    }
    unsigned state=_mm_getcsr();
    check((state & (0x8040 | _MM_ROUND_MASK))==_MM_ROUND_UP &&
          !(state & (_MM_EXCEPT_INVALID|_MM_EXCEPT_DIV_ZERO|_MM_EXCEPT_OVERFLOW)),
          "invalid arithmetic environment");
    puts("complete");
}
