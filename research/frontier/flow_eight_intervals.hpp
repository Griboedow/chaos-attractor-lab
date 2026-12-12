// Outward-rounded binary64 interval primitives for the angular flow proofs.
#pragma once
#include <array>
#include <cmath>
#include <cstdio>
#include <immintrin.h>
#include <limits>
#include <algorithm>
#include <stdexcept>
using namespace std;

static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
using d2 = __m128d;

// Packed arithmetic in upward rounding. Explicit arithmetic instructions prevent
// constant folding or contraction in interval primitives. Turning on FTZ or DAZ
// invalidates a run. Negative lower endpoints are stored in the low lane.
d2 plus2(d2 u,d2 v){asm("addpd %1,%0":"+x"(u):"x"(v));return u;}
d2 times2(d2 u,d2 v){asm("mulpd %1,%0":"+x"(u):"x"(v));return u;}
d2 quotient(d2 u,d2 v){asm("divpd %1,%0":"+x"(u):"x"(v));return u;}
d2 roots2(d2 v){asm("sqrtpd %0,%0":"+x"(v));return v;}
d2 flip(d2 b){return _mm_shuffle_pd(b,b,1);}
d2 opposite(d2 b){return _mm_xor_pd(b,_mm_set1_pd(-0.));}
void check(bool good,const char *reason){if(!good)throw runtime_error(reason);}
struct I {
    d2 z;  // (-lower, upper)
    I() = default;
    I(d2 v):z(v){}
    I(double v):z(_mm_set_pd(v,-v)){}
    I(double l,double h):z(_mm_set_pd(h,-l)){}
    double lo() const{return -_mm_cvtsd_f64(z);}
    double hi() const{return _mm_cvtsd_f64(flip(z));}
    double mid() const{return (lo()+hi())*.5;}
    double mag() const{return max(-lo(),hi());}
    bool valid() const{return lo()<=hi() && mag()<1e100;}
};
I operator+(I x,I y){return plus2(x.z,y.z);}
I operator-(I x){return flip(x.z);}
I operator-(I x,I y){return x+(-y);}
I operator*(I x,I y){
    d2 a=_mm_unpacklo_pd(y.z,y.z), b=_mm_unpackhi_pd(y.z,y.z);
    d2 v=opposite(flip(x.z));
    return _mm_max_pd(_mm_max_pd(times2(x.z,b),times2(v,b)),
                      _mm_max_pd(times2(flip(x.z),a),times2(opposite(x.z),a)));
}
I inverse(I y){
    check(y.lo()>0.&&y.valid(),"divisor");
    return quotient(_mm_set_pd(1.,-1.),_mm_set_pd(y.lo(),y.hi()));
}
I operator/(I x,I y){return x*inverse(y);}
I sqrtI(I x){
    check(x.lo()>0.&&x.valid(),"sqrt");
    d2 vals=_mm_set_pd(x.hi(),x.lo());
    d2 roots=roots2(vals);
    // lo / upper_sqrt(lo) is a lower bound for sqrt(lo).
    d2 lower=quotient(_mm_set_pd(0.,-x.lo()),roots);
    return _mm_set_pd(_mm_cvtsd_f64(flip(roots)),_mm_cvtsd_f64(lower));
}
I sym(double a){return _mm_set1_pd(a);}
const I piTail(1.22464679914735e-16,1.22464679914736e-16);
const I piMain(3.141592653589793);
I pi(){return piMain+piTail;}
