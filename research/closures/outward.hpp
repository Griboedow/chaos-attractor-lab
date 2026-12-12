#pragma once
// Finite binary64 intervals. Disable fused contraction. Require subnormals.
#include <algorithm>
#include <array>
#include <bit>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double)==8);
#ifdef __FAST_MATH__
#error "Fast math invalidates the interval check"
#endif

static void need(bool ok) {
    if (!ok) throw std::runtime_error("Outward rounding condition failed");
}

// Adjacent floats, including both signed zeros.
static inline double up(double v) {
    if (v == 0) return std::numeric_limits<double>::denorm_min();
    auto bits = std::bit_cast<std::uint64_t>(v);
    return std::bit_cast<double>(v > 0 ? bits+1 : bits-1);
}
static inline double dn(double v) { return -up(-v); }

struct Ball {
    double l, h;
    Ball(double x=0) : l(x),h(x) {}
    Ball(double x,double y) : l(x),h(y) {}
    double mag() const { return std::max(std::abs(l),std::abs(h)); }
};
static inline Ball operator+(Ball x,Ball y) { return {dn(x.l+y.l),up(x.h+y.h)}; }
static inline Ball operator-(Ball x,Ball y) { return {dn(x.l-y.h),up(x.h-y.l)}; }
static inline Ball operator*(Ball x,Ball y) {
    const double a=x.l*y.l,b=x.l*y.h,c=x.h*y.l,d=x.h*y.h;
    return {dn(std::min({a,b,c,d})),up(std::max({a,b,c,d}))};
}
static inline Ball reciprocal(Ball x) {
    need(x.l>0 || x.h<0);
    return {dn(1/x.h),up(1/x.l)};
}
