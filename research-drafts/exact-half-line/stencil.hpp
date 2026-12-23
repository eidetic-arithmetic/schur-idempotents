// Signed enclosures and log-frequency bounds of stencil.tex.
// Use C++17, binary64, round to nearest, -fno-fast-math -ffp-contract=off.
#ifndef SCHUR_STENCIL_HPP
#define SCHUR_STENCIL_HPP

#include <algorithm>
#include <array>
#include <cfloat>
#include <cfenv>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace stencil {
using std::min;
using std::max;
using std::abs;
using std::vector;
static_assert(FLT_RADIX==2 && FLT_EVAL_METHOD==0 && DBL_MANT_DIG==53);
static_assert(std::numeric_limits<double>::is_iec559);
inline void require(bool b,const char* why) {
    if(!b) throw std::runtime_error(why);
}
inline void begin_check() {
    require(std::fegetround()==FE_TONEAREST,"rounding mode");
    std::feclearexcept(FE_ALL_EXCEPT);
}
inline void end_check() {
    require(!std::fetestexcept(FE_INVALID | FE_OVERFLOW | FE_DIVBYZERO),
            "floating point exception");
}

// The guard covers roundoff in the operation, the guard and the addition.
// The absolute part also covers subnormals.
inline double guard(double a) {return abs(a)*0x1p-51+0x1p-990;}
inline double down(double a) {return a-guard(a);}
inline double up(double a) {return a+guard(a);}
struct I {
    double l=0,h=0;
    I()=default;
    I(double v) : l(v),h(v) {}
    I(double a,double b) : l(a),h(b) {}
    double mid() const {return (l+h)*0.5;}
    double mag() const {return max(-l,h);}
};
inline I widen(double x) {return {down(x),up(x)};}
inline I operator-(I a) {return {-a.h,-a.l};}
inline I operator+(I a,I b) {return {down(a.l+b.l),up(a.h+b.h)};}
inline I operator-(I a,I b) {return {down(a.l-b.h),up(a.h-b.l)};}
inline I operator*(I a,I b) {
    double p=a.l*b.l,q=a.h*b.l,r=a.l*b.h,s=a.h*b.h;
    return {down(min(min(p,q),min(r,s))),up(max(max(p,q),max(r,s)))};
}
inline I operator/(I a,I b) {
    require(b.l>0,"division by nonpositive interval");
    return a*I(down(1/b.h),up(1/b.l));
}
inline I pos(I a) {return {max(a.l,0.),max(a.h,0.)};}
inline I abs(I a) {return {max(max(a.l,-a.h),0.),a.mag()};}
inline I sq(I a) {
    I b=abs(a);
    return {max(0.,down(b.l*b.l)),up(b.h*b.h)};
}
inline I root(I a) {
    require(a.h>=0,"negative square root");
    return {max(0.,down(std::sqrt(max(0.,a.l)))),up(std::sqrt(a.h))};
}
inline I inflate(I a,double err) {return a+I(-err,err);}
inline I hull(I a,I b) {return {min(a.l,b.l),max(a.h,b.h)};}

// Faster special cases for quantities known to be nonnegative.
inline I times(I a,I b) {return {max(0.,down(max(0.,a.l)*max(0.,b.l))),up(a.h*b.h)};}
inline I plus(I a,I b) {return {max(0.,down(a.l+b.l)),up(a.h+b.h)};}
inline I ratio(I a,I b) {
    require(b.l>0,"positive quotient");
    return {max(0.,down(a.l/b.h)),up(a.h/b.l)};
}
inline I reciprocal(I a) {return ratio(1,a);}

#ifdef SCHUR_WIDE
constexpr int octaves=96, order=96;
constexpr double integral_error=0x1p-90, interpolation_error=2e-17;
#else
constexpr int octaves=72, order=12;
constexpr double integral_error=0x1p-66, interpolation_error=5e-12;
#endif
constexpr int step=7, radius=step*octaves;
constexpr int size=2*radius+1;
// Logarithmic quadrature for 2 du/pi. The caller supplies the scale
// of the grid if it is different from 1.
inline I factor() {return widen(0.063038742900757598);}
inline I node(int k) {
    constexpr double y[7]={1.,1.10408951367381234,1.21901365420447544,
        1.34590019263235613,1.48599428913694842,1.64067071201527586,
        1.81144732852781334};
    int j=(k%7+7)%7;
    return widen(std::ldexp(y[j],(k-j)/7));
}
inline I integral(I sum,double scale=1) {
    // For integrands bounded by scale times min(1,u^-2)
    // throughout the sector, and a grid scale in [1/16,16].
    return inflate(sum,up(scale*integral_error));
}

// The j-th entry is an enclosure at a log-grid node. The bound
// applies to the intervals between nodes with order-1 neighbors to spare
// on each side. Restrict the range here only after bounding the tails.
inline double supremum(vector<I> a,double sector) {
    require(a.size()>=2*order && sector>=0,"stencil size");
    I total=I(interpolation_error)*sector;
    I coefficient=1;
    int n=int(a.size());
    for(int k=0;k<order;++k) {
        double peak=0;
        for(int j=0;j<n;++j) peak=max(peak,a[j].mag());
        total=total+coefficient*peak;
        if(k==order-1) break;
        n-=2;
        for(int j=0;j<n;++j)
            a[j]=(a[j]-a[j+1]+(a[j+2]-a[j+1]))*0.25;
        coefficient=coefficient*(2*k+1)/(2*k+2);
    }
    return total.h;
}

} // namespace stencil
#endif
