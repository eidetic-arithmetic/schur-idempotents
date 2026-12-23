// Higher-precision accumulation for nearly cancelling values.
// C++17, binary64 plus long double with at least 64 significand bits.
#ifndef SCHUR_FINE_HPP
#define SCHUR_FINE_HPP
#include "response.hpp"

namespace fine {
using namespace response;
using Real=long double;
static_assert(LDBL_MANT_DIG>=64 && LDBL_MAX_EXP>=1024 && radius==672);
inline Real guard(Real x) {return std::abs(x)*0x1p-62L+0x1p-970L;}
struct F {
    Real l=0,h=0;
    F()=default;
    F(Real x):l(x),h(x) {}
    F(Real a,Real b):l(a),h(b) {}
    I outer() const {
        require(std::isfinite(l) && std::isfinite(h) && l<=h,"fine value");
        return I(down(double(l)),up(double(h)));
    }
};
inline F enclose(Real a,Real b) {return {a-guard(a),b+guard(b)};}
inline F widen_f(Real a) {return enclose(a,a);}
inline F operator+(F a,F b) {return enclose(a.l+b.l,a.h+b.h);}
inline F operator-(F a,F b) {return enclose(a.l-b.h,a.h-b.l);}
inline F operator*(F a,F b) {
    if(a.l>=0 && b.l>=0) return enclose(a.l*b.l,a.h*b.h);
    Real x=a.l*b.l,y=a.l*b.h,z=a.h*b.l,t=a.h*b.h;
    return enclose(min(min(x,y),min(z,t)),max(max(x,y),max(z,t)));
}
inline F operator/(F a,F b) {
    require(b.l>0 && a.l>=0,"fine positive quotient");
    return enclose(a.l/b.h,a.h/b.l);
}
inline F sum(vector<F>& v) {
    for(int n=int(v.size());n>1;n=(n+1)/2) {
        for(int j=0;j<n/2;++j) v[j]=v[2*j]+v[2*j+1];
        if(n%2) v[n/2]=v[n-1];
    }
    return v.front();
}
inline F mesh(int k) {
    constexpr Real x[]={1.L,1.1040895136738123376495054L,
        1.2190136542044754409116910L,1.3459001926323561319428326L,
        1.4859942891369484247998533L,1.6406707120152758623405694L,
        1.8114473285278133431883457L};
    int j=(k%7+7)%7;
    return widen_f(std::ldexp(x[j],(k-j)/7));
}
struct SignalF {
    F v,q;
    SignalF(const Cap& a,F s) {
        F z=s*s;
        for(const auto& j:a.atoms) {
            F p=z/(z+j.mu2);
            F x=p*j.w;
            v=v+x;
            q=q+p*x;
        }
    }
};
inline F integral_f(vector<F>& terms,Real constant) {
    Real e=0x1p-90L*constant;
    return sum(terms)*widen_f(.063038742900757598113273266L)+F(-e,e);
}
struct Value {
    F intercept,coefficient,slope,dmass;
    // E - t M - (L_i-t c_i-beta_i) - b(t+beta_j) for ordinary links.
    // t + beta_i - (E-t M)/2 at a central choice, before gain correction.
    I base(double t) const {return (intercept+coefficient*t).outer();}
    I linear(double t) const {return (slope-dmass*t).outer();}
    void evaluate(const Grid& w,const Trial& y,const Chart& u) {
        int d=y.d;
        const Point& p=y.x;
        vector<F> t(d+1),l(d+1),q(d+1),g(d+3),dot(d+3);
        vector<F> a(count),e(count),z(count);
        for(int j=0;j<=d;++j) {
            g[j]=p[j];
            dot[j]=F(u.slope[j])*p[j];
        }
        F mass=sum(g);
        dmass=sum(dot)+w.b;
        for(int i=0;i<count;++i) {
            F b=mesh(i-radius);
            F s[2]={b,b/w.b};
            SignalF A(w.i.A,b),B(w.i.B,b),C(w.j.B,s[1]);
            const SignalF& U=w.central?B:A;
            F leaf=w.i.leaf;
            a[i]=2*b*(leaf+A.q+B.q)/(b*b+leaf+A.v+B.v);
            t[0]=b+F(p[0])/b+U.v/b;
            t[d]=s[1]+F(p[d])/b+C.v/s[1];
            for(int j=1;j<d;++j) t[j]=b/p[j];
            l[0]=1/t[0]; q[d]=1/t[d];
            for(int j=1;j<=d;++j) {
                l[j]=1/(t[j]+l[j-1]);
                q[d-j]=1/(t[d-j]+q[d-j+1]);
            }
            g[0]=q[0]*(F(p[0])/b);
            g[d]=l[d]*(F(p[d])/b);
            for(int j=1;j<d;++j) {
                F tot=l[j-1]+q[j+1];
                g[j]=tot/(t[j]+tot);
            }
            g[d+1]=q[0]*(F(p[0])/b+2*U.q/b+q[1]);
            g[d+2]=l[d]*(F(p[d])/b+2*C.q/s[1]+l[d-1]);
            for(int j=0;j<=d;++j) dot[j]=g[j]*u.slope[j];
            dot[d+1]=0; dot[d+2]=g[d+2];
            e[i]=b*sum(g); z[i]=b*sum(dot);
        }
        F E=integral_f(e,500*(d+3));
        if(w.central) {
            intercept=F(w.i.beta)-.5*E;
            coefficient=1+.5*mass;
        } else {
            F L=integral_f(a,10000),J=F(w.b)*w.j.beta;
            intercept=E-L+w.i.beta-J;
            coefficient=F(w.i.leaf)-mass-w.b;
            slope=integral_f(z,1000*(d+3))-J;
        }
    }
};
} // namespace fine
#endif
