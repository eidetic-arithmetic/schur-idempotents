// Positive first derivatives on the collapsed path. See fork-limit.tex.
// The adjacent sweeps implement the same moments as fork-kernel.cpp.
#include <cassert>
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <vector>
using namespace std;
#ifdef NDEBUG
#error Assertions are needed
#endif
static_assert(LDBL_MANT_DIG>=64 && LDBL_MAX_EXP>=16384 && DBL_MANT_DIG==53);
using Real=long double;

struct Site {
    Real p,w,z,u,c,L,R,left,right,trans;
};
template<typename T> void gradients(int n,int t,const T *v,const T *e,double *jac) {
    assert(fegetround()==FE_TONEAREST);
    assert(n>t && n<960 && t<620);
    int width=3*n;
    vector<Site> a(n);
    a[0].p=v[0]*.5L; a[0].w=2*v[1]; a[1].p=1;
    for(int i=1;i<n-1;i++){
        a[i].w=v[2*i]*a[i].p;
        a[i+1].p=v[2*i+1]*a[i].p;
    }
    for(int i=0;i<n;i++)a[i].z=a[i].p*e[i];
    auto point=[&](Real s){
        Real mu=0.0749830093483295516111465357669422208760L*s;
        for(int i=0;i<n;i++){
            auto &x=a[i];
            x.u=s*s/x.p;
            if(i>0) x.L=a[i-1].w*a[i-1].left;
            Real y=x.L+x.z+x.u;
            x.left=y/(x.w+y);
        }

        for(int i=n-2;i>=0;i--){
            auto &x=a[i],&y=a[i+1];
            Real h=y.u+y.z+y.R;
            x.right=h/(x.w+h);
            x.trans=x.w/(x.w+h);
            x.R=x.right*x.w;
        }
        for(int i=0;i<t;i++){
            auto &x=a[i],&y=a[i+1];
            Real l=x.L+x.u+x.z, r=y.R+y.u+y.z, c=x.L+x.z+x.R;
            Real f=l*r/(l+r), g=1/(c+x.u), h=x.left/(r+x.w*x.left);
            Real w=x.w/(x.w+f);
            int k=i*3;
            double *P=jac+k*width, *Z=P+width,*W=Z+width;
            Real a0=mu*g*g*x.u,a1=-mu*g*g*x.p,a2=-mu*h*h*x.w;
            P[k]-=mu*(c*g)*(c*g);
            P[k+1]+=a0*x.p;
            Z[k+1]+=a1*x.p;
            P[k+2]+=a0*x.w*x.right*x.right;
            Z[k+2]+=a1*x.w*x.right*x.right;
            W[k+2]-=mu*w*w;
            for(int j=i+1;j<n;j++){
                const auto &u=a[j];
                Real f2=a[j-1].trans*a[j-1].trans;
                a0*=f2; a1*=f2;
                if(j>i+1)a2*=f2;
                const Real r[3]={a0,a1,a2};
                Real q=u.w*u.right*u.right;
                for(int d=0;d<3;d++){
                    double *out=P+width*d+3*j;
                    out[0]-=r[d]*u.u;
                    out[1]+=r[d]*u.p;
                    out[2]+=r[d]*q;
                }
                if(a0-a1-a2<1.e-120L)break;
            }
        }
    };
    Real s=1;
    for(int i=0;i<=650;i++){point(s);s=s*9/8;}
    s=1;
    for(int i=0;i<3000;i++){s=s*8/9;point(s);}
    for(int i=0;i<3*t;i++){
        double *p=jac+i*width;
        for(int j=i+1;j<3*t;j++)jac[j*width+i]=p[j];
        Real h=i%3==2?a[i/3].w:a[i/3].p;
        for(int j=0;j<width;j++)p[j]/=h;
    }
}

extern "C" void derivative(int n,int t,const double *v,const double *e,double *jac) {
    gradients(n,t,v,e,jac);
}

extern "C" void derivative_contact(int n,int t,const Real *v,const Real *e,double *jac) {
    gradients(n,t,v,e,jac);
}
