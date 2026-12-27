// Prices and derivatives on a grounded fork.  See fork-contact.md.
// Build with -std=c++17 -O3 -fPIC -shared -fno-fast-math -ffp-contract=off.
#include <cmath>
#include <cassert>
#include <cfloat>
#include <cfenv>
#include <vector>
#include <algorithm>
#ifdef NDEBUG
#error Assertions are part of the proof
#endif
using namespace std;
using R = __float128;
static_assert(__FLT128_MANT_DIG__==113);
static_assert(LDBL_MANT_DIG>=64 && LDBL_MAX_EXP>=16384 && DBL_MANT_DIG==53);
constexpr int cap=1024, core=272, side=336, last=core+side, endpt=last+side;
struct Node {
    R p, w, z=0, sh, C, T;
    int deg=0, a[3];
    int mark=-1;
};
struct Arc {
    R F,S;
    int from,edge,prev=-1,extra=-1;
    double wpart, ppart, zpart, first, second;
};
struct Grad { double p=0,w=0,z=0; };
struct Fork {
    int n,b,m,h;
    Node v[cap];
    Arc d[2*cap];
    R mu;
    vector<R> price;
    vector<Grad> table;
    bool deriv;
    Fork(int n_,int b_,int m_,const int* marks,const R* x,bool g):
      n(n_),b(b_),m(m_),h(m+5),price(h+2*b+n+3),deriv(g) {
        assert(b<=n && n+3<=cap);
        if (deriv) table.resize((h+2*b)*(n+3));
        v[0].p=1;
        for(int i=1;i<=n+2;i++){
            int j=i<=n?i-1:0;
            if (i<=n){
                v[i].p=v[j].p*x[h+2*j+1]; v[i].w=v[j].p*x[h+2*j];
            } else {
                v[i].p=x[1+2*(i-n-1)]; v[i].w=x[2+2*(i-n-1)];
            }
            int a=2*i;
            d[a].from=i; d[a^1].from=j;
            d[a].edge=d[a^1].edge=i;
            v[j].a[v[j].deg++]=a; v[i].a[v[i].deg++]=a^1;
        }
        for(int i=0;i<m;i++){
            int j=marks[i]; if (j<0) j=n-j;
            v[j].mark=i; v[j].z=v[j].p*x[5+i];
        }
        for(int a=2;a<2*(n+3);a++){
            Node &u=v[d[a].from];
            for(int j=0;j<u.deg;j++)if(u.a[j]!=(a^1))
                (d[a].prev<0?d[a].prev:d[a].extra)=u.a[j];
        }
    }
    void arc(int a){
        Arc &e=d[a]; const Node &u=v[e.from];
        R w=v[e.edge].w;
        R f=u.sh+u.z;
        if(e.prev>=0) f+=d[e.prev].S;
        if(e.extra>=0) f+=d[e.extra].S;
        e.F=f; R l=w/(w+f);
        e.S=f*l;
        if(deriv){
            e.wpart=f/(w+f);
            e.ppart=(u.z-u.sh)/f;
            e.zpart=u.z/f;
            e.first=e.prev<0?0:d[e.prev].S/f;
            e.second=e.extra<0?0:d[e.extra].S/f;
        }
    }
    // t is the coefficient of the log of the incoming conductance S.
    // Replace the first step by log F when exclude is true.
    void flow(Grad* g,int a,double t,bool exclude=false) const {
        while(a>=0 && abs(t)>1e-32) {
            const Arc &e=d[a];
            if (!exclude) {
                g[e.edge].w+=t*e.wpart;
                t*= (double)(v[e.edge].w/(v[e.edge].w+e.F));
            }
            exclude=false;
            g[e.from].p+=t*e.ppart;
            if(v[e.from].mark>=0)g[e.from].z+=t*e.zpart;
            if(e.extra>=0) flow(g,e.extra,t*e.second);
            t*=e.first;
            a=e.prev;
        }
    }
    Grad* row(int r) {return table.data()+(n+3)*r;}
    void vertex(int r,int i,bool singleton){
        const auto &u=v[i];
        R value=singleton?mu/u.T:mu*u.C/(u.T*u.p);
        price[r]+=value;
        if(!deriv || value<1e-32L)return;
        Grad* g=row(r);
        R mult=singleton?-value:value*(u.sh/u.T);
        R base=singleton?u.T:u.C;
        g[i].p+=singleton?value*((u.sh-u.z)/u.T)
                         :mult*(u.z/u.C)-value*(u.C/u.T);
        if(u.mark>=0)g[i].z+=mult*(u.z/base);
        for(int j=0;j<u.deg;j++){
            int a=u.a[j];
            flow(g,a,(double)(mult*(d[a].S/base)));
        }
    }
    void edge(int r,int i) {
        R w=v[i].w, l=d[2*i].F, t=d[2*i+1].F;
        R s=l*t/(l+t), value=mu/(w+s);
        price[r]+=value;
        if(!deriv || value<1e-32L)return;
        Grad* g=row(r);
        g[i].w-=value*(w/(w+s));
        R other=-value*(s/(w+s));
        flow(g,2*i,other*(t/(l+t)),true);
        flow(g,2*i+1,other*(l/(l+t)),true);
    }
    void point(R s) {
        mu=0.0749830093483295516111465357669422208760Q*s;
        for(int i=0;i<=n+2;i++)v[i].sh=s*s/v[i].p;
        for(int i=n+2;i>0;i--)arc(2*i);
        for(int i=1;i<=n+2;i++)arc(2*i+1);
        for(int i=0;i<=n+2;i++){
            Node &u=v[i];
            u.C=u.z;
            for(int j=0;j<u.deg;j++)u.C+=d[u.a[j]].S;
            u.T=u.C+u.sh;
            if(i<=b || i>n){
                price[h+2*b+i]+=mu/u.T;
                if(u.mark>=0)vertex(5+u.mark,i,true);
            }
        }
        vertex(0,0,false);
        for(int j=0;j<2;j++) {
            vertex(1+2*j,n+1+j,false);
            edge(2+2*j,n+1+j);
        }
        for(int i=1;i<=b;i++){
            edge(h+2*(i-1),i);
            vertex(h+2*(i-1)+1,i,false);
        }
    }
    void run(const R* x,R* out,double* jac) {
        R s=1;
        for(int i=0;i<=650;i++){point(s);s=(s*9)/8;}
        s=1;
        for(int i=1;i<=3000;i++){s=(s*8)/9;point(s);}
        for(size_t i=0;i<price.size();i++) out[i]=price[i]-x[0];
        if(!deriv)return;
        for(int i=0;i<h+2*b;i++){
            Grad *g=row(i);
            auto q=jac+(h+2*n)*i;
            q[0]=-1;
            for(int j=0;j<2;j++){
                q[1+2*j]=g[n+1+j].p; q[2+2*j]=g[n+1+j].w;
            }
            for(int j=0;j<=n+2;j++)if(v[j].mark>=0)
                q[5+v[j].mark]=g[j].z/x[5+v[j].mark];
            double sum=0;
            for(int j=n;j>=1;j--){
                int k=h+2*(j-1);
                sum+=g[j].p;
                q[k]=g[j].w; q[k+1]=sum;
                sum+=g[j].w;
            }
        }
    }
};

extern "C" void contact(int n, int b, int m, int *marks,
                        const double *hi, const double *lo,
                        double *values, double *jac) {
    assert(fegetround()==FE_TONEAREST);
    int h=5+m;
    vector<R> x(h+2*n), out(h+2*b+n+3);
    for(size_t j=0;j<x.size();++j) x[j]=R(hi[j])+R(lo[j]);
    Fork f(n,b,m,marks,x.data(),jac!=nullptr);
    f.run(x.data(),out.data(),jac);
    for(size_t j=0;j<out.size();++j) values[j]=out[j];
}
// Propose an infinite right inverse from the first core+1 pairs of
// block rows of a finite inverse. Only the tests below use it.
extern "C" double product(int h, const double *jac, const double *v) {
    const int n=h+2*334, k=h+2*core, cut=h+2*(core-55);
    const int rows=h+2*endpt, cols=n+2*(endpt-core);
    vector<double> w(rows*cols), r(cols);
    double qsum=0;
    for(int i=0;i<rows;i++){
        const int s=i<k?0:2*((i-k)/2);
        const double *src=v+(i-s)*n;
        double *dest=w.data()+i*cols;
        copy_n(src,cut,dest); copy_n(src+cut,n-cut,dest+cut+s);
        double a=0;
        for(int j=0;j<cols;j++)a+=abs(dest[j]);
        assert(a<9900);
        if(i==0) assert(a<1.001);
        if(i>=5 && i<h) assert(a<1950);
        if(i>=h && (i-h)%2==1) qsum+=a;
    }
    assert(qsum<520000);
    double worst=0;
    for(int i=0;i<h+2*last+2;i++){
        // Last two tests stand for all further translates.
        bool translated=i>=h+2*last;
        int z=translated?i-2:i;
        fill(r.begin(),r.end(),0.);
        r[z]=-1.;
        double a=0;
        for(int j=0;j<rows;j++){
            if(translated && j>0 && j<k)continue;
            double x=jac[z*rows+j];
            a+=abs(x);
            if(abs(x)<1e-12)continue;
            const double *p=w.data()+j*cols;
            for(int u=0;u<cols;u++)r[u]+=x*p[u];
        }
        assert(a<20);
        double res=0;
        for(double x:r)res+=abs(x);
        assert(res<.01);
        worst=max(worst,res);
    }
    return worst;
}
