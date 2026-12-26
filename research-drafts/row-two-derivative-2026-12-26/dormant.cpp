// Uniform stationarity and singleton costs. See dormant.tex.
// g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off dormant.cpp -o dormant
// xz -dc dormant.dat.xz | ./dormant
// Optional integer arguments select particular k, with -1,-2 for the
// short fork, 0 for the bare long fork, 432 for the infinite family.
#include <algorithm>
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <ctime>
#include <iostream>
#include <iomanip>
#include <map>
#include <sstream>
#include <stdexcept>
#include <vector>

using std::vector;
using std::min;
using std::max;
using std::cout;
using std::endl;
using I = std::int64_t;
using L = long double;
static_assert(FLT_RADIX==2 && FLT_EVAL_METHOD==0);
static_assert(DBL_MANT_DIG>=53 && LDBL_MANT_DIG>=64 && LDBL_MAX_EXP>=16384);

void need(bool b,const char* reason="bound") {
    if(!b) throw std::runtime_error(reason);
}

// Operations below are on nonnegative intervals. Subtraction is
// subtraction with positive part. The tiny terms cover subnormals.
template<class T> constexpr T eps = sizeof(T)==8 ? 0x1p-50 : 0x1p-61L;
template<class T> constexpr T tiny = sizeof(T)==8 ? 1e-290 : 1e-1000L;
template<class T> inline T lo(T a) { return max(T(0),(a-tiny<T>)*(1-eps<T>)); }
template<class T> inline T hi(T a) { return (a+tiny<T>)*(1+eps<T>); }
template<class T> struct Box {
    T l=0,h=0;
    Box() = default;
    Box(T v) : l(v), h(v) {}
    Box(T a,T b) : l(a), h(b) {}
    Box operator+(Box b) const {return {lo(l+b.l),hi(h+b.h)};}
    Box operator*(Box b) const {return {lo(l*b.l),hi(h*b.h)};}
    Box operator/(Box b) const {return {lo(l/b.h),hi(h/b.l)};}
    Box minus(Box b) const {return {lo(l-b.h),hi(max(T(0),h-b.l))};}
};
using X = Box<L>;
using D = Box<double>;
constexpr I S=1000000000000000LL;
constexpr int P=192, R=240, K=P+R, First=110;
const X one(1);
const X chi=one+one/X(25000); // encloses change from root through entire chart
const X err=one/X(50000000);  // slightly more than log-radius 1e-8 times 1.01

struct Profile {
    I s;
    vector<I> r,arms;
    I a,b,leaf;
};
std::map<int,Profile> table;

void read() {
    std::string line;
    while(std::getline(std::cin,line)) {
        std::istringstream in(line);
        int k;
        Profile d{};
        need(bool(in>>k>>d.s),"record");
        need(d.s>1277300000000000LL && d.s<1278300000000000LL,"price");
        int n=k==1000 ? 2*P : 2*std::abs(k)+P;
        d.r.resize(n);
        d.arms.resize(k==1000 ? 0 : k<0 ? 4 : 6);
        for(auto& v:d.r) need(bool(in>>v));
        for(auto& v:d.arms) need(bool(in>>v));
        if(k) need(bool(in>>d.leaf));
        need(bool(in>>d.a>>d.b));
        need(d.a>0 && d.a<S && d.b>0 && d.b<S);
        for(I v:d.r) need(v>0 && v<2*S);
        need(table.emplace(k,d).second);
    }
}
I geom(const Profile& p,int i,bool after) {
    return bool(i%2)!=after ? p.a : p.b;
}
Profile profile(int k) {
    if(k<First) return table.at(k);
    Profile d=table.at(0);
    const auto& g=table.at(1000);
    d.leaf=g.leaf;
    for(int i=1;i<=2*k+P;++i) {
        int j=i-2*k;
        if(i<=P) {
            if(j>-P) d.r[i-1]+=g.r[P+j-1]-geom(d,i,false);
        } else {
            d.r.push_back(j<=-P ? geom(d,i,false) : g.r[P+j-1]);
        }
    }
    return d;
}

struct Vertex {
    int par;
    X y;
    bool test,dual;
    int wt=1; // weights 2,3 encode 6/5,12/5 respectively
};
struct Chart {
    int n,mark;  // last spine index and local mark index (-1 for none)
    bool open;
    vector<Vertex> v;
    vector<vector<int>> child;
    void push(int j,X y,bool test,bool dual,int wt=1) {
        int i=v.size();
        need(y.l>1e-166L && y.h<100,"range");
        v.push_back({j,y,test,dual,wt});
        child.emplace_back();
        if(j>=0) child[j].push_back(i);
    }
};

// Local coordinates are 0,...,n. An open left boundary supplies a
// message on edge 0--1. All charts have an open right boundary.
Chart chart(const Profile& p,int k,int start,int end,int a,int b) {
    int m=2*std::abs(k);
    bool open=start>0;
    bool mark=k && start<m && end>m;
    Chart z{end-start,mark ? m-start : -1,open,{},{}};
    X y(1);
    for(int j=start;j<=end;++j) {
        if(j>start) y=y*(X(p.r[j-1])/X(S));
        z.push(j-start-1,y,a<=j && j<=b,k && j>m && j%2==0);
    }
    if(!open) {
        int i=0;
        for(I q:p.arms) {
            int parent=(i==0 || i==2) ? 0 : int(z.v.size())-1;
            z.push(parent,z.v[parent].y*(X(q)/X(S)),true,k<0 && i%2==1,
                   i==5 && (k==8 || k==9) ? 2 : 1);
            ++i;
        }
    }
    if(mark) z.push(z.mark,z.v[z.mark].y*(X(p.leaf)/X(S)),true,false,3);
    need(z.v.size()<=1600 && end>=b+R && (!open || a>=start+R));
    return z;
}

vector<Chart> pieces(Profile& p,int k) {
    vector<Chart> out;
    int t=int(p.r.size());
    for(int j=t+1;j<=t+2*R+4;++j) p.r.push_back(geom(p,j,k!=0));
    if(k<K) {
        out.push_back(chart(p,k,0,t+2*R+2,0,t+R+1));
    } else {
        out.push_back(chart(p,k,0,P+2*R,0,K));
        out.push_back(chart(p,k,P,t+2*R+2,K,t+R+1));
        // For the two pure middle sites use a second free pair.
        Profile w=p;
        w.r.insert(w.r.begin()+K,{p.a,p.b});
        out.push_back(chart(w,k+1,P,P+2*R+2,K,K+1));
    }
    // Pure tail. The starting index has the parity with bounded left history.
    int o=t+(k!=0);
    out.push_back(chart(p,k,o,o+2*R+2,o+R,o+R+1));
    return out;
}
void local_bounds(const Profile& p,int k) {
    // Strict bounds include ratio perturbations in the box.
    vector<X> f;
    for(I raw:p.r) {
        X y=X(raw)/X(S);
        need(y.l>0.70L && y.h<1.100L,"spine ratio");
        f.push_back(y*(one+err));
    }
    int n=int(f.size());
    for(int start=0;start+64<=n;++start) {
        X a(1),b(1),s(0),t(0);
        for(int j=0;j<64;++j) {
            s=s+a;
            t=t+b;
            a=a*f[start+j];
            b=b*f[start+63-j];
            need(a.h<3 && b.h<3,"rise");
        }
        need(a.h*128<1 && s.h<21 && t.h<21,"attenuation");
    }
    for(I raw:p.arms) need(raw>3*S/10 && raw<8*S/10,"arm ratio");
    if(k) need(p.leaf>14*S/100 && p.leaf<20*S/100,"leaf ratio");
}

// Prices at the center and upper bounds on costs of singleton rows.
// A Stieltjes integral is sampled on powers of 5/4.
struct LogTest {
    L residual=0, slack=1;
    void run(const Chart& z,const Profile& p) {
        const int n=z.v.size();
        vector<X> q(n),sum(n),back(n),g(n),dual(n);
        L m=100;
        for(auto& v:z.v) if(v.test) m=min(m,v.y.l);
        X rate=X(5)/X(4), u=one;
        while(u.h>m*1e-25L) u=u/rate;
        X start=u;
        need(hi(start.h/m)<1e-24L);
        // outward enclosures of the constant 2 log(5/4)/pi
        const X w(0.142057596842945920L,0.142057596842945923L);
        while(u.l<1e24L) {
            for(int i=n-1;i>=0;--i) {
                q[i]=u/z.v[i].y;
                X a;
                for(int j:z.child[i]) a=a+sum[j];
                sum[i]=one/(q[i]+a);
                if(i==z.n) sum[i].l=0;
            }
            for(int i=0;i<n;++i) {
                auto& v=z.v[i];
                X a;
                if(i) {
                    int j=v.par;
                    if(z.open && j==0) {
                        a=one/q[0];
                        a.l=lo(a.l/2048);
                    } else {
                        X b=q[j]+back[j];
                        for(int k:z.child[j]) if(k!=i) b=b+sum[k];
                        a=one/b;
                    }
                    back[i]=a;
                }
                if(!v.test) continue;
                for(int j:z.child[i]) a=a+sum[j];
                X f=one/(q[i]+a);
                g[i]=g[i]+q[i]*(a*f);
                if(v.dual) dual[i]=dual[i]+f;
            }
            u=u*rate;
        }
        need(u.l>1e23L);
        X price=X(p.s)/X(S);
        for(int i=0;i<n;++i) if(z.v[i].test) {
            X r=g[i]*w;
            L e=max(hi(price.h-r.l),hi(r.h-price.l));
            residual=max(residual,e);
            if(!(e<3.9e-13L)) cout<<"price at "<<i<<" : "<<(double)e<<endl;
            need(e<3.9e-13L,"price residual");
            if(z.v[i].dual) {
                L s=lo(price.l-(dual[i]*w*chi).h);
                slack=min(slack,s);
                if(!(s>1e-6L)) cout<<"dual at "<<i<<" : "<<(double)s<<endl;
                need(s>1e-6L,"singleton");
            }
        }
    }
};

// K uses elementary integral enclosures over frequency intervals.
D dbl(X x) { return {lo(double(x.l)), hi(double(x.h))}; }
struct Msg {
    D m,d;      // message and 1 minus its log-frequency derivative (of log m)
    double v;   // upper bound for |d-1|
    double loss, all;
};
const D unit(1);
const double large=20000.;

struct Margin {
    double margin=1.;
    int mesh=128;
    Msg send(D q,D weight,int cnt,const Msg* a[]) {
        D s=q;
        for(int i=0;i<cnt;++i) s=s+a[i]->m;
        D m=unit/s;
        D d(0);
        double loss=0;
        for(int i=0;i<cnt;++i) {
            D b=q;
            for(int j=0;j<cnt;++j) if(j!=i) b=b+a[j]->m;
            D r=a[i]->m;
            D c(lo(r.l/hi(b.h+r.l)),min(1.,hi(r.h/lo(b.l+r.h))));
            d=d+c*a[i]->d;
            loss=hi(loss+hi(c.h*a[i]->all));
        }
        d=D(2).minus(d);
        d.h=min(d.h,2.);
        double v=min(1.,hi(max(1.-d.l,d.h-1.)));
        return {m,d,v,loss,hi(loss+hi(v*weight.h))};
    }
    static D z(double t) {
        D p=unit+D(t);
        return (D(t)/p)/p;
    }
    void run(const Chart& a) {
        int n=a.v.size();
        vector<D> y(n),weight(n),q(n);
        vector<double> pos(n),neg(n);
        vector<Msg> left(n),right(n);
        double floor=100.;
        for(int i=0;i<n;++i) {
            y[i]=dbl(a.v[i].y);
            if(a.v[i].test) floor=min(floor,y[i].l);
            y[i]={lo(y[i].l/hi(double(chi.h))),hi(y[i].h*hi(double(chi.h)))};
            weight[i]=a.v[i].wt==1 ? unit : D(a.v[i].wt==2 ? 6 : 12)/D(5);
        }
        // Work upwards from a small multiple of the minimum tested mass.
        D h=unit/D(mesh),rate=unit+h,u=D(floor)/D(100000000000.);
        need(hi(u.h/floor)<1.1e-11);
        const Msg* args[4];
        const D w=D(0.6366197723675812,0.6366197723675815)*h;
        while(u.l<1e12) {
            D top=u*rate;
            D range(u.l,top.h);
            D volume=u*w;
            for(int i=n-1;i>0;--i) {
                q[i]=range/y[i];
                if(i==a.n) {
                    right[i]={{0,hi(1./q[i].l)},{0,2},1.,large,large};
                } else {
                    int r=0;
                    for(int j:a.child[i]) args[r++]=&right[j];
                    right[i]=send(q[i],weight[i],r,args);
                }
            }
            q[0]=range/y[0];
            for(int i=1;i<n;++i) {
                int p=a.v[i].par;
                if(a.open && !p) {
                    D m=unit/q[0];
                    m.l=lo(m.l/2048.);
                    left[i]={m,{0,2},1.,large,large};
                } else {
                    int r=0;
                    if(p) args[r++]=&left[p];
                    for(int j:a.child[p]) if(j!=i) args[r++]=&right[j];
                    left[i]=send(q[p],weight[i],r,args);
                }
                if(!a.v[i].test) continue;
                const auto& A=left[i];
                const auto& B=right[i];
                D v=A.m*B.m;
                D l=z(v.l),r=z(v.h);
                D density(min(l.l,r.l),v.l<=1 && v.h>=1 ? .25 : max(l.h,r.h));
                D t=(volume/y[i])*density;
                double cost=hi(hi(A.loss*B.v)+hi(B.loss*A.v));
                double g=0.;
                if(A.d.l>=1 && B.d.l>=1) {
                    g=lo(lo(A.d.l-1)*lo(B.d.l-1));
                } else if(A.d.h<=1 && B.d.h<=1) {
                    g=lo(lo(1-A.d.h)*lo(1-B.d.h));
                } else {
                    cost=hi(cost+hi(weight[i].h*hi(A.v*B.v)));
                }
                pos[i]=lo(pos[i]+lo(t.l*lo(weight[i].l*g)));
                neg[i]=hi(neg[i]+hi(t.h*cost));
            }
            u=top;
        }
        for(int i=1;i<n;++i) if(a.v[i].test) {
            double d=pos[i]-neg[i];
            if(!(d>0.0095)) cout<<"margin at "<<i<<" : "<<pos[i]<<" - "<<neg[i]<<" = "<<d<<endl;
            need(d>0.0095,"dominance");
            margin=min(margin,d);
        }
    }
};

void run(int k) {
    std::feclearexcept(FE_ALL_EXCEPT);
    auto p=profile(k);
    auto proof=pieces(p,k);
    local_bounds(p,k);
    LogTest test;
    for(auto& z:proof) test.run(z,p);
    Margin c;
    if(k>=22)c.mesh=40;
    for(auto& z:proof) c.run(z);
    need(!std::fetestexcept(FE_OVERFLOW|FE_INVALID|FE_DIVBYZERO),"arithmetic");
    cout<<"case "<<k<<" residual "<<(double)test.residual
        <<" margin "<<c.margin<<" slack "<<(double)test.slack<<" seconds "<<std::clock()/double(CLOCKS_PER_SEC)<<endl;
}
#ifndef DORMANT_LIBRARY
int main(int argc,char** argv) {
    need(std::fegetround()==FE_TONEAREST);
    read();
    if(argc>1) for(int i=1;i<argc;++i) run(std::stoi(argv[i]));
    else {
        for(int i=-2;i<=0;++i) run(i);
        for(int i=8;i<=K;++i) run(i);
    }
    cout<<"Verified"<<endl;
}
#endif
