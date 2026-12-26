// Exclusion of periods two, three and four. See ray-periods.md.
// g++ -O3 -std=c++17 -fno-fast-math -ffp-contract=off ray-periods.cpp -o periods
#include <algorithm>
#include <array>
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>
using namespace std;

void check(bool ok,const char* msg="check failed"){if(!ok)throw runtime_error(msg);}
static_assert(FLT_RADIX==2 && DBL_MANT_DIG==53 && FLT_EVAL_METHOD==0);
static_assert(numeric_limits<double>::is_iec559);
inline double lo(double x){return x-(0x1p-49*abs(x)+1e-250);}
inline double hi(double x){return x+(0x1p-49*abs(x)+1e-250);}
struct I {
    double l,h;
    I(double v=0):l(v),h(v){}
    I(double a,double b):l(a),h(b){}
    double mid()const{return .5*(l+h);}
    double rad()const{return hi(max(mid()-l,h-mid()));}
    bool meet(I y){l=max(l,y.l);h=min(h,y.h);return l<=h;}
    double ab()const{return max(abs(l),abs(h));}
};
I operator+(I x,I y){return {lo(x.l+y.l),hi(x.h+y.h)};}
I operator-(I x,I y){return {lo(x.l-y.h),hi(x.h-y.l)};}
I operator-(I x){return {-x.h,-x.l};}
I operator*(I x,I y){
    double a=x.l*y.l,b=x.l*y.h,c=x.h*y.l,d=x.h*y.h;
    return {lo(min(min(a,b),min(c,d))),hi(max(max(a,b),max(c,d)))};
}
I operator*(double a,I x){return a>=0?I(lo(a*x.l),hi(a*x.h)):I(lo(a*x.h),hi(a*x.l));}
I inv(I x){check(x.l>0,"positive divisor");return {lo(1/x.h),hi(1/x.l)};}
I sq(I x){return {x.l>0?lo(x.l*x.l):x.h<0?lo(x.h*x.h):0,hi(x.ab()*x.ab())};}
I sym(double e){return {-e,e};}
ostream& operator<<(ostream&o,I x){return o<<'['<<x.l<<','<<x.h<<']';}
I series(I a,I b){return {lo(a.l*b.l/(a.l+b.l)),hi(a.h*b.h/(a.h+b.h))};}
I frac(I a,I b){return {lo(a.l/(a.l+b.h)),hi(a.h/(a.h+b.l))};}
I power(I a,int k){
    if(k<0)return inv(power(a,-k));
    I y=1;
    for(;k;k/=2,a=a*a)if(k%2)y=y*a;
    return y;
}

constexpr int K=4,D=2*K+1;
const I price(1.27507412558577,1.275159067), crossing(.76806244862,.76806244863);
using Box=array<I,D>;
int n,bits;
bool active(int i){return (bits>>i)&1;}

// Affine range v + d.u + e, -1 <= u_j <= 1, and independent ordinary range r.
struct A {
    double v;
    array<double,D>d{};
    I e,r;
    A(double a=0):v(a),r(a){}
    explicit A(I a):v(a.mid()),e(sym(a.rad())),r(a){}
    static A var(int i,I a){A y(a.mid());y.d[i]=a.rad();y.r=a;return y;}
    double width()const{double y=0;for(double x:d)y+=abs(x);return y;}
    double mag()const{return abs(v)+width()+e.ab();}
    I dif()const{return r-v;}
    I range()const{
        I y=r;
        check(y.meet(v+e+sym(hi(1.00000000000001*width()))),"affine range");
        return y;
    }
};
I pad(double b){return sym(0x1p-46*b+1e-210);}
A operator+(const A&a,const A&b) {
    A z(a.v+b.v);
    for(int i=0;i<D;i++)z.d[i]=a.d[i]+b.d[i];
    z.r=a.r+b.r;z.e=a.e+b.e+pad(a.mag()+b.mag());return z;
}
A operator-(const A&a,const A&b) {
    A z(a.v-b.v);
    for(int i=0;i<D;i++)z.d[i]=a.d[i]-b.d[i];
    z.r=a.r-b.r;z.e=a.e-b.e+pad(a.mag()+b.mag());return z;
}
A operator*(const A&a,const A&b) {
    A z(a.v*b.v);
    for(int i=0;i<D;i++)z.d[i]=a.v*b.d[i]+b.v*a.d[i];
    z.r=a.r*b.r;
    z.e=a.v*b.e+b.v*a.e+a.dif()*b.dif()+pad(a.mag()*b.mag());return z;
}
A operator*(double a,const A&b) {
    A z(a*b.v);
    for(int i=0;i<D;i++)z.d[i]=a*b.d[i];
    z.r=a*b.r;z.e=a*b.e+pad(abs(a)*b.mag());return z;
}
A inv(const A&a) {
    A z(1/a.v);double m=z.v*z.v;
    for(int i=0;i<D;i++)z.d[i]=-m*a.d[i];
    z.r=inv(a.r);
    z.e=m*(sq(a.dif())*z.r-a.e)+pad(m*(a.mag()+sq(a.dif()).h*z.r.h));return z;
}
A series(const A&a,const A&b) {
    double x=a.v/(a.v+b.v),y=b.v/(a.v+b.v),xx=x*x,yy=y*y;
    A z(a.v*y);double m=0;
    for(int i=0;i<D;i++){
        z.d[i]=yy*a.d[i]+xx*b.d[i];
        m+=abs(y*a.d[i]-x*b.d[i]);
    }
    z.r=series(a.r,b.r);
    I u=y*a.dif()-x*b.dif();
    check(u.meet(sym(m)+y*a.e-x*b.e+pad(y*a.mag()+x*b.mag())),"series numerator");
    u=u+pad(y*(a.dif().ab()+a.mag())+x*(b.dif().ab()+b.mag()));
    z.e=yy*a.e+xx*b.e-sq(u)*inv(a.r+b.r)+pad(yy*a.mag()+xx*b.mag()+abs(z.v));
    return z;
}
A frac(const A&a,const A&b) {
    double t=1/(a.v+b.v),y=a.v*t,x=b.v*t;
    A z(y); for(int i=0;i<D;i++)z.d[i]=t*(x*a.d[i]-y*b.d[i]);
    z.r=frac(a.r,b.r);
    z.e=t*(x*a.e-y*b.e-(z.r-y)*(a.dif()+b.dif()))
        +pad(1+t*(a.mag()+b.mag()+a.dif().ab()+b.dif().ab()));return z;
}
// For q^j use convexity on the box coordinate and both endpoints.
A power(int j,I q) {
    I c=power(I(q.mid()),j),s=(j*I(q.rad()))*c*inv(I(q.mid()));
    A u(c.mid());u.d[0]=s.mid();u.r=power(q,j);
    I a=power(I(q.mid())-q.rad(),j)-c+s,b=power(I(q.mid())+q.rad(),j)-c-s;
    u.e=I(0,max({0.,a.h,b.h}))+sym(c.rad())+sym(s.rad())+pad(s.ab());
    return u;
}

struct Grid {
    struct Node {double s2,weight;};
    vector<Node> pts;
    double error;
    Grid(double r,double m,int N,double e):error(e){
        double s=1;for(int i=0;i<N;i++)s/=r;
        for(int i=-N;i<=N;i++,s*=r)pts.push_back({s*s,m*s});
    }
};
const Grid coarse(2,.4412712003053032,23,.00004),
    middle(1.75,.35626247552875345,36,.0000007),
    fine(1.5,.2581271048268164,66,1.1e-9),
    last(4./3,.18314409547848678,120,1.5e-12),
    tight(1.2,.11606950798387043,250,0);

// Contract the normalized variables using either upper bounds or equalities.
bool restrict_upper(const A& a,Box& x,int m) {
    double u=hi(-a.v-a.e.l);
    for(int j=0;j<m;j++)u=hi(u-(a.d[j]*x[j]).l);
    if(u<0||a.r.l>0)return false;
    for(int j=0;j<m;j++) {
        double v=a.d[j];
        if(v>1e-80)x[j].h=min(x[j].h,hi(x[j].l+hi(u/v)));
        if(v< -1e-80)x[j].l=max(x[j].l,lo(x[j].h+lo(u/v)));
        if(!(x[j].l<=x[j].h))return false;
    }
    return true;
}
bool restrict_equal(const A& a,Box&x,int m) {
    I r=-a.e-a.v;
    for(int j=0;j<m;j++)r=r-a.d[j]*x[j];
    if(r.l>0||r.h<0)return false;
    for(int j=0;j<m;j++){
        double v=a.d[j];if(abs(v)<1.e-80)continue;

        double l=lo(r.l+lo(max(v*x[j].l,v*x[j].h))),
               h=hi(r.h+hi(min(v*x[j].l,v*x[j].h)));
        if(l>h)return false;
        I t=v>0?I(lo(l/v),hi(h/v)):I(lo(h/v),hi(l/v));
        if(!x[j].meet(t))return false;
    }
    return true;
}
bool translate(Box&box,const Box& x,int m) {
    for(int j=0;j<m;j++)
        if(!box[j].meet(box[j].mid()+box[j].rad()*x[j]))return false;
    return true;
}

// Only proposals. Check every use by forming the actual row combinations.
using Matrix=array<array<double,D>,D>;
Matrix precondition(Matrix a,int m,const array<double,D>& e) {
    Matrix u{};auto err=e;
    for(int i=0;i<m;i++)u[i][i]=1;
    for(int j=0;j<m-1;j++){
        int i0=-1;double v=0;
        for(int i=j;i<m;i++){
            double y=abs(a[i][j])/(err[i]+1e-12);
            if(v<y){v=y;i0=i;}
        }
        if(v<1.e-10)continue;
        swap(a[i0],a[j]);swap(u[i0],u[j]);swap(err[i0],err[j]);
        for(int i=0;i<m;i++)if(i!=j){
            double f=-a[i][j]/a[j][j];
            for(int k=0;k<m;k++){
                a[i][k]+=f*a[j][k];
                u[i][k]+=f*u[j][k];
            }
        }
    }
    return u;
}
struct Test {
    Box box;
    A q,w[K],p[K],z[K],h[K],g[K],t;
    int m;
    Test(Box b):box(b),m(2*n+1) {
        q=A::var(0,b[0]);w[0]=1;t=A::var(2*n,price);
        for(int i=1;i<n;i++)w[i]=A::var(i,b[i]);
        for(int i=0;i<n;i++) {
            A r=A::var(n+i,b[n+i]);
            if(active(i))z[i]=r;else h[i]=r;
        }
        for(int i=0;i<n;i++)g[i]=.5+h[i]-h[(i+1)%n];
        for(int i=0;i<n;i++){
            int j=(i+n-1)%n;
            p[i]=z[i]+w[i]*g[i]+w[j]*(1-g[j])*inv(q);
            p[i].r=p[i].range();
        }
    }
    bool prelim() {
        A rows[12*K];int nr=0;
        for(int i=0;i<n;i++) {
            int j=(i+n-1)%n,u=(i+1)%n;
            A old=w[j]*inv(q),before=p[j]*inv(q),after=q*p[u],next=q*w[u];
            rows[nr++]=.455-g[i];rows[nr++]=g[i]-.545;
            rows[nr++]=.365*old-w[i];rows[nr++]=.365*next-w[i];
            rows[nr++]=1.6258*p[i]+.1365*(after+before)-w[i]-old-z[i];
            rows[nr++]=1.6258*w[i]+.153*(old+next)+.335*(z[i]+q*z[u])-p[i]-after;
            if(active(i))
                rows[nr++]=1.6258*(z[i]+g[i]*g[i]*w[i]+(1-g[j])*(1-g[j])*old)-p[i];
            A a=w[i]-p[i]+g[i]*z[i],b=old-p[i]+(1-g[j])*z[i];
            rows[nr++]=.29*after-a-.375*old;
            rows[nr++]=a+.308*old-.355*after;
            rows[nr++]=.29*before-b-.375*w[i];
            rows[nr++]=b+.308*w[i]-.355*before;
        }
        Box x;x.fill(sym(1));
        for(int it=0;it<3;it++)for(int i=0;i<nr;i++)
            if(!restrict_upper(rows[i],x,m-1))return false;
        return translate(box,x,m-1);
    }

    bool network(const Grid& gr,int d) {
        // Window [-d,n+d-1], masses scaled by q^(-floor(n/2)).
        int count=2*d+n;
        A gamma[400],W[400],Z[400];
        check(count<=400);
        for(int v=-d;v<n+d;v++) {
            int j=(v%n+n)%n;
            A s=power(v-n/2,box[0]);
            gamma[v+d]=inv(p[j])*power(n/2-v,box[0]);
            W[v+d]=w[j]*s;
            Z[v+d]=z[j]*s;
        }
        A a[K],b[K],c[K],L[K+1],R[K+1];
        double wm=1;
        for(int i=1;i<n;i++)wm=min(wm,w[i].r.l);
        I left=inv(power(q.r,d+n/2+1)),right=power(q.r,n+d-1-n/2);
        left.l=(wm*(1-q.r)*left).l;right.l=0;
        for(auto pt:gr.pts) {
            A l(left),r(right);
            for(int i=0;i<d;i++)l=series(W[i],l+Z[i]+pt.s2*gamma[i]);
            for(int i=count-1;i>d+n;i--)r=series(W[i-1],r+Z[i]+pt.s2*gamma[i]);
            for(int j=0;j<=n;j++){
                int i=j+d; L[j]=l+Z[i]+pt.s2*gamma[i];
                if(j<n)l=series(W[i],L[j]);
                i=d+n-j; R[n-j]=r+Z[i]+pt.s2*gamma[i];
                if(j<n)r=series(W[i-1],R[n-j]);
            }
            for(int i=0;i<n;i++){
                A v=pt.weight*inv(W[d+i]+series(L[i],R[i+1]));
                a[i]=a[i]+v;
                b[i]=b[i]+(frac(R[i+1],L[i])-.5)*v;
                c[i]=c[i]+pt.weight*inv(L[i]+series(W[d+i],R[i+1]));
            }
        }
        array<A,D> rows;
        for(int i=0;i<n;i++){
            rows[i]=a[i]-t;
            rows[i+n]=b[i]-t*(g[i]-.5);
            rows[2*n]=rows[2*n]+(c[i]-t*(1+2*h[i]));
        }
        rows[2*n]=(1./n)*rows[2*n];
        Matrix der{};
        array<double,D> uncertainty{};
        int i=0;
        for(;i<m;i++){
            auto&r=rows[i];
            r=r+A(sym(gr.error));
            I y=r.range();
            if(y.l>0||y.h<0)return false;
            der[i]=r.d;uncertainty[i]=r.e.h-r.e.l;
        }
        Box x;x.fill(sym(1));
        for(int k=0;k<3;k++)for(i=0;i<m;i++)
            if(!restrict_equal(rows[i],x,m))return false;
        Matrix u=precondition(der,m,uncertainty);
        array<A,D> projected;
        for(i=0;i<m;i++)for(int j=0;j<m;j++)
            projected[i]=projected[i]+u[i][j]*rows[j];
        for(int k=0;k<3;k++)for(i=0;i<m;i++)
            if(!restrict_equal(projected[i],x,m))return false;
        return translate(box,x,m-1);
    }
};
// Trial masses at q=1. Rotate or repeat as necessary.
struct Ref {int k,bits;array<double,K> p,w,z;};
const Ref refs[]={
    {1,1,{1},{.97746533},{.02253467}},
    {2,1,{1,.96498394},{.9606587,.9606587},{.04366655}},
    {3,1,{1,.93463814,.93463814},{.94497258,.91673346,.94497258},{.06259765}},
    {3,3,{1,1,.96537206},{.97627304,.96141385,.96141385},{.03313566,.03313566}},
    {4,1,{1,.90853002,.88009073,.90853002},
       {.93111898,.87792105,.87792105,.93111898},{.07907071}},
    {4,3,{1,1,.93520769,.93520769},
       {.97480294,.94630754,.91752381,.94630754},{.04273677,.04273677}},
    {4,7,{1,1.00338189,1,.96543375},
       {.97835024,.97835024,.9616047,.9616047},{.03193706,.02503165,.03193706}}
};
void reference(const Ref& ref) {
    auto [k,mask,p,w,z]=ref;
    I sum=0,energy=0;
    double xmin=1,xmax=0,rmin=1,rmax=0;
    I diag[K];
    for(int i=0;i<k;i++) {
        check(p[i]>.88&&p[i]<1.01&&w[i]>.877&&w[i]<1.);
        if(mask&(1<<i))check(z[i]>.02&&z[i]<.08);else check(z[i]==0);
        sum=sum+(I(p[i])+w[i]+z[i]);
        int j=(i+k-1)%k;
        I c=0,b=0,x=0,r=0;
        for(auto pt:last.pts){
            auto shunt=[&](int t){return z[t]+pt.s2*inv(I(p[t]));};
            I left(0,1),right(0,1);
            for(int s=216;s>1;s--){
                int a=(i+216-s)%k,h=(i+s)%k;
                left=series(w[a],left+shunt(a));
                right=series(w[(h+k-1)%k],right+shunt(h));
            }
            I u=left+shunt(j),v=right+shunt((i+1)%k);
            I T=series(w[j],u)+series(w[i],v)+z[i];
            I g=pt.weight*inv(T+pt.s2*inv(I(p[i])));
            c=c+T*g*inv(I(p[i]));b=b+g;
            x=x+pt.s2*g*frac(w[i],v)*inv(I(p[i])*p[(i+1)%k]);
            r=r+g*frac(u,w[j])*frac(v,w[i]);
        }
        I extra=sym(1e-9);
        energy=energy+2*p[i]*(c+extra);
        diag[i]=b+extra;x=x+extra;r=r+extra;
        xmin=min(xmin,x.l);xmax=max(xmax,x.h);
        rmin=min(rmin,r.l);rmax=max(rmax,r.h);
    }
    check(sum.h<2.004*k,"trial mass sum");
    check((energy*inv(sum)).l>1.274935,"trial value");
    check((price*sum-energy).h<.00045*k,"trace defect");
    for(int i=0;i<k;i++)for(int j=0;j<k;j++)
        check((diag[i]-diag[j]).ab()<.0175,"diagonal spread");
    check(xmin>.408&&xmax<.414&&rmin>.431&&rmax<.44,"trial neighbors");
}
// Interval derivatives used only in the small neighborhood of the crossing.
struct J {
    I a;
    Box d{};
    J(I x=0):a(x){}
    J(double x):a(x){}
    static J var(int i,I a){J y(a);y.d[i]=1;return y;}
};
J operator+(const J&a,const J&b) {
    J z(a.a+b.a);
    for(int i=0;i<D;i++)z.d[i]=a.d[i]+b.d[i];
    return z;
}
J operator-(const J&a,const J&b) {
    J z(a.a-b.a);
    for(int i=0;i<D;i++)z.d[i]=a.d[i]-b.d[i];
    return z;
}
J operator*(const J&a,const J&b) {
    J z(a.a*b.a);
    for(int i=0;i<D;i++)z.d[i]=a.a*b.d[i]+b.a*a.d[i];
    return z;
}
J inv(const J&a){
    J z(inv(a.a));
    for(int i=0;i<D;i++)z.d[i]=-sq(z.a)*a.d[i];
    return z;
}
J series(const J&a,const J&b) {
    J z(series(a.a,b.a));
    I x=sq(frac(a.a,b.a)),y=sq(frac(b.a,a.a));
    for(int i=0;i<D;i++)z.d[i]=y*a.d[i]+x*b.d[i];
    return z;
}
double local_check(int k,int mask,double rho) {
    int m=2*k;
    J q=J::var(0,crossing+sym(rho)),w[K],z[K],p[K],h[K],g[K];
    J t=J::var(m,price);
    w[0]=1;
    for(int i=0;i<k;i++){
        if(i)w[i]=J::var(i,I(1)+sym(rho));
        if((mask>>i)&1)z[i]=J::var(k+i,I(0,rho));
        else h[i]=J::var(k+i,sym(rho));
    }
    for(int i=0;i<k;i++)g[i]=.5+h[i]-h[(i+1)%k];
    for(int i=0;i<k;i++){
        int j=(i+k-1)%k;
        p[i]=z[i]+w[i]*g[i]+w[j]*(1-g[j])*inv(q);
    }
    constexpr int cut=216;
    int count=cut*2+k;
    vector<J> gamma(count),W(count),Z(count);
    auto scale=[&](int j){
        return J::var(0,0)*(J(j)*power(q.a,j-1))+power(q.a,j);
    };
    for(int j=0;j<count;j++){
        int i=(j+k-cut%k)%k;
        J s=scale(j-cut);
        gamma[j]=inv(p[i])*scale(cut-j);
        W[j]=w[i]*s;Z[j]=z[i]*s;
    }
    J a[K],c[K],mean;
    for(auto pt:tight.pts){
        J L[K+1],R[K+1],l(I(.25,2)),r(I(0,1.1));
        l.d.fill(sym(1.e6));r.d.fill(sym(1.e6));
        l=l*scale(-cut); r=r*scale(cut+k-1);
        for(int i=0;i<cut;i++)l=series(W[i],l+Z[i]+pt.s2*gamma[i]);
        for(int i=count-1;i>cut+k;i--)r=series(W[i-1],r+Z[i]+pt.s2*gamma[i]);
        for(int j=0;j<=k;j++){
            int i=j+cut;L[j]=l+Z[i]+pt.s2*gamma[i];
            if(j<k)l=series(W[i],L[j]);
            i=cut+k-j;R[k-j]=r+Z[i]+pt.s2*gamma[i];
            if(j<k)r=series(W[i-1],R[k-j]);
        }
        for(int i=0;i<k;i++){
            J v=pt.weight*inv(W[cut+i]+series(L[i],R[i+1]));
            a[i]=a[i]+v;
            c[i]=c[i]+pt.weight*inv(L[i]+series(W[cut+i],R[i+1]));
        }
    }
    J rows[D];
    for(int i=0;i<k;i++){
        rows[i]=a[i]-t;
        if(i<k-1)rows[k+i]=.5*(c[i]-c[i+1])-t*(g[i]-.5);
        mean=mean+(c[i]-t*(1+2*h[i]));
    }
    rows[m-1]=(1./k)*mean;
    Matrix G{};
    for(int i=0;i<m;i++)for(int j=0;j<m;j++)G[i][j]=rows[i].d[j].mid();
    // Use the extra zero row to obtain all m pivots.
    Matrix V=precondition(G,m+1,{});
    for(int i=0;i<m;i++){
        double x=0;
        for(int j=0;j<m;j++)x+=V[i][j]*G[j][i];
        check(abs(x)>1e-10);
        for(int j=0;j<m;j++)V[i][j]/=x;
    }
    double delta=0,C=0,Zmin=0;
    for(int i=0;i<m;i++){
        I mag=0;
        for(int j=0;j<=m;j++){
            I d=0;
            for(int a=0;a<m;a++){
                d=d+V[i][a]*(rows[a].d[j]+sym(1e-7));
            }
            if(j<m)mag=mag+(d-I(i==j)).ab();
            else {
                C=max(C,d.ab());
                if(i>=k&&((mask>>(i-k))&1))Zmin=max(Zmin,d.l);
            }
        }
        delta=max(delta,mag.h);
    }
    check(Zmin>0);
    return (delta*(I(1)+max(1.,C)*inv(I(Zmin)))).h;
}
size_t nodes=0,nets=0,small=0;
int height=0;
double radius=1e-6;
bool near(const Box& box) {
    if((box[0]-crossing).ab()>radius)return false;
    for(int i=1;i<2*n;i++)if((box[i]-(i<n?1.:0.)).ab()>radius)return false;
    return true;
}
void show(const Box&box){
    for(int i=0;i<2*n;i++)cerr<<box[i];
    cerr<<endl;
}
bool shrunk(Box a,Box b,double bound) {
    double delta=0;
    for(int i=0;i<2*n;i++)if(a[i].rad()>1e-20)delta+=1-b[i].rad()/a[i].rad();
    return delta>bound;
}
void cover(Box box,int depth=0) {
    ++nodes;height=max(height,depth);
    if(nodes%100000==0){cerr<<"progress "<<nodes<<" "<<nets<<" ";show(box);}
    if(near(box)){++small;return;}
    if(depth>105){show(box);check(false,"depth");}
    {
        Test trial(box);
        if(!trial.prelim())return;
        if(shrunk(box,trial.box,.45)){cover(trial.box,depth+1);return;}
        box=trial.box;
    }
    double width=0;int split=-1;
    for(int i=0;i<2*n;i++) {
        double y=box[i].rad()*(i==0?2.:i<n?1:3.);
        if(y>width){split=i;width=y;}
    }
    if(width<=.25) {
        ++nets;
        int d=width>.06?16:width>.02?23:width>.005?38:width>.001?60:width>.0001?85:150;
        Test trial(box);
        if(!trial.network(width>.03?coarse:width>.004?middle:width>.0001?fine:last,d))return;
        if(shrunk(box,trial.box,.32)){cover(trial.box,depth+1);return;}
        box=trial.box;
    }
    if(split<0||width<1.e-10){show(box);check(false,"resolution");}
    Box left=box;
    left[split].h=box[split].l=box[split].mid();
    cover(left,depth+1);
    cover(box,depth+1);
}
void run(int k,int mask) {
    n=k;bits=mask;
    Box box;box[0]=I(.36,.96);
    for(int i=1;i<n;i++)box[i]=I(.14,1);
    for(int i=0;i<n;i++)box[i+n]=active(i)?I(0,.73):sym(.044);
    nodes=nets=small=height=0;
    cover(box);
    check(!fetestexcept(FE_INVALID|FE_OVERFLOW|FE_DIVBYZERO),"floating exception");
    cout<<"period "<<k<<" mask "<<mask<<" nodes "<<nodes<<" networks "<<nets<<" local "<<small<<" depth "<<height<<endl;
}
int main(int argc,char**argv){
    check(fegetround()==FE_TONEAREST);
    cerr.precision(13);
    for(auto& ref:refs)reference(ref);
    check(argc==1||argc==2||argc==3,"usage: periods [period [mask]]");
    int k0=argc>=2?atoi(argv[1]):2,k1=argc>=2?k0:4;
    check(k0>=2&&k1<=4);
    for(int k=k0;k<=k1;k++){
        int first=argc==3?atoi(argv[2]):1,lastmask=argc==3?first:(1<<k)-1;
        check(first>=1&&lastmask<(1<<k));
        for(int mask=first;mask<=lastmask;mask++) {
            double c=local_check(k,mask,radius);
            check(c<.46,"crossing");
            run(k,mask);
        }
    }
}
