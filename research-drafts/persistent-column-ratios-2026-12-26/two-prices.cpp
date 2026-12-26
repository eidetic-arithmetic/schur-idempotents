// Interval certificate for the column-ratio test. See two-prices.md.
// g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off two-prices.cpp -o two-prices
#include <algorithm>
#include <array>
#include <cmath>
#include <cfloat>
#include <cfenv>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>
using namespace std;

void check(bool b,const char* msg="check"){ if(!b) throw runtime_error(msg); }
static_assert(FLT_RADIX==2 && FLT_EVAL_METHOD==0 && DBL_MANT_DIG==53);
static_assert(numeric_limits<double>::is_iec559);
inline double low(double x){ return x-(0x1p-48*abs(x)+1e-250); }
inline double high(double x){ return x+(0x1p-48*abs(x)+1e-250); }
struct I {
    double l,h;
    I(double x=0):l(x),h(x){}
    I(double a,double b):l(a),h(b){}
    double ab() const {return max(abs(l),abs(h));}
    double mid() const {return .5*(l+h);}
    bool contains(I a)const{return l<=a.l&&h>=a.h;}
};
I sym(double x){return {-x,x};}
I hull(I x,I y){return {min(x.l,y.l),max(x.h,y.h)};}
I meet(I x,I y){return {max(x.l,y.l),min(x.h,y.h)};}
I operator+(I x,I y){return {low(x.l+y.l),high(x.h+y.h)};}
I operator-(I x,I y){return {low(x.l-y.h),high(x.h-y.l)};}
I operator-(I x){return {-x.h,-x.l};}
I operator*(I x,I y){
    double a=x.l*y.l,b=x.l*y.h,c=x.h*y.l,d=x.h*y.h;
    return {low(min(min(a,b),min(c,d))),high(max(max(a,b),max(c,d)))};
}
I inv(I x){check(x.l>0,"denominator");return {low(1/x.h),high(1/x.l)};}
I operator/(I x,I y){return x*inv(y);}
I sq(I x){return x*x;}
ostream& operator<<(ostream& o,I x){return o<<"["<<x.l<<","<<x.h<<"]";}
I span(I a,I b){return {a.l,b.h};}
I pos(I x){return {max(0.,x.l),max(0.,x.h)};}
I series(I w,I y){return inv(inv(w)+inv(y));}
I frac(I w,I y){return inv(1+w/y);}      // y/(w+y)
using Pair=array<I,2>;
struct Node {
    I s2,weight;
    vector<Pair> terms;
};
struct Grid {
    I q;
    vector<Node> pts;
    explicit Grid(I Q):q(Q) {
        I r=I(19)/16, s=1;
        for(int j=0;j<160;j++) s=s/r;
        int n=2;
        double p=q.h;
        while(p>0.00003){p=high(p*q.h);++n;}
        for(int j=-160;j<=160;j++,s=s*r){
            Node a{sq(s),I(.10940327144595,.10940327144597)*s,{}};
            I power=sq(q);
            for(int i=2;i<=n;i++){
                power=power*sq(q);
                a.terms.push_back({a.s2*power,a.s2/power});
            }
            pts.push_back(move(a));
        }
    }
};
Pair admittance(I q,const Node& a,I d,I e) {
    I l=span((1-q)*d/q,d/q),r=span(0,d);
    for(auto it=a.terms.rbegin();it!=a.terms.rend();++it){
        l=series(d,e+(*it)[0]+l)/q;
        r=series(d,q*(e+(*it)[1]+r));
    }
    return {(e+l)/q+q*a.s2,(e+r)*q+a.s2/q};
}

// Guaranteed inequalities from constant lower and upper data.
void coarse(const Grid& gr) {
    double lo=0,hi=1.25,m=.625;
    I q=gr.q;
    for(int round=0;round<=5;round++) {
        vector<I> bare,edge;
        if(round>0){
            for(auto& a:gr.pts){
                auto y=admittance(q,a,lo,0);
                I left=a.s2+series(lo/q,y[0]);
                bare.push_back(left+series(lo,y[1]));
                edge.push_back(series(left,y[1]));
            }
        }
        auto integral=[&](const vector<I>& b,I d){
            I s;
            for(size_t i=0;i<b.size();++i) s=s+gr.pts[i].weight/(b[i]+d);
            return s+sym(1e-6);
        };
        auto tighten=[&](const vector<I>& b,double h){
            double l=0;
            for(int i=0;i<9;i++){
                double v=.5*(l+h);
                if(integral(b,v).h<1.275-1e-10) h=v;
                else l=v;
            }
            return h;
        };
        if(round>0){ m=tighten(bare,m); hi=tighten(edge,hi); }
        vector<I> other;
        for(auto& a:gr.pts){
            auto y=admittance(q,a,hi,m);
            I left=a.s2+m+series(hi/q,y[0]);
            other.push_back(series(left,y[1]));
        }
        double h=hi;
        for(int i=0;i<9;i++){
            double v=.5*(lo+h);
            check(v>.25);
            if(integral(other,v).l>1.277+1e-10) lo=v;
            else h=v;
        }
        check(lo>.25 && hi>=lo,"coarse range");
    }
    if(!((I(hi)/lo-1).h<.225 && (I(m)/lo).h<.225)){
        cerr<<"coarse "<<q<<" "<<lo<<" "<<hi<<" "<<m<<"\n";
        check(false);
    }
}

// Low data (1,0), high data (1+kx,x) and difference divided by x.
struct Sec { I a,b,c; };
Sec step(I H,I k,Sec z) {
    I f=frac(1,z.a),F=frac(H,z.b);
    return {f,series(H,z.b),k*f*F+frac(z.a,1)*frac(z.b,H)*z.c};
}
array<Sec,2> exterior(I q,const Node& n,I H,I x,I k){
    I r=inv(q);
    Sec l{span((1-q)*r,r),span((1-q)*r*H,r*H),I(0,128)};
    Sec b{I(0,1),span(0,H),I(0,128)};
    for(auto it=n.terms.rbegin();it!=n.terms.rend();++it){
        I u=(*it)[0],v=(*it)[1];
        Sec t=step(H,k,{l.a+u,l.b+x+u,1+l.c});
        l={r*t.a,r*t.b,r*t.c};
        b=step(H,k,{q*(b.a+v),q*(b.b+x+v),q*(1+b.c)});
    }
    return {Sec{r*l.a+q*n.s2,r*(l.b+x)+q*n.s2,r*(l.c+1)},
            Sec{q*b.a+r*n.s2,q*(b.b+x)+r*n.s2,q*(b.c+1)}};
}
struct Star {
    I g,cross;
    Pair f,u,v,a,r,l;
    Star(I s2,I e,Pair w,Pair y){
        for(int j:{0,1}){
            f[j]=frac(w[j],y[j]);
            u[j]=frac(y[j],w[j]);
            l[j]=series(w[j],y[j]);
        }
        g=inv(s2+e+l[0]+l[1]);
        cross=g*f[0]*f[1];
        for(int j:{0,1}){
            r[j]=(s2+e+l[1-j])/w[j];
            v[j]=g*f[j];
            a[j]=inv(w[j]+y[j])+v[j]*f[j];
        }
    }
};

// Return the edge-width test, then the separation after eliminating both edges.
Pair tests(const Grid& gr,I x,I k) {
    I q=gr.q,H=1+k*x;
    Pair w{inv(q),1},W{H/q,H};
    I scale=(1+q)/(2*q);
    Pair lam{(.51+.2*(1-q))*scale+.037*x,
             (.515-.13*(1-q))*scale+.037*x};
    for(I b:lam) check(b.l>0 && b.h<1);
    I gap,delta,loss;
    Pair cost[2];
    for(auto& n:gr.pts) {
        auto z=exterior(q,n,H,x,k);
        Pair y{z[0].a,z[1].a},Y{z[0].b,z[1].b};
        I s=n.s2,m=n.weight;
        Star a(s,0,W,y),b(s,x,w,Y),A(s,0,w,y),B(s,x,W,Y);
        Pair dl;
        for(int j:{0,1})
            dl[j]=k*w[j]*A.f[j]*B.f[j]+A.u[j]*B.u[j]*z[j].c;
        I alpha=s+A.l[0],Alpha=s+x+B.l[0];
        I dp=frac(alpha,y[1])*frac(Alpha,Y[1])*(1+dl[0])
             +frac(y[1],alpha)*frac(Y[1],Alpha)*z[1].c;
        gap=gap+m*(k-dp)/((H+series(alpha,y[1]))*(1+series(Alpha,Y[1])));
        for(int j:{0,1})
            dl[j]=a.u[j]*b.u[j]*z[j].c-k*w[j]*a.f[j]*b.f[j];
        I dc=s*a.g*b.g*(1+dl[0]+dl[1]);
        for(int j:{0,1}){
            I da= -k*w[j]*a.a[j]*b.a[j]-k*w[1-j]*a.cross*b.cross
                +a.v[j]*b.v[j]*(1+a.u[1-j]*b.u[1-j]*z[1-j].c)
                +a.g*b.g*a.u[j]*b.u[j]*a.r[j]*b.r[j]*z[j].c;
            dc=dc-lam[j]*da;
        }
        delta=delta+m*dc;

        // Errors at the two trials with reversed incident weights.
        for(int h:{0,1}){
            I e=h?x:I(0);
            const Star& t=h?b:a;
            Star ll(s,e,w,y),hh(s,e,W,Y),hl(s,e,W,y),lh(s,e,w,Y);
            for(int j:{0,1}){
                int i=1-j;
                I V=frac(W[j],y[j])/(s+e+series(W[j],y[j])+hh.l[i]);
                I R=s*V*t.v[j]-lam[j]*ll.a[j]*t.a[j]
                        -lam[i]*lh.cross*t.cross;
                cost[h][j]=cost[h][j]+m*R;
                I K=s-lam[j]*(s+e+ll.l[i])/W[j]*t.r[j]
                       -lam[i]*hl.f[i]*t.f[i];
                loss=loss+m*pos(K)*ll.g*t.g*hl.u[j]*t.u[j]*z[j].c;
            }
        }
    }
    for(int h:{0,1})for(int j:{0,1})
        loss=loss+k*w[j]*pos(-cost[h][j]);
    return {gap,delta-loss};
}
constexpr double X[]={0,.005,.02,.05,.10,.15,.20,.225};
constexpr double K[]={2,1.625,1.375,1.1875,1.09375,1.03125,1};

long leaves=0;
double minGap=1,minSeparation=1;
void verify(const Grid& gr,I x,double k,int depth=0) {
    auto result=tests(gr,x,k);
    if(result[0].l>1e-4 && result[1].l>1e-4) {
        ++leaves;
        minGap=min(minGap,result[0].l);
        minSeparation=min(minSeparation,result[1].l);
        return;
    }
    if(depth>16){
        cerr<<"failure "<<gr.q<<" "<<x<<" "<<result[0]<<" "<<result[1]<<"\n";
        check(false);
    }
    if(x.h-x.l>0.55*(gr.q.h-gr.q.l)){
        verify(gr,{x.l,x.mid()},k,depth+1);
        verify(gr,{x.mid(),x.h},k,depth+1);
    } else {
        I q=gr.q;
        verify(Grid({q.l,q.mid()}),x,k,depth+1);
        verify(Grid({q.mid(),q.h}),x,k,depth+1);
    }
}
int main() {
    check(fegetround()==FE_TONEAREST);
    for(int i=0;i<128;i++){
        Grid gr(I(1536+3*i,1539+3*i)/2000);
        coarse(gr);
        for(int r=0;r<7;r++){
            int count=r==0?5:r==1?8:r==2?10:r==6?12:16;
            for(int j=0;j<count;j++){
                auto cut=[&](int h){
                    if(h==0)return X[r];
                    if(h==count)return X[r+1];
                    return X[r]+(X[r+1]-X[r])*h/count;
                };
                verify(gr,{cut(j),cut(j+1)},K[r]);
            }
        }
        if(i%8==7)cout<<i+1<<" strips, "<<leaves<<" leaves, lower bounds "
           <<low(minGap)<<" "<<low(minSeparation)<<endl;
    }
    cout<<"PASS"<<endl;
}
