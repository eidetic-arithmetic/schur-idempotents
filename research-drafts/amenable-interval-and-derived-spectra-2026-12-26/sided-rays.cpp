// Continuation on a bare incidence ray. See sided-rays.tex.
// g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off sided-rays.cpp -o rays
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
I deltaexp(double x) {
    check(abs(x)<1,"exp");
    I p=1;
    for(int i=19;i>=1;--i) p=1+p*x/i;
    return p+sym(1e-17);
}
I expI(I x){return {deltaexp(x.l).l,deltaexp(x.h).h};}
I Z(I x){
    I l=x.l/sq(I(1)+x.l), h=x.h/sq(I(1)+x.h);
    return {min(l.l,h.l),(x.l<=1&&x.h>=1)?0.25:max(l.h,h.h)};
}
ostream& operator<<(ostream& o,I x){return o<<"["<<x.l<<","<<x.h<<"]";}
const I unit(0,1);
constexpr int M=64;                   // beginning of the tail
constexpr double radius=.014;
const I rho=I(199)/200;
using Row=array<I,M+2>;
const I r=(I(876,879)/1000);
const I q=sq(r);
I ratio(int i){
    return i%2 ? I((2*I(q.l)/(1+I(q.l))).l,(2*I(q.h)/(1+I(q.h))).h) : (1+q)/2;
}

struct Grid {
    int n,N;
    I factor;
    vector<I> power,z,weight;
    Grid(int den,int len):n(len),N(2*n),factor(1+I(1)/den),power(N+1),z(N),weight(N){
        power[n]=1;
        for(int j=n;j<N;++j)power[j+1]=power[j]*factor;
        for(int j=n;j>0;--j)power[j-1]=power[j]/factor;
        for(int j=0;j<N;++j){
            z[j]={power[j].l,power[j+1].h};
            weight[j]=power[j]/den;
        }
    }
    // If z is in bin i, t*z is in bins i+a,...,i+b.
    pair<int,int> shift(I t)const{
        int a=n,b=n;
        while(power[a].h>t.l)--a;
        while(power[a+1].h<=t.l)++a;
        while(power[b].l<t.h)++b;
        while(power[b-1].l>=t.h)--b;
        return {a-n,b-n};
    }
};

struct Anchor {
    array<I,3> x;
    static constexpr double knot[3]={.25,1,4};
    // Two observations of a complete Bernstein function.  The pole bounds
    // are for the probability reweighted by each pole's contribution to
    // the difference of these observations.
    struct Pair {
        I u,v,d,A,B;
        Pair()=default;
        Pair(I p,I r,I a,I b):u(p),v(r),d(b-a) {
            A=0;B=1e100;
            if(d.l<=0)return;
            I c=I(9)/50;
            I s=(1-c)*(v-u)*a/d-u-c*v;
            // c*T^2-s*T+u*v <= 0 implies these coarse limits.
            if(s.h<=0){A=1;B=0;return;}
            I root=sq(I(s.h))-4*c*u*v;
            if(root.h<0){A=1;B=0;return;}
            double z=sqrt(root.h);
            z=high(z);
            check(sq(I(z)).l>=root.h,"root");
            B=(s.h+I(z))/(2*c); A=(u*v)/(c*B);
        }
    };
    array<Pair,3> pair;
    void prepare(){
        for(int i=0,k=0;i<2;++i)for(int j=i+1;j<3;++j)
            pair[k++]=Pair(sq(knot[i]),sq(knot[j]),x[i],x[j]);
    }
    // Enclosure of J and 1-s J'/J, using the three sample values.
    bool bounds(I s,I& J,I& V) const {
        J=I(0.15,6); V=I(0.18,1);
        for(int k=0;k<3;++k){
            // Use the ratio of the extreme single-pole values.
            double b=knot[k];
            auto f=[&](I t){return sq((50*t+21*b)/(21*t+50*b));};
            J=meet(J,x[k]*I(min(1.,f(s.l).l),max(1.,f(s.h).h)));
        }
        if(J.h<J.l)return false;
        I y=sq(s);
        for(int k=0;k<3;++k){
            auto p=pair[k]; if(p.A.l>p.B.h)return false;
            if(p.d.h<0)return false;
            p.d.l=max(0.,p.d.l);
            I r=hull((p.v+p.A)/(y+p.A),(p.v+p.B)/(y+p.B));
            if(!p.A.l)r=hull(r,I(1));
            I l=x[k==2]+p.d*((y-p.u)/(p.v-p.u))*r;
            J=meet(J,l);
            // also interpolate from the other observation
            r=hull((p.u+p.A)/(y+p.A),(p.u+p.B)/(y+p.B));
            if(!p.A.l)r=hull(r,I(1));
            I h=x[k==0?1:2]-p.d*((p.v-y)/(p.v-p.u))*r;
            J=meet(J,h);
            if(J.l>J.h)return false;
        }
        for(int k=0;k<3;++k){
            I b=knot[k]*knot[k];
            if(y.l<=b.h&&y.h>=b.l)continue;
            I d=(y.l>b.h) ? (J-x[k])/(y-b) : (x[k]-J)/(b-y);
            V=meet(V,1-2*d*hull(y,b)/J);
        }
        return V.l<=V.h;
    }
};

// Reference right messages at unscaled frequencies and reference overlap
// integrands z_i, including interval weights.  The reference left input
// has the boundary condition with positive conductance at zero.
struct Reference:Grid {
    vector<I> R,m0;
    vector<vector<I>> g;
    Row X;
    Reference(int den=256,int n=6144):Grid(den,n),R(N),m0(N),g(M,vector<I>(N)){
        check(power[0].h<1e-10&&power[N].l>1e10,"reference tails");
        constexpr int nr=250,nl=72;
        for(int split=0;split<6;++split){
        I q=sq(I(1752+split,1753+split)/2000);
        auto ratio=[&](int i){return i%2?I((2*I(q.l)/(1+I(q.l))).l,(2*I(q.h)/(1+I(q.h))).h):(1+q)/2;};
        auto put=[&](I& a,I b){a=split?hull(a,b):b;};
        array<I,nr+1> mass;
        array<I,nl+1> back;
        mass[0]=back[0]=1;
        for(int i=1;i<=nr;++i)mass[i]=mass[i-1]*ratio(i);
        for(int i=1;i<=nl;++i)back[i]=back[i-1]/ratio(i-1);
        for(int i=0;i<M;++i)put(X[i],mass[i]);
        for(int j=0;j<N;++j){
            I s=z[j];
            I m=I(0,1)*mass[nr]/s,v=sym(1);
            array<I,M> V,K;
            for(int i=nr-1;i>=0;--i){
                I u=s/mass[i], k=m/(m+u);
                if(m.l>0)k=meet(k,inv(1+u/m));
                k=meet(k,unit); m=inv(u+m);
                v=meet(sym(1),1-k*(1+v));
                if(i<M){V[i]=v; K[i]=k;}
            }
            put(R[j],m);
            I L=unit*s*ratio(0)/((1-q)*back[nl]); // -nl is a column
            for(int i=nl-1;i>=1;--i)L=inv(s/back[i]+L);
            put(m0[j], inv(1+inv(L*m)));
            I a=weight[j];
            for(int i=0;i<M;++i){
                put(g[i][j],a*V[i]/mass[i]);
                a=-a*K[i];
            }
        }}
    }
    // s below 10^(-10) costs 10^(-10)/x_i. Above 10^10,
    // |m-m0| <= 6/s^2 for every admitted J.
    I trunc(int i)const{return sym(1e-9)/X[i];}
    void scale_check()const {
        I a,b;
        for(int j=0;j<N;++j){
            auto occ=[&](I J){return inv(1+z[j]/(J*R[j]));};
            a=a+g[0][j]*(occ(I(.14,.84))-m0[j]);
            b=b+g[0][j]*(occ(I(1,6))-m0[j]);
        }
        if(!(a.h<-1e-8&&b.l>1e-8))cerr<<a<<" "<<b<<endl;
        check(a.h<-1e-8&&b.l>1e-8,"calibration");
    }
    void anchor_check(array<I,3> A)const{
        for(int k=0;k<3;++k){
            double b=Anchor::knot[k];
            I l,h;
            for(int j=0;j<N;++j){
                I s=z[j];
                auto f=[&](I t){return sq((50*t+21*b)/(21*t+50*b));};
                I J=I(min(1.,f(s.l).l),max(1.,f(s.h).h));
                auto occ=[&](I x){return inv(1+s/(x*R[j]));};
                l=l+g[0][j]*(occ(I(.15,high(A[k].l*J.h)))-m0[j]);
                h=h+g[0][j]*(occ(I(low(A[k].h*J.l),6))-m0[j]);
            }
            if(!(l.h<-1e-8&&h.l>1e-8))cerr<<k<<" "<<l<<" "<<h<<endl;
            check(l.h<-1e-8&&h.l>1e-8,"anchor limits");
        }
    }
    bool force(const Anchor& box,Row& y)const{
        vector<I> dm(N);
        I tot;
        for(int j=0;j<N;++j){
            I J,V;
            if(!box.bounds(z[j],J,V))return false;
            dm[j]=inv(1+z[j]/(J*R[j]))-m0[j];
            tot=tot+g[0][j]*dm[j];
        }
        tot=tot+trunc(0);
        if(!tot.contains(I(0)))return false;
        // Use the identity integral z_0 dm=0 with two trial multipliers.
        int a=N/2,b=N/2;
        double l=0;
        for(int j=0;j<N;++j){
            double u=l+max(0.,g[0][j].mid())*(dm[j].h-dm[j].l);
            if(l<=-tot.l&&u>=-tot.l)a=j;
            if(l<=tot.h&&u>=tot.h)b=j;
            l=u;
        }
        for(int i=1;i<M;++i){
            I p,pa,pb;
            double aa=0,bb=0;
            if(g[0][a].l>1e-18)aa=g[i][a].mid()/g[0][a].mid();
            if(g[0][b].l>1e-18)bb=g[i][b].mid()/g[0][b].mid();
            for(int j=0;j<N;++j){
                I G=g[i][j];
                p=p+G*dm[j];
                pa=pa+(G-aa*g[0][j])*dm[j];
                pb=pb+(G-bb*g[0][j])*dm[j];
            }
            y[i]=meet(p,meet(pa+aa*trunc(0),pb+bb*trunc(0)))+trunc(i);
            if(y[i].l>y[i].h)return false;
        }
        y[M]=y[M+1]=sym(.0004);
        return true;
    }
};

struct State {
    I m,v,h;
};
State hull(State a,State b){
    return {hull(a.m,b.m),hull(a.v,b.v),hull(a.h,b.h)};
}
using Line=vector<State>;

struct Solver:Grid {
    vector<Line> right;
    Line left,next;
    Row zeta;
    array<pair<int,int>,M+2> sl,sr;
    Solver(int den=128,int len=2090):Grid(den,len),right(M+2,Line(N)),left(N),next(N){
        check(power[0].h<1e-7&&power[N].l>1e7,"outer tails");
    }
    State read(const Line& t,int j,pair<int,int> sh,bool forward,int i)const{
        int a=j+sh.first,b=j+sh.second;
        int k=max(a,0);
        State out;
        if(k<=b&&k<N) {
            out=t[k];
            for(++k;k<=b&&k<N;++k)out=hull(out,t[k]);
        }
        if(a<0||b>=N){
            // Outside the frequency grid. For a right history use 0..1/z.
            // For an incoming left history use the parity information.
            I u=(forward? z[j]/zeta[i] : z[j]*zeta[i]);
            I m;
            if(forward)m=unit/u;
            else if(i==1)m=I(.1,8)/u;
            else if((i-1)%2==0)m=I(.02,2)/u;
            else {
                I t=I(.64,1.11)*u;
                m=inv(t+I(.02,8)/t);
            }
            State e{m,sym(1),sym(100)};
            out=(a>=N||b<0)?e:hull(out,e);
        }
        return out;
    }
    State advance(State a,I x,I f,I d)const {
        I k=a.m/(x+a.m);
        if(a.m.l>0)k=meet(k,inv(1+x/a.m));
        k=meet(k,unit);
        return {inv(x+a.m),meet(sym(1),1-k*(1+a.v)),-k*f*(a.h+a.v*d)};
    }
    bool compute(const Line& input,const Row& y,const Row& D,Row& result,int limit=M+2,bool reuse=false){
        // profile lies between zero and an interval of admissible velocities
        if(D[0].ab()>.16||D[0].h<D[0].l)return false;
        zeta[0]=expI(D[0]*unit);
        for(int i=1;i<M+2;++i){
            if(D[i].ab()>.25||D[i].h<D[i].l)return false;
            zeta[i]=ratio(i)*expI(unit*D[i]);
            if(zeta[i].l<.65||zeta[i].h>1.1||(i>=6&&zeta[i].h>.95))return false;
            sl[i]=shift(zeta[i]);
            sr[i]=shift(inv(zeta[i]));
            if(i>=M)check(sl[i].second<0&&sr[i].first>0&&zeta[i].h<.9,"shift");
        }
        // Right history for all cuts from M onward by descending frequencies.
        if(!reuse)for(int j=N-1;j>=0;--j)for(int i=M;i<M+2;++i){
            int k=M+(i==M);
            auto a=read(right[k],j,sr[k],true,k);
            right[i][j]=advance(a,z[j],rho,D[k]);
        }
        for(int i=reuse?limit-1:M-1;i>=0;--i)for(int j=0;j<N;++j){
            auto a=read(right[i+1],j,sr[i+1],true,i+1);
            right[i][j]=advance(a,z[j],1,D[i+1]);
        }
        // The triangular part of the differentiated equations.
        Row tail;
        tail[M]=tail[M+1]=sym(.00007);
        for(int i=M-1;i>=0;--i)
            tail[i]=zeta[i+1]*(tail[i+1]+y[i+1]*D[i+1]);
        for(int j=0;j<N;++j)left[j]={zeta[0]*input[j].m,input[j].v,-D[0]};

        for(int i=0;i<limit;++i){
            if(i>0&&i<=M){
                for(int j=0;j<N;++j){
                    auto a=read(left,j,sl[i],false,i);
                    next[j]=advance(a,z[j]*zeta[i],1,i>1?D[i-1]:I(0));
                }
                swap(left,next);
            }
            if(i==M){
                // Include the actual incoming history at M, then close both
                // parities under every permitted transition on the tail.
                for(int j=0;j<N;++j) {
                    auto a=read(next,j,sl[M],false,M);
                    left[j]=hull(left[j],advance(a,z[j]*zeta[M],inv(rho),D[M+1]));
                    auto b=read(left,j,sl[M+1],false,M+1);
                    next[j]=advance(b,z[j]*zeta[M+1],inv(rho),D[M]);
                }
            } else if(i==M+1)swap(left,next);
            I diag,off;
            for(int j=0;j<N;++j){
                State a=left[j],b=right[i][j];
                I w=Z(a.m*b.m)*weight[j];
                if(i>0){
                    diag=diag+w*a.v*b.v;
                    off=off+w*(a.v*b.h+b.v*a.h);
                }else{
                    diag=diag+w*b.v;
                    off=off+w*a.v*b.h;
                }
            }
            diag=diag+sym(1e-5);
            off=off+sym(.00002);
            if(diag.l<=0)return false;

            I val=i>0 ? y[i]+unit*tail[i]-off : off-unit*tail[i];
            result[i]=val/diag;

        }
        return true;
    }

    int test(const Anchor& a,const Row& y){
        Line input(N);
        for(int j=0;j<N;++j){
            I J,V;
            if(!a.bounds(z[j],J,V))return 1;
            input[j]={J/z[j],V,0};
        }
        Row D,A;
        for(int i=0;i<M;++i)D[i]=i<12 ? y[i]/I(.39) : sym(radius);
        D[M]=D[M+1]=sym(radius);
        int limit=12;
        for(int it=0;it<17;++it){
            if(!compute(input,y,D,A,limit,it>0&&limit<M))return -1;
            int count=0;
            for(int i=0;i<limit;++i)if(!(D[i].l<A[i].l&&D[i].h>A[i].h))++count;
            if(!count){if(limit==M+2)return it+2; limit=M+2;continue;}
            if(limit==M+2&&(A[M].ab()>=radius||A[M+1].ab()>=radius))return -2;
            for(int i=0;i<min(limit,M);++i){
                I B=A[i];
                double rad=0.00065+(B.h-B.l)*.05;
                if(i>=12&&D[i].contains(B))continue;
                if(it<3)D[i]=B;
                else {if(D[i].l>=B.l)D[i].l=B.l-rad; if(D[i].h<=B.h)D[i].h=B.h+rad;}
            }
        }
        return -3;
    }
};

struct Cover {
    Reference ref;
    Solver solver;
    int empty=0,ok=0,splits=0,bad=0,deepest=0;
    void visit(Anchor a,int depth=0){
        a.prepare();
        Row y;
        if(!ref.force(a,y)){++empty;return;}
        int result=(depth==0&&y[1].h-y[1].l>.021)?-4:solver.test(a,y);
        if(result>0){++ok;deepest=max(deepest,depth);return;}
        if(depth>=9){
            ++bad;
            cerr<<"failed at";
            for(I z:a.x)cerr<<' '<<z;
            cerr<<" reason "<<result<<" forcing "<<y[1]<<" "<<y[4]<<endl;
            return;
        }
        ++splits;
        int k=depth%3;
        double c=a.x[k].mid();
        Anchor b=a;
        a.x[k].h=c; b.x[k].l=c;
        visit(a,depth+1);visit(b,depth+1);
    }
    void run(int start,int end) {
        ref.scale_check();
        array<I,3> cut{{I(.1875,1),I(.3125,1.125),I(.5,1.5)}};
        ref.anchor_check(cut);
        for(int i=start;i<end;++i) {
            for(int j=max(i-1,5);j<18;++j){
                for(int k=max(j-1,8);k<24;++k){
                    auto bin=[](int t){return I(t,t+1)/16;};
                    Anchor a; a.x={bin(i),bin(j),bin(k)};
                    visit(a);
                }
                cerr<<i<<" "<<j<<" : checked "<<ok<<" empty "<<empty<<" splits "<<splits<<" depth "<<deepest<<" failed "<<bad<<endl;
            }
        }
        check(!bad,"cover");
        cout<<"verified "<<ok<<" inequalities on input cells, "<<empty<<" empty, "<<splits<<" subdivisions"<<endl;
    }
};
int main(int argc,char** argv){
    check(fegetround()==FE_TONEAREST,"rounding");
    Cover c;
    int lo=argc>1?atoi(argv[1]):3,hi=argc>2?atoi(argv[2]):16;
    check(3<=lo&&lo<hi&&hi<=16);
    c.run(lo,hi);
}
