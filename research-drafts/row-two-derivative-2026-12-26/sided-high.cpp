// Calibrated continuation and all singleton prices. See sided-high.tex.
// g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off sided-high.cpp -o high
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
constexpr int M=44;                   // beginning of the tail
constexpr double radius=.014;
const I rho=I(199)/200;
using Row=array<I,M+2>;
int LOW,CONSTANT,ROOT;
I r,q;
void select_strip(int p){
    const int list[8]={340,327,315,302,288,275,275,275};
    LOW=740+8*p; CONSTANT=list[p];
    ROOT=1;
    while((ROOT+1)*(ROOT+1)<=1000*CONSTANT)++ROOT;
    r=I(LOW,LOW+8)/1000;
    q=sq(r);
}

I ratio(int i){
    return i%2 ? I((2*I(q.l)/(1+I(q.l))).l,(2*I(q.h)/(1+I(q.h))).h) : (1+q)/2;
}

struct Grid {
    int n,N;
    vector<I> power,z,weight;
    explicit Grid(int len):n(len),N(2*n),power(N+1),z(N),weight(N){ power[n]=1; }
};

struct Anchor {
    array<I,3> x; double gap=0.2;
    static constexpr double knot[3]={.375,1,3};
    // Two observations of a complete Bernstein function.  The pole bounds
    // are for the probability reweighted by each pole's contribution to
    // the difference of these observations.
    struct Pair {
        I u,v,d,A,B;
        Pair()=default;
        Pair(I p,I r,I a,I b):u(p),v(r),d(b-a) {
            A=0;B=1e100;
            if(d.l<=0)return;
            I c=I(CONSTANT)/1000;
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
        J=I(gap,6); V=I(0.32,1);
        for(int k=0;k<3;++k){
            // Use the ratio of the extreme single-pole values.
            double b=knot[k];
            auto f=[&](I t){return sq((1000*t+ROOT*b)/(ROOT*t+1000*b));};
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
    vector<I> R,m0,J0;
    vector<vector<I>> g;
    Row X;
    Reference():Grid(320),R(N),m0(N),J0(N),g(M,vector<I>(N)){
        I factor=expI(I(1)/10);
        for(int j=n;j<N;++j)power[j+1]=power[j]*factor;
        for(int j=n;j>0;--j)power[j-1]=power[j]/factor;
        for(int j=0;j<N;++j) z[j]=power[j],weight[j]=z[j]/10;
        check(power[0].h<1e-13&&power[N-1].l>1e13,"reference tails");
        constexpr int nr=250,nl=72;
        for(int split=0;split<16;++split){
        I q=sq(I(2*LOW+split,2*LOW+1+split)/2000);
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
            put(J0[j],L*s);put(m0[j], inv(1+inv(L*m)));
            I a=weight[j];
            for(int i=0;i<M;++i){
                put(g[i][j],a*V[i]/mass[i]);
                a=-a*K[i];
            }
        }}
    }
    // Includes the strip quadrature error and the omitted log-grid tails.
    I trunc(int i)const{return sym(2e-12)/X[i];}
    void scale_check()const {
        I a,b;
        for(int j=0;j<N;++j){
            auto occ=[&](I J){return inv(1+z[j]/(J*R[j]));};
            a=a+g[0][j]*(occ(I(.20,.84))-m0[j]);
            b=b+g[0][j]*(occ(I(1.5,6))-m0[j]);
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
                auto f=[&](I t){return sq((1000*t+ROOT*b)/(ROOT*t+1000*b));};
                I J=I(min(1.,f(s.l).l),max(1.,f(s.h).h));
                auto occ=[&](I x){return inv(1+s/(x*R[j]));};
                l=l+g[0][j]*(occ(I(.2,high(A[k].l*J.h)))-m0[j]);
                h=h+g[0][j]*(occ(I(low(A[k].h*J.l),6))-m0[j]);
            }
            if(!(l.h<-1e-8&&h.l>1e-8))cerr<<k<<" "<<l<<" "<<h<<endl;
            check(l.h<-1e-8&&h.l>1e-8,"anchor limits");
        }
    }
    bool force(Anchor& box,Row& y)const{
        vector<I> Jvalues(N);
        box.gap=.20;
        for(int j=0;j<N;++j){
            I V;
            if(!box.bounds(z[j],Jvalues[j],V))return false;
        }
        // A calibration needs a large enough J(infinity). If a cap is
        // impossible, it gives a new lower bound at every frequency.
        double bot=.84,top=6;
        for(int it=0;it<11;it++){
            double mid=(bot+top)/2;
            I u=trunc(0);
            for(int j=0;j<N;++j){
                I J=Jvalues[j];
                J.h=min(J.h,mid);
                if(J.h<J.l){u=I(-1);break;}
                u=u+g[0][j]*(inv(1+z[j]/(J*R[j]))-m0[j]);
            }
            if(u.h<0)bot=mid;
            else top=mid;
        }
        box.gap=(I(bot)*I(CONSTANT)/1000).l;
        vector<I> dm(N);
        I tot;
        for(int j=0;j<N;++j){
            I J,V;
            if(!box.bounds(z[j],J,V))return false;
            dm[j]=inv(1+z[j]/(J*R[j]))-m0[j];
            I d=z[j]/R[j];
            dm[j]=meet(dm[j],(J-J0[j])*d/((J+d)*(J0[j]+d)));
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
        y[M]=y[M+1]=sym(.00021);
        return true;
    }
};

struct State {
    I m,v,h,hn,far;  // message, slope, total history, nearest coefficient, rest
};
State hull(State a,State b){
    return {hull(a.m,b.m),hull(a.v,b.v),hull(a.h,b.h),hull(a.hn,b.hn),hull(a.far,b.far)};
}
using Line=vector<State>;

struct Solver:Grid {
    vector<Line> right;

    Line left,next;
    Row zeta,prices,Jmin,Jmax,start;
    I len;
    struct Shifts {vector<pair<int,int>> t;};
    array<Shifts,M+2> sl,sr;
    // Enclose the new bins reached by each frequency shift.
    void shifts(I e,Shifts& out){
        int a=0,b=0;
        out.t.resize(N);
        for(int j=0;j<N;++j){
            I target=z[j]*e;
            while(a<N && power[a+1].h<target.l)++a;
            while(b<N && power[b+1].l<=target.h)++b;
            out.t[j]={power[0].h>=target.l?-1:a,power[0].l>target.h?-1:b};
        }
    }
    Solver():Grid(702),right(M+2,Line(N)),left(N),next(N){
        for(int j=0;j<n;++j){
            int d=j<416?128:j<584?48:11;
            I f=1+I(1)/d;
            power[n+j+1]=power[n+j]*f; power[n-j-1]=power[n-j]/f;
            weight[n+j]=power[n+j]/d; weight[n-j-1]=power[n-j-1]/d;
        }
        for(int j=0;j<N;++j)z[j]=I(power[j].l,power[j+1].h);
        check(power[0].h<1e-7&&power[N].l>1e7,"outer tails");
    }
    State read(const Line& t,int j,const Shifts& shift,bool forward,int i)const{
        int a=shift.t[j].first,b=shift.t[j].second;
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
                I t=I(.49,1.11)*u;
                m=inv(t+I(.02,8)/t);
            }
            State e{m,sym(1),sym(20),sym(2),sym(20)};
            out=(a>=N||b<0)?e:hull(out,e);
        }
        return out;
    }
    State advance(State a,I x,I f,I d,bool first=false)const {
        I k=a.m/(x+a.m);
        if(a.m.l>0)k=meet(k,inv(1+x/a.m));
        k=meet(k,unit);
        return {inv(x+a.m),meet(sym(1),1-k*(1+a.v)),meet(sym(20),-k*f*(a.h+a.v*d)),-k*f*(first?I(-1):a.v),first?I(0):-k*f*a.h};
    }
    bool compute(const Line& input,const Row& y,const Row& D,Row& result,int limit=M+2,bool reuse=false){
        // profile lies between zero and an interval of admissible velocities
        if(D[0].ab()>.16||D[0].h<D[0].l)return false;
        zeta[0]=expI(start[0]+D[0]*(unit*len));
        for(int i=1;i<M+2;++i){
            if(D[i].ab()>.25||D[i].h<D[i].l)return false;
            zeta[i]=ratio(i)*expI(start[i]+(unit*len)*D[i]);
            if(zeta[i].l<.51||zeta[i].h>1.1||(i>=6&&zeta[i].h>.95))return false;
            if(!reuse||i<=limit)shifts(zeta[i],sl[i]);
            if(!reuse||i<=limit)shifts(inv(zeta[i]),sr[i]);
            if(i>=M&&!reuse)for(int j=0;j<N;++j)
                check(sl[i].t[j].second<j&&sr[i].t[j].first>j&&zeta[i].h<.9,"shift");
        }
        Jmin[0]=I(0.2)*zeta[0];Jmax[0]=6*zeta[0];
        for(int i=2;i<=M;i+=2){
            Jmin[i]=inv(zeta[i]*(1+zeta[i-1]/Jmin[i-2]));
            Jmax[i]=inv(zeta[i]);
        }
        // Right history for all cuts from M onward by descending frequencies.
        if(!reuse)for(int j=N-1;j>=0;--j)for(int i=M;i<M+2;++i){
            int k=M+(i==M);
            auto a=read(right[k],j,sr[k],true,k);
            right[i][j]=advance(a,z[j],rho,D[k]);right[i][j].m.h=min(right[i][j].m.h,1.41);
        }
        for(int i=reuse?limit-1:M-1;i>=0;--i)for(int j=0;j<N;++j){
            auto a=read(right[i+1],j,sr[i+1],true,i+1);
            right[i][j]=advance(a,z[j],1,D[i+1]);right[i][j].m.h=min(right[i][j].m.h,1.41);
        }
        // The triangular part of the differentiated equations.
        Row tail;
        tail[M]=tail[M+1]=sym(.00003);
        for(int i=M-1;i>=0;--i)
            tail[i]=zeta[i+1]*(tail[i+1]+y[i+1]*D[i+1]);
        for(int j=0;j<N;++j)left[j]={zeta[0]*input[j].m,input[j].v,-D[0],0,0};

        for(int i=0;i<limit;++i){
            if(i>0&&i<=M){
                for(int j=0;j<N;++j){
                    auto a=read(left,j,sl[i],false,i);
                    next[j]=advance(a,z[j]*zeta[i],1,i>1?D[i-1]:I(0),i==1);
                }
                if(i%2==0)for(int j=0;j<N;++j)next[j].m=meet(next[j].m,I(Jmin[i].l,Jmax[i].h)/z[j]);
                swap(left,next);
            }
            if(i==M){
                // Include the actual incoming history at M, then close both
                // parities under every permitted transition on the tail.
                for(int j=0;j<N;++j) {
                    auto a=read(next,j,sl[M],false,M);
                    left[j]=hull(left[j],advance(a,z[j]*zeta[M],inv(rho),D[M+1]));
                    if((zeta[M]*(1+zeta[M+1]/.3)).h<3.3)
                        left[j].m=meet(left[j].m,I(min(.3,Jmin[M].l),Jmax[M].h)/z[j]);
                    auto b=read(left,j,sl[M+1],false,M+1);
                    next[j]=advance(b,z[j]*zeta[M+1],inv(rho),D[M]);
                }
            } else if(i==M+1)swap(left,next);
            // Integrate the coefficients of the two nearest velocities
            // before multiplying them by their uncertainty intervals.
            I diag,off,price,an,bn;
            for(int j=0;j<N;++j){
                State a=left[j],b=right[i][j];
                I w=Z(a.m*b.m)*weight[j];
                if(limit==M+2&&i%2==0)price=price+weight[j]*inv(z[j]*(inv(b.m)+a.m));
                bn=bn+w*a.v*b.hn;
                if(i>0){
                    an=an+w*b.v*a.hn;
                    diag=diag+w*a.v*b.v;
                    off=off+w*(a.v*b.far+b.v*a.far);
                }else{
                    diag=diag+w*b.v;
                    off=off+w*a.v*b.far;
                }
            }
            diag=diag+sym(1e-5);
            off=off+sym(.00002);
            if(i==M)off=off+an*hull(D[M-1],D[M+1]);
            else if(i>0)off=off+an*D[i-1];
            off=off+bn*(i==M+1?D[M]:D[i+1]);
            if(diag.l<=0)return false;

            I val=i>0 ? y[i]+unit*tail[i]-off : off-unit*tail[i];
            result[i]=val/diag;
            if(limit==M+2&&i%2==0)prices[i]=(price+sym(.00001))/I(1.570796326794896,1.570796326794897);

        }
        return true;
    }

    int test(const Anchor& a,const Row& y){
        Line input(N);
        for(int j=0;j<N;++j){
            I J,V;
            if(!a.bounds(z[j],J,V))return 0;
            input[j]={J/z[j],V,0,0,0};
        }
        Row D,A;
        start.fill(0);
        // Cover theta by one or two equal subintervals. Carry a certified
        // box for the solution at each previous endpoint in start[].
        int steps=y[1].l<-.012?2:1;
        len=I(1)/steps;
        for(int part=0;part<steps;part++){
            bool done=false;
            for(int i=0;i<M;++i)D[i]=i<16 ? y[i]/I(.39) : sym(radius);
            D[M]=D[M+1]=sym(radius);
            int limit=16;
            for(int it=0;it<32;++it){
                if(!compute(input,y,D,A,limit,it>0&&limit<M))return -1;
                int count=0;
                for(int i=0;i<limit;++i)if(!(D[i].l<A[i].l&&D[i].h>A[i].h))++count;
                if(!count){
                    if(limit==M+2){
                        for(int j=0;j<=M;j+=2)if(prices[j].h>=1.2782)return -5;
                        if(part+1==steps)return it+2;
                        for(int i=0;i<=M+1;++i)start[i]=start[i]+len*D[i];
                        done=true; break;
                    }
                    limit=M+2;
                    continue;
                }
                if(limit==M+2&&(A[M].ab()>=radius||A[M+1].ab()>=radius))return -2;
                for(int i=0;i<min(limit,M);++i){
                    I B=A[i];
                    double rad=0.0004+(B.h-B.l)*.035;
                    if(i>=16&&D[i].contains(B))continue;
                    if(it<2)D[i]=B;
                    else {
                        if(D[i].l>=B.l)D[i].l=B.l-rad+min(0.,B.l-D[i].l)*.40;
                        if(D[i].h<=B.h)D[i].h=B.h+rad+max(0.,B.h-D[i].h)*.40;
                    }
                }
            }
            if(!done)return -3;
        }
        return -4;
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
        int result=(depth<3&&y[1].h-y[1].l>.0205)?-4:solver.test(a,y);
        if(!result){++empty;return;}
        if(result>0){++ok;deepest=max(deepest,depth);return;}
        if(depth>=12){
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
        array<I,3> cut{{I(.25,1.125),I(.375,1.1875),I(.5,1.4375)}};
        ref.anchor_check(cut);
        for(int i=start;i<end;++i) {
            for(int j=max(i-1,6);j<19;++j){
                for(int k=max(j-1,8);k<23;++k){
                    auto bin=[](int t){return I(t,t+1)/16;};
                    Anchor a; a.x={bin(i),bin(j),bin(k)};
                    visit(a);
                }
            }
            cerr<<i<<" checked "<<ok<<" empty "<<empty<<" splits "<<splits<<" depth "<<deepest<<" failed "<<bad<<endl;
        }
        check(!bad,"cover");
        cout<<"verified "<<ok<<" inequalities on input cells, "<<empty<<" empty, "<<splits<<" subdivisions"<<endl;
    }
};
int main(int argc,char**argv){
    check(fegetround()==FE_TONEAREST,"rounding");
    int lo=argc>1?atoi(argv[1]):0,hi=argc>2?atoi(argv[2]):8;
    check(0<=lo&&lo<hi&&hi<=8);
    int a=argc>3?atoi(argv[3]):4,b=argc>4?atoi(argv[4]):18;
    check(4<=a&&a<b&&b<=18);
    for(int p=lo;p<hi;p++){
        select_strip(p); cerr<<"strip "<<p<<endl;
        Cover c;
        c.run(a,b);
    }
}
