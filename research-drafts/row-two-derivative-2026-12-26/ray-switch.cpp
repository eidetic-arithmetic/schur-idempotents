// Uniform price and cut tests for a distant first singleton.
// Includes the interval arithmetic and cut recursion of dormant.cpp.
#define DORMANT_LIBRARY
#include "dormant.cpp"
#include <array>
#include <fstream>

namespace transfer {
constexpr int N=140, gap=196, deg=11, subdivisions=40;
constexpr I scale=100000000000000LL;
using Poly=std::array<I,deg+1>;
using Series=std::array<Poly,2*N+1>;
Series coefficients[5];
constexpr int cap=N+2*gap+1;
constexpr int width=2*cap+2;
L down(L x){ return std::nextafter(x,-HUGE_VALL); }
L up(L x){ return std::nextafter(x,HUGE_VALL); }
struct Real {
 L a=0,b=0;
 Real()=default;
 Real(L v):a(v),b(v){}
 Real(L x,L y):a(x),b(y){}
 Real operator+(Real x) const {return {down(a+x.a),up(b+x.b)};}
 Real operator*(Real x) const {
    return {down(min(min(a*x.a,a*x.b),min(b*x.a,b*x.b))),
            up(max(max(a*x.a,a*x.b),max(b*x.a,b*x.b)))};
 }
 Real operator/(L x) const {need(x>0);return {down(a/x),up(b/x)};}
 X box() const {need(a>0,"positive");return {a,b};}
};

void tables(){
 std::ifstream input("ray-switch.dat");
 // Power coefficients in v=(2000*q-1107-54*piece)/27.
 Poly T[deg+1]{};
 T[0][0]=T[1][1]=1;
 for(int i=2;i<=deg;i++) for(int j=0;j<=i;j++)
    T[i][j]=(j?2*T[i-1][j-1]:0)-T[i-2][j];
 for(auto& p:coefficients)for(int i=0;i<=2*N;i++){
    for(int j=0;j<=deg;j++){
        I x;need(bool(input>>x),"data");
        need(std::abs(L(x))<(j?4.e12L:2.e14L),"coefficient size");
        for(int k=0;k<=j;k++)p[i][k]+=T[j][k]*x;
    }
    // Enclose value on [-1,1], derivative on |v|<=1.1.
    Real v(p[i][0]),d(0),mult(1);
    for(int j=1;j<=deg;j++){
        L u=std::abs(L(p[i][j]));
        v=v+Real(-u,u);
        d=d+Real(j*u)*mult;
        mult=mult*Real(11)/10;
    }
    v=v/scale;d=d/scale;
    if(i<2*N)
        need(v.a>.68L && v.b<1.12L && d.b<.022L,"ratio polynomial");
    else
        need(v.a>.16L && v.b<.22L && d.b<.004L,"singleton polynomial");
 }
}

struct Ratios{
    X q,t,leaf,a,b;
    X core[2*N];
    X ratio(int i) const {
        if(i>-N && i<=N)return core[i+N-1];
        return ((i%2!=0)!=(i>0))?a:b;
    }
    Ratios(int piece,Real v){
        q=((Real(1107+54*piece)+v*Real(27))/2000).box();
        a=(one+q)/X(2);b=q/a;
        auto& p=coefficients[piece];
        for(int i=0;i<=2*N;i++){
            Real u(p[i][deg]);
            for(int k=deg-1;k>=0;k--)u=u*v+Real(p[i][k]);
            (i==2*N?leaf:core[i])=(u/scale).box();
        }
        X s(0),r(1),u=q;
        for(int j=0;j<160;j++){
            s=s+r*(one+u)/one.minus(u)/one.minus(u);
            r=r*q;u=u*q*q;
        }
        X v2=X(2)*(one+q)/one.minus(q)/one.minus(q)/(s+X(0,1e-23L));
        t=X(lo(std::sqrt(v2.l)),hi(std::sqrt(v2.h)));
        need(t.l>1.27 && t.h<1.30);
    }
};

void geometry(const Ratios& r) {
    // Check each product extended by a full group of 64 ratios.
    for(int i=-N-65;i<=N+2;i++){
        X a(1),b(1),s(0),t(0);
        for(int k=0;k<64;k++){
            s=s+a;t=t+b;
            X p=r.ratio(i+k),w=r.ratio(i+63-k);
            need(p.l>.68L && p.h<1.12L);
            a=a*p*X(1008)/X(1000);
            b=b*w*X(1008)/X(1000);
            need(a.h<3 && b.h<3,"short growth");
        }
        need(a.h*128<1 && s.h<21 && t.h<21,"block");
    }
}

Real node(int k){
    I n[]={9951847266721970,9569403357322088,8819212643483550,7730104533627370,
           6343932841636455,4713967368259978,2902846772544623,980171403295607};
    Real v=Real(n[k%8]-12,n[k%8]+12)/10000000000000000LL;
    auto T16=[](Real t){
        for(int i=0;i<4;i++)t=Real(2)*t*t+Real(-1);
        return t;
    };
    need((T16(v.a)*T16(v.b)).b<0,"node");
    return k<8?v:Real(-1)*v;
}

struct Extremes{
    double l,h;
    Extremes():l(0),h(0){}
    Extremes(double a,double b):l(a),h(b){}
    Extremes operator+(Extremes x) const{return {l+x.l,h+x.h};}
    Extremes operator+(double a)const{return {l+a,h+a};}
    Extremes recip()const{return {1/h,1/l};}
};

struct Prices {
    double residual=0,slack=1,inner=1;
    double dualmin[width],dualmax[width];
    void reset(){
        std::fill(dualmin,dualmin+width,10.);
        std::fill(dualmax,dualmax+width,-10.);
    }
    void envelopes(){
        for(int i=0;i<width;i++)if(dualmin[i]<10){
            double a=dualmin[i],b=dualmax[i];
            double low=(a+b)*.5-2.8*(b-a);
            inner=min(inner,low);
            if(!(low>.00275))cout<<"dual envelope "<<i<<" : "<<a<<' '<<b<<' '<<low<<endl;
            need(low>.00275,"dual interpolation");
        }
    }
    void run(const Ratios& r,int first,int last,int a,int b){
        // first, last are the boundary sites. Return the full interval
        // for each output with the four extremal boundary choices.
        int n=last-first,mark=(first<0 && last>0)?-first:0;
        need(n+1<width && first<a && last>b);
        bool kink=first<0 && last>0;
        int length=n+1+kink;
        X y[width];double z[width],s[width]{};
        int m=n/2;
        y[m]=one;
        for(int i=m;i<n;i++)y[i+1]=y[i]*r.ratio(i+first+1);
        for(int i=m;i>0;i--)y[i-1]=y[i]/r.ratio(i+first);
        if(kink)y[n+1]=y[mark]*r.leaf;
        vector<int> tests;
        for(int i=0;i<length;i++){
           need(y[i].l>1e-91L && y[i].h<1e91L && y[i].h/y[i].l<1.00000000000005L,"masses");
           z[i]=double(y[i].l);
           if(i>n || (a<=first+i && first+i<=b)){
                tests.push_back(i);
                need(z[i]>1e-55 && z[i]<1e55);
           }
        }
        Extremes left[width],right[width],v[width],g[width],c[width];
        double u=1;
        for(int i=0;i<820;i++)u/=1.25;
        for(int k=-820;k<=820;k++,u*=1.25){
           for(int i=0;i<length;i++)s[i]=u/z[i];
           for(int i=0;i<=n;i++)
              v[i]=Extremes(s[i],s[i]);
           if(kink)v[mark]=v[mark]+1/s[n+1];
           left[1]={1/(2048*s[0]),1/s[0]};
           for(int i=1;i<n-1;i++)left[i+1]=(left[i]+v[i]).recip();
           right[n-1]={0,1/s[n]};
           for(int i=n-1;i>1;i--)right[i-1]=(right[i]+v[i]).recip();
           for(int i:tests){
               Extremes w;
               if(i>n)w=(left[mark]+right[mark]+s[mark]).recip();
               else{
                   w=left[i]+right[i];
                   if(i==mark)w=w+1/s[n+1];
               }
               auto m=(w+s[i]).recip();
               g[i]=g[i]+Extremes(s[i]*w.l*m.h,s[i]*w.h*m.l);
               c[i]=c[i]+m;
           }
        }
        constexpr double h=.142057596842945922;
        for(int i:tests){
           double e=max(double(r.t.h)-h*g[i].l,h*g[i].h-double(r.t.l));
           if(!(e<4e-12))cout<<"price error "<<i+first<<" in "<<first<<" to "<<last<<" : "<<e<<endl;
           need(e<4e-12,"price");
           residual=max(residual,e);
           if(i<=n && i+first>0 && (i+first)%2==0){
              double gap0=double(r.t.l)-h*c[i].h;
              slack=min(slack,gap0);
              int index=i+first;
              need(index<width);
              dualmin[index]=min(dualmin[index],gap0);
              dualmax[index]=max(dualmax[index],double(r.t.h)-h*c[i].l);
              need(gap0>.0036,"dual");
           }
        }
    }
    void test(const Ratios& r){
        run(r,-N-2*gap,N+2*gap+1,-N-gap,N+gap);
        run(r,-N-2*gap-2,-N,-N-gap-2,-N-gap-1);
        run(r,N+1,N+2*gap+2,N+gap+1,N+gap+2);
    }
};

void check_nodes(int piece,int start,int stop){
    Prices p;
    for(int j=start;j<stop;j++){
       p.reset();
       for(int k=0;k<16;k++){
           Real v=(Real(2*j+1-subdivisions)+node(k))/subdivisions;
           Ratios r(piece,v);
           need(r.t.h-r.t.l<1e-14L);
           p.test(r);
       }
       p.envelopes();
       if(j==start||j+1==stop||(j+1)%10==0)
           cout<<"piece "<<piece<<" through "<<j<<" residual "<<p.residual
               <<" slack "<<p.slack<<" envelope "<<p.inner<<" sec "<<std::clock()/double(CLOCKS_PER_SEC)<<endl;
    }
}


constexpr int rad=122, block=40;

X enlarge(X x) {
    X factor=X(1000003)/X(1000000);
    return X((x/factor).l,(x*factor).h);
}
Chart local(const Ratios& r,int a,int b){
    int first=a-rad,last=b+rad;
    while(!(first<0 && first%2==0) && !(first>0 && first%2!=0))first--;
    int n=last-first;
    int m=(a+b-2*first)/2;
    bool kink=first<0 && last>0;
    Chart z{n,kink?-first:-1,true,{},{}};
    X s=one;
    for(int i=1;i<=m;i++)s=s*enlarge(r.ratio(first+i));
    vector<X> y(n+1);
    y[m]=X(s.l);
    for(int i=m;i>0;i--)y[i-1]=y[i]/enlarge(r.ratio(first+i));
    for(int i=m;i<n;i++)y[i+1]=y[i]*enlarge(r.ratio(first+i+1));
    for(int i=0;i<=n;i++)
        z.push(i-1,y[i],first+i>=a && first+i<=b,false);
    if(kink)z.push(-first,y[-first]*enlarge(r.leaf),a<=0 && b>=0,false,3);
    return z;
}

void check_cuts(int piece,int start,int stop,int cells,int mesh){
    for(int j=start;j<stop;j++){
       Real v=Real(2*j-cells,2*j+2-cells)/cells;
       Ratios r(piece,v);
       geometry(r);
       Margin p;
       p.mesh=mesh;
       // Blocks start at -N-rad. Pure flanks beyond the central blocks
       // are covered by one additional chart of each parity type.
       for(int a=-N-rad;a<=N+rad;a+=block)
           p.run(local(r,a,a+block-1));
       p.run(local(r,-N-rad-2,-N-rad-1));
       p.run(local(r,N+rad+2,N+rad+3));
       cout<<"piece "<<piece<<" cell "<<j<<" of "<<cells
           <<" margin "<<p.margin<<" sec "<<std::clock()/double(CLOCKS_PER_SEC)<<endl;
    }
}

} // namespace transfer
int main(int argc,char** argv){
    std::feclearexcept(FE_ALL_EXCEPT);
    need(std::fegetround()==FE_TONEAREST);
    transfer::tables();
    if(argc==1){
        for(int i=0;i<5;i++){
            transfer::check_nodes(i,0,40);
            transfer::check_cuts(i,0,40,40,55);
        }
        need(!std::fetestexcept(FE_OVERFLOW|FE_INVALID|FE_DIVBYZERO),"arithmetic");
        cout<<"verified 3200 nodes and 200 cells"<<endl;
        return 0;
    }
    need(argc>=2);
    int piece=std::stoi(argv[1]);
    need(piece>=0 && piece<5);
    int start=argc>=3?std::stoi(argv[2]):0,stop=argc>=4?std::stoi(argv[3]):transfer::subdivisions;
    if(argc>=6)transfer::check_cuts(piece,start,stop,std::stoi(argv[4]),std::stoi(argv[5]));
    else transfer::check_nodes(piece,start,stop);
    need(!std::fetestexcept(FE_OVERFLOW|FE_INVALID|FE_DIVBYZERO),"arithmetic");
}
