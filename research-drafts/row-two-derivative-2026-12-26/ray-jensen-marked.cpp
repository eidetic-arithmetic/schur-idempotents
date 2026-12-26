// Variable-tilt comparison. See ray-jensen-marked.md.
// The basic interval routines follow ray-periods.cpp.
#include <algorithm>
#include <array>
#include <cfenv>
#include <cfloat>
#include <cmath>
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
I power(I a,int k){
    if(k<0)return inv(power(a,-k));
    I y=1;
    for(;k;k/=2,a=a*a)if(k%2)y=y*a;
    return y;
}

I operator/(I x,I y){return x*inv(y);}

I ex(double x){
 I y=x;
 int k=0;
 while(y.ab()>.5)y=y*.5,k++;
 I z=1;
 for(int j=19;j>0;j--) z=1+z*y/j;
 z=z+sym(1e-23);
 while(k--)z=z*z;
 return z;
}
I ex(I x){return {ex(x.l).l,ex(x.h).h};}
struct EW{
 I e,x,p;
 EW(double v){
  if(abs(v)<.4){
   I U=v; p=1;
   for(int j=20;j>=2;j--)p=(1+U*p)/j;
   p=p+sym(1e-23); x=1+U*p; e=1+U*x;
  }else{
   e=ex(v);x=(e-1)*(v>0?inv(I(v)):-inv(I(-v)));p=(x-1)*(v>0?inv(I(v)):-inv(I(-v)));
  }
 }
 EW(I v){
  EW a(v.l),b(v.h);e={a.e.l,b.e.h};x={a.x.l,b.x.h};p={a.p.l,b.p.h};
 }
};

I rt(I x){check(x.l>=0,"sqrt");return {lo(sqrt(x.l)),hi(sqrt(x.h))};}
constexpr int N=240, J=115, K=110, T=140, NC=2*N+J+T+1;
struct Coeff {
    I ar[NC+1],br[NC+1];
    Coeff(I q) {
        I r=rt(q), u=1;
        for (int j=1;j<=NC;j++) {
            I v=u*sq(q);
            ar[j]=j==1? -r/(1+q):r*(1-u*q/sq(q))*q/(1-v);
            br[j]=r*(1-u*q)/(1-v);
            u=v;
        }
    }
    I trial(double b)const{
        I x=1,s=0;
        for (int j=1;j<=145;j++){
            I y=x*br[j]*b;
            s=s+x*(2*y-x);
            x=y;
        }
        return s+sym(1e-15);
    }
    I root()const{
        double l=.855,h=.877;
        for (int i=0;i<42;i++){
            double v=.5*(l+h),x=1,s=0;
            for (int j=1;j<=145;j++){
                double y=x*br[j].mid()*v;
                s+=x*(2*y-x);x=y;
            }
            if(s>0)h=v;else l=v;
        }
        l-=1e-12;h+=1e-12;
        check(l>.855&&h<.877&&trial(l).h<0&&trial(h).l>0,"root");
        return {l,h};
    }
};
struct Data {
    I q,beta,a[NC+1],b[NC+1],sa,sb,mass,c,chi,kappa,f,g;
    Data(I q0,const Coeff &L,const Coeff&R,I be,const Data *first=nullptr,const Data *last=nullptr):q(q0),beta(be){
        I ia=0,ib=0,jb=0;sa=1;sb=1;a[0]=1;b[0]=1;
        for (int j=1;j<=NC;j++){
           I ar=j==1?I(R.ar[j].l,L.ar[j].h):I(L.ar[j].l,R.ar[j].h);
            a[j]=a[j-1]*beta*ar;
            b[j]=b[j-1]*beta*I(L.br[j].l,R.br[j].h);
            sa=sa+sq(a[j]);sb=sb+sq(b[j]);
            ia=ia+j*sq(a[j]);ib=ib+j*sq(b[j]);
            jb=jb+(2*j-1)*b[j]*b[j-1];
        }
        for(auto p:{&sa,&sb,&ia,&ib,&jb})*p=*p+sym(1e-21);
        c=rt(sa*sb);kappa=c/sa;
        chi=(1+q)/(2*rt(q));
        mass=(beta+1/beta)/chi-1;
        if(first&&last){
            check(mass.meet({first->mass.l,last->mass.h}),"marked mass");
        }
        I slope=chi*beta/(1-sq(beta));
        f=c*(mass*slope*(.5-2*ia/sa)-.5);
        g=-2*c*(mass-1)*slope*(jb-ib)/sb;
    }
};
struct Ref {
    Coeff L,R;
    Data left,right,span;
    Ref(I q):L(q.l),R(q.h),left(q.l,L,L,L.root()),right(q.h,R,R,R.root()),
        span(q,L,R,{right.beta.l,left.beta.h},&left,&right){}
};
struct Filter{
 I b[2*K+1];
 Filter(){
    I q=.768,sum=0,y=0;
    for(int j=160;j>=0;j--){
        y=y+power(q,j)/(1-power(q,2*j+1));
        if(j<=K){
            sum=sum+(j?2:1)*y;
            b[K+j]=b[K-j]=y;
        }
    }
    for(auto &a:b){a=a/sum;check(a.h/a.l<1.0000000001);}
 }
 I bound(int n,I h,I lam,I v[],I &L)const{
   I center=sym(300*power(.861,n+2*J).h);
   I norm=I(center.ab());
   auto w=[&](int i)->I{return i>=0?v[i]:-v[-i-1];};
   I y[2*K+2*J+N]={};
   for(int k=-J;k<n+J;k++){
     I u=w(k)*w(k-n);
     center=center+u;
     norm=norm+u.ab();
     if(n<=80){
      for(int j=0;j<=2*K;j++)y[j+k+J]=y[j+k+J]+u*b[j];
     }
   }
   L=-lam*center;
   if(n>80)return 2*norm*lam/h;
   I p=I(0,300*power(.861,n+2*J).h);
   for(int j=0;j<n+2*J+2*K;j++){
     I a=y[j];
     if(j>=J+K&&j<J+K+n)a=a-center/n;
     p=p+a.ab();
   }
   return p*lam/h;
 }
};
struct Factors{
 I x,L,V,m,A,r;
 pair<double,double> solve(int n,int steps)const{
    double mn=1e8,mx=0;
    for(int j=0;j<steps;j++){
       I y=I(j,j+1)/steps;I eta=(1.4*n)*y/(1+(1.4*n)*(1-y));
       I d=eta-A;
       EW u(-d),v(-2*d);
       I r0=r*u.e,R=sq(r0);
       I U=-2*r*v.x;
       I p1=r*(2*V*v.x+L*(u.x-u.e/A));
       I p2=-4*V*v.p+L*(u.x/A-u.p);
       I Z=m*x*U*R+p1;
       I iw=inv(m*(1+sq(R)));
       I cost=m*sq(x*U)+2*x*p2-sq(Z)*iw;
       I penalty=x*u.x+r0*Z*iw;
       mn=min(mn,cost.l);mx=max(mx,penalty.ab());
    }
    return {mn,mx};
 }
};
Filter filter;
double solve(I h,int steps){
  I r=ex(-h),q=sq(r);
  check(q.l>.767&&q.h<.961,"ratio");
  Ref ref(q);auto &d=ref.span;
  I lam=d.f/(d.f-d.g);
  check(lam.meet({0,1}),"lambda");
  check(d.kappa.l>1&&d.kappa.h<2&&d.mass.h<1.03,"normalization");
  I m=.24*(1+lam);
  I xmax=1;
  for(int j=1;j<=T;j++)xmax=xmax+(j%2?-1:1)*d.a[j];
  xmax=d.kappa*sq(xmax+sym(1e-7));
  check(xmax.l>1.96&&xmax.h<2.04,"xmax");
  constexpr int NN=2*N+J;
  I X[NN+1],Y[NN+1],v[NN+1],U[NN+1],W[NN+1];
  for(int n=0;n<=NN;n++){
    I a=0,b=0,c=0;
    for(int j=0;j<=T;j++){
       a=a+d.a[j]*d.a[j+n];
       I b1=d.b[j]*d.b[j+n];
       b=b+b1;
       c=c+b1*(1-d.beta*I(ref.L.br[n+j+1].l,ref.R.br[n+j+1].h));
    }
    I eps=sym(1e-16*power(.861,n).h);
    X[n]=d.kappa*a+eps;
    Y[n]=b/d.kappa+eps;
    v[n]=c/d.kappa+eps;
    if(n>0){U[n]=X[n]/(1+power(q,n)); W[n]=(v[n]-v[n-1])/(1+power(q,n));}
  }
  X[0]=Y[0]=d.c;
  U[0]=W[0]=.5*d.c;
  I total=0,extra=0;
  for(int n=1;n<=N;n++){
    I V=U[0]*Y[n],Z=W[0]*Y[n],p=1;
    for(int j=1;j<=n+J;j++){
       p=p*q;
       I G=Y[n+j]+p*Y[abs(n-j)]; V=V+U[j]*G; Z=Z+W[j]*G;
    }
    V=V+lam*Z+sym(2000*power(.861,n+2*J).h);
    I L,wn=filter.bound(n,h,lam,v,L);
    Factors f{-X[n],L,V,m,n*h,power(r,n)};
    auto [mn,mx]=f.solve(n,n<50?steps:n<90?steps/6:1);
    if(n!=1)mn=min(0.,mn);
    total=total+n*n*I(mn);
    extra=extra+2*n*wn*mx+sq(wn)/(2*m);
  }
  return (total-extra).l;
}
int main(){
  check(fegetround()==FE_TONEAREST);
  int boxes=0;
  double worst=1e10;
  const int steps=120;
  for(double l=.020;l<.13196;){
    double w=l<.045?.0002:l<.075?.0001:l<.115?.00005:.0001;
    double r=min(.13196,l+w);
    double margin=solve({l,r},steps);
    if(!(margin>.0011))cout<<"failed "<<l<<" "<<margin<<endl;
    check(margin>.0011,"direction bound");
    worst=min(worst,margin);l=r;++boxes;
  }
  cout<<boxes<<" boxes, "<<steps<<" directional intervals, worst "<<worst<<endl;
}
