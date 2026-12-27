// Interval check for ray-pure.md.
// leancap-run g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math ray-pure.cpp -o /tmp/ray-pure
#include <algorithm>
#include <array>
#include <cfloat>
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace std;
using F=long double;
static_assert(FLT_RADIX==2 && LDBL_MANT_DIG>=64 && FLT_EVAL_METHOD==0);
void check(bool ok,const char* msg){ if(!ok)throw runtime_error(msg); }
inline F lo(F x){return x-(0x1p-59L*abs(x)+1e-250L);}
inline F hi(F x){return x+(0x1p-59L*abs(x)+1e-250L);}
struct I{
 F l,h;
 I(F a=0):l(a),h(a){}
 I(F a,F b):l(a),h(b){}
 F ab()const{return max(abs(l),abs(h));}
};
I sym(F x){return {-x,x};}
I operator+(I x,I y){return {lo(x.l+y.l),hi(x.h+y.h)};}
I operator-(I x,I y){return {lo(x.l-y.h),hi(x.h-y.l)};}
I operator-(I x){return {-x.h,-x.l};}
I operator*(I x,I y){
 F a=x.l*y.l,b=x.l*y.h,c=x.h*y.l,d=x.h*y.h;
 return {lo(min(min(a,b),min(c,d))),hi(max(max(a,b),max(c,d)))};
}
I operator*(F v,I x){return v>=0?I(lo(v*x.l),hi(v*x.h)):I(lo(v*x.h),hi(v*x.l));}
I operator*(I x,F v){return v*x;}
I inv(I x){check(x.l>0,"positive divisor");return {lo(1/x.h),hi(1/x.l)};}
I operator/(I x,I y){return x*inv(y);}
I rt(I x){check(x.l>0,"positive root");return {lo(sqrtl(x.l)),hi(sqrtl(x.h))};}
I sq(I x){return {x.l>0?lo(x.l*x.l):x.h<0?lo(x.h*x.h):0,hi(x.ab()*x.ab())};}
I dec(F a){return I(a)+sym(1e-16L);}
I positive(I x){return {max(0.L,x.l),max(0.L,x.h)};}
I imin(I x,I y){return {min(x.l,y.l),min(x.h,y.h)};}
I logsmall(I r){ // 1<=r<1.15
 I y=(r-1)/(r+1),v=sq(y),s=0;
 for(int i=18;i>=0;i--)s=inv(I(2*i+1))+v*s;
 return 2*y*s+sym(1e-38L);
}
I expsmall(I x){ // |x|<=.25
 I s=1;
 for(int i=25;i>0;i--)s=1+x*s/i;
 return s+sym(1e-39L);
}
// a+b y+c y^2+d y^3 for |y|<=1. The last coefficient encloses the remainder.
struct J{
 I a,b,c,d;
 J(F s=0):a(s){}
 J(I A,I B,I C,I D):a(A),b(B),c(C),d(D){}
 I val()const{return a+sym(b.ab())+I(0,1)*c+sym(d.ab());}
};
J operator+(J x,J y){return {x.a+y.a,x.b+y.b,x.c+y.c,x.d+y.d};}
J operator-(J x,J y){return {x.a-y.a,x.b-y.b,x.c-y.c,x.d-y.d};}
J operator-(J x){return {-x.a,-x.b,-x.c,-x.d};}
J operator*(J x,J y){
 I z=x.a*y.d+x.b*y.c+x.c*y.b+x.d*y.a;
 I w=x.b*y.d+x.c*y.c+x.d*y.b;
 I v=x.c*y.d+x.d*y.c;
 return {x.a*y.a,x.a*y.b+x.b*y.a,x.a*y.c+x.b*y.b+x.c*y.a,z+sym(w.ab())+I(0,1)*v+sym((x.d*y.d).ab())};
}
J operator*(I x,J y){return {x*y.a,x*y.b,x*y.c,x*y.d};}
J operator*(F s,J y){return I(s)*y;}
J inv(J x){
 I a=inv(x.a),b=-x.b*sq(a),c=-(x.b*b+x.c*a)*a;
 I rem=x.d*a+x.c*b+x.b*c+sym((x.d*b+x.c*c).ab())+I(0,1)*x.d*c;
 return {a,b,c,-rem*inv(x.val())};
}
J operator/(J x,J y){return x*inv(y);}
J err(J x,F e){x.a=x.a+sym(e);return x;}

constexpr int M=512,N=190;
I cs[M];
void init(){
 I pi(3.141592653589793238L,3.141592653589793239L);
 for(int i=0;i<M;i++){
  I y=sq(pi*(2*min(i,M-i))/M);
  I v=1;
  for(int j=32;j>0;j--)v=1-v*y/((2*j)*(2*j-1));
  cs[i]=v+sym(1e-40L);
 }
}
using Row=array<I,N+1>;
struct Model{
 I r,h,t,omega,c,beta,alpha;
 Row C,U,P,T;
 void setup(J R){
  r=R.val();h=logsmall(r);
  J q=inv(R*R),o=(1+q)/(1-q),w=R/(R*R-1);
  omega=I(.5)*o.val();
  J u[N+5]{},v[N+5]{},a[N+5]{},p[N+5]{},l[N+5]{};
  J qi=1,w0=1,s=0,b=0,g=0;
  u[0]=v[0]=a[0]=p[0]=1;
  for(int i=0;i<=N+2;i++){
   J z=qi/w0;
   s=s+(2*i+1)*z;b=b+z;
   J y=1+q+q*q*w0;qi=qi*q;
   u[i+1]=-qi*qi/(q*w0*y);
   w0=y;a[i+1]=a[i]*R;p[i+1]=u[i+1]*a[i+1];
   v[i+1]=I(.5)*u[i+1]*(a[i+1]+inv(a[i+1]));
   g=g+2*u[i]*u[i+1];
  }
  J t2=2*o/err(s,1e-17L);
  t=rt(t2.val());c=t*(err(b,1e-18L).val()-1)/2;
  alpha=(o*(1+t2*err(g,1e-30L))).val();
  check(alpha.l>0&&alpha.h<.09L,"nu");
  I vmin=1,pw=1;
  for(int n=1;n<=N;n++){
   pw=pw*dec(1.19L);
   vmin=vmin+v[n].val()*(pw+inv(pw));
  }
  check(vmin.l>.02L,"strip");
  for(int j=0;j<=M/2;j++){
   J x=1;
   for(int n=1;n<=N;n++)x=x+(2*cs[j*n%M])*v[n];
   J y=inv(err(x,1e-24L));
   y=I((j==0||j==M/2)?1:2)*y;
   for(int n=0;n<=N+2;n++)l[n]=l[n]+cs[j*n%M]*y;
  }
  for(int n=0;n<=N+2;n++)l[n]=err((1.L/M)*l[n],1e-19L);
  beta=(t2-2*l[0]+2*l[1]).val()/t;
  check(beta.l>0,"beta");
  J m[N+2]{};
  for(int n=0;n<=N+1;n++)
   m[n]=o*l[n]-w*(l[abs(n-1)]+l[n+1]);
  for(int n=0;n<=N;n++){
   U[n]=l[n].val()/t;
   C[n]=(o*m[n]-w*(m[abs(n-1)]+m[n+1])-I(.5)*o*t2*(o*v[n]-w*(v[abs(n-1)]+v[n+1]))).val()/t;
   P[n]=(I(.5)*o*t2*u[n]/a[n]-m[n]).val()/t;
   T[n]=(I(.5)*o*t2*p[n]-m[n]).val()/t;
  }
 }
};
struct Slope {
 I H,ee;
 Row W;
 void set(I h){
  H=h;ee=expsmall(h);W[0]=1;
  for(int n=1;n<=N;n++)W[n]=W[n-1]*inv(ee);
 }
};
F verify(const Model& m,const Slope& s){
 auto [r,h,t,omega,c,beta,alpha,C,U,P,T]=m;
 I x=s.H,d=x-h;
 I S=0,K=0,fact=1;
 for(int k=1;k<=26;k++){
  fact=fact/k;
  if(k>=2){
   I term=fact;
   for(int i=2;i<k;i++)term=term*d;
   if(k%2)S=S+term;else K=K+term;
  }
 }
 S=S+sym(1e-36L);K=K+sym(1e-36L);
 I sc=1+d*S,sh=(r-inv(r))/2,ch=(r+inv(r))/2;
 I sx=(s.ee-inv(s.ee))/2,th=(r-1)/(r+1);
 I dc=sc+alpha*d*K;
 I vx=d*dc;
 check(dc.l>.98L&&dc.h<1.03L,"slope");
 I Z=c*(S+alpha*K)-U[1]*(1-sq(th))*(2*S-d*K-th*sc)/(2*(2+sq(d)*K+th*d*sc));
 I Zp=beta*(sh*(d*K-S)+ch*sc)/(2*sq(sh));
 check(Zp.l>0,"positive numerator");
 Z=Z+I(Zp.l)/I(sx.h);
 I p=dec(.04L),a=dec(.181L);
 I w=positive((-vx-p)/2);
 check(w.h<.048L,"max w");
 I invgap=w.h>0?inv(-d):I(0);
 I drift=w.h>0?imin(p*invgap,dc):dc;
 I W=w*invgap;
 I cost=a*sq(drift);
 I quad=U[0],mix=0;
 I k0=1;
 I rr=inv(r),aa0=expsmall(-I(h.l)),bb0=expsmall(-I(x.l)),a1=1,b1=1;
 I entropy=0;
 for(int n=1;n<=N;n++){
  k0=k0*rr;a1=a1*aa0;b1=b1*bb0;
  I y=s.W[n];
  F jj;
  I z=n*(I(h.l)-I(x.l));
  if(z.l>.01L||z.h<-.01L){
   // e^(-n h_min) J(n(h_min-H_min))
   jj=((b1-a1*(1+z))/sq(z)).h;
  }else jj=((2*k0+y)/6).h;
  cost=cost+2*n*n*positive(C[n])*I(jj);

  quad=quad+2*positive(U[n])*y;
  if(n==1){
   check(P[n].l>0&&T[n].l>-.238L&&T[n].h<0,"nearest signs");
   mix=mix+(P[n]+T[n])*(y-k0);
  }else if(n<=8){
   check(P[n].l>0&&T[n].h<0&&C[n].h<0,"entropy signs");
   entropy=entropy+k0*(sq(T[n])/(-C[n])+sq(P[n])/(-C[n]-dec(.048L)*P[n]));
  }else{
   mix=mix+(positive(P[n])+positive(T[n]))*(y-k0)+positive(-P[n])+positive(-T[n]);
  }
 }
 // Tails n>N
 cost=cost+dec(.0001L);
 quad=quad+dec(.000001L);
 mix=mix+dec(.000001L);
 cost=cost+sq(W)*(quad+entropy+dec(.83L))+2*W*mix*invgap;
 return (Z-cost).l;
}
#ifndef RAY_CHARGE
int main(){
 init();
 constexpr int B=32,L=500;
 F low=100;
 for(int j=0;j<B;j++){
  J R(dec(1.141L)+dec(.004L)*(2*j+1)/(2*B),dec(.004L)/(2*B),0,0);
  Model m;m.setup(R);
  for(int k=0;k<L;k++){
   Slope s;s.set(I(k,k+1)/(4*L));
   F w=verify(m,s);
   if(w<low){
    low=w;
    if(low<=.001)cerr<<"new minimum "<<low<<" r="<<m.r.l<<" H="<<s.H.l<<endl;
   }
  }
 }
 cout<<"checked "<<B<<" by "<<L<<", margin "<<low<<endl;
 check(low>.0001L,"positive margin");
}
#endif
