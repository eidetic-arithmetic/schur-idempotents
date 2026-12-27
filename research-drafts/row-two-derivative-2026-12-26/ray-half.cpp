// One-sided transport of symmetric matrices. See ray-half.md.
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
I rat(int n,int d=1){return I(n)/d;}
const I c=rat(237,1000),tmax=rat(127516,100000);
const I lambda=rat(5,3),L=rat(1582,1000);
const I bet0=rat(21,100);
void lambda_test(){
 check((lambda/(lambda-1)).h<sq(L).l);
 check(sq(rat(841,1000)).h < (4*rat(77,100)*rat(23,100)).l);
 for(int i=22900;i<77100;i++){
  I h=I(i,i+1)/100000;
  I Q=((lambda-1)*(1-c)/(c*h)-rat(77,100)/(1-h))/rat(1841,1000);
  if(Q.h<1.5)continue;
  I U=1+inv(I(Q.h));
  I v=i<50000?h:1-h;
  I z=tmax*h-(U-1)*(rat(1233,1000)-tmax*v);
  if(z.h<=0)continue;
  check((z*tmax).h<1);
  check((c*sq(h*(1-z*tmax))-sq(z*(1-c))*U*(1-h)).l>0,"lambda");
 }
}
constexpr int N=100,J=75,A=32,G=125,F=4;
struct Box {
 I q,t=I(1.275,1.27517),rp[N+J+5],r[N+J+5],b[G+A+5],z[G+A+5];
 I g[N+2];
 Box(I q):q(q){
   for(int i=1;i<=N+J+3;i++){
     rp[i]=(1-sq(q))*power(q,2*i-1)/(1-power(q,2*i));
     r[i]=q-rp[i];
   }
   r[1]=0;
   z[G+A+1]=I(0,1e-50);
   for(int i=G+A;i>=0;i--){
     z[i]=z[i+1]+t*.5*(1-q)*power(q,3*i+1)/(1-power(q,2*i+1));
     b[i]=z[i]+.5*t*power(q,i);
   }
   check(b[0].h<1.3);
 }
 void contraction(){
   I k=inv(1+2*bet0);
   I d[N+2],e[N+2];
   for(int i=1;i<=N;i++){
      d[i]=(i>1?1+sq(q):I(1))*(k-sq(r[i]));
      e[i]=q*(k-r[i]*r[i+1]);
      check(e[i].l>0);
   }
   constexpr int n=22;
   check(((k-sq(q))*sq(1-q)).l>(4*rp[n-1]).h);
   I w=e[n-1];
   for(int i=n-1;i>=1;i--){
      w=d[i]-sq(e[i])/w;
      check(w.l>0,"contraction");
   }
 }
 I entry(int n,int m){
   int i=n-m;
   return .5*t*power(q,i-1)*rp[n]*(1-q*r[m])+
       (1+r[n]*r[m])*z[i]-r[n]*z[i-1]-r[m]*z[i+1];
 }
 void gersh(){
   for(int n=1;n<=N+1;n++){
     if(n==N+1){
       for(int i=n-J;i<=n+J;i++){
          rp[i]=I(0,rp[i].h);
          r[i]=q-rp[i];
       }
     }
     I u=(1+sq(r[n]))*b[0]-2*r[n]*b[1];
     for(int m=max(n-J,1);m<=n+J;m++)if(m!=n){
       int a=abs(n-m);
       I h=.5*(power(L,a)+power(L,-a));
       u=u-h*entry(max(n,m),min(n,m)).ab();
     }
     g[n]=u-rat(1,10000000);
   }
 }
 I jj(int n){
   I h[G+1],e[F+1][F+2];
   for(int i=1;i<=G;i++){
     h[i]=.5*t*power(q,i+n-1)*rp[n]+z[i+n]-r[n]*z[i+n-1];
   }
   for(int i=1;i<=F;i++){
     for(int j=1;j<=F;j++)e[i][j]=b[abs(i-j)].mid();
     e[i][F+1]=h[i].mid();
   }
   // Choose any test vector. The following solve serves only to pick it.
   for(int i=1;i<=F;i++){
     double d=e[i][i].l;
     for(int j=i;j<=F+1;j++)e[i][j]=e[i][j].l/d;
     for(int l=1;l<=F;l++)if(l!=i){
       double v=e[l][i].l;
       for(int j=i;j<=F+1;j++)e[l][j]=e[l][j].l-v*e[i][j].l;
     }
   }
   I v=0,w=0;
   for(int i=1;i<=G;i++){
      I a=h[i];
      for(int j=1;j<=F;j++){
         check(e[j][F+1].ab()<2.);
         a=a-b[abs(i-j)]*e[j][F+1];
      }
      if(i<=F)v=v+(h[i]+a)*e[i][F+1];
      w=w+sq(a);
   }
   return v+rat(26,10)*(w+I(0,1e-23));
 }
 double test(I C,I reserve){
    contraction();gersh();
    for(int n=1;n<=N+1;n++)check(g[n].l>(reserve+rat(6,100)).h,"margin");
    I tau=rat(3,10),k=(1-2*tau)/(4*tau*bet0),v=tau+(1-2*tau)*k*.5;
    I sum[2];
    for(int n=1;n<=A;n++){
       I y=jj(n);
       for(int i=0;i<2;i++){
         I x=i/lambda;
         double w=0;
         for(I s:{I(1),power(L,n)}){
           I u=sq(s*(1-k*x)+inv(s))*.25/(1-C-v*x)+sq(s)*x/(8*tau*bet0);
           w=max(w,u.h);
         }
         sum[i]=sum[i]+I(w)*y/(g[n]-reserve);
       }
    }
    return max(sum[0].h,sum[1].h);
 }
};
#ifndef RAY_HALF_LIBRARY
int main(){
 check(fegetround()==FE_TONEAREST);
 lambda_test();
 constexpr int boxes=100;
 double worst=0,tail=1;
 for(int i=0;i<boxes;i++){
   I q=rat(763,1000)+rat(6,1000)*I(i,i+1)/boxes;
   Box b(q);
   worst=max(worst,b.test(rat(55,100),rat(1,64)));
   tail=min(tail,b.g[N+1].l);
 }
 check(worst<.96,"Schur bound");
 cout<<"boxes "<<boxes<<" worst "<<worst<<" g tail "<<tail<<endl;
}
#endif
