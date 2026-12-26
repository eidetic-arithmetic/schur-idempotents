// Constants for the two-site comparison. See ray-pair.md.
// g++ -O3 -std=c++17 -fno-fast-math -ffp-contract=off ray-pair.cpp -o /tmp/ray-pair
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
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
I operator/(I a,I b){return a*inv(b);}
I rt(I a){return I(lo(sqrt(a.l)),hi(sqrt(a.h)));}

constexpr int M=256,N=84;
I cs[M];
void prepare(){
 const I pi(3.141592653589793,3.141592653589794);
 for (int k=0;k<M;k++){
  I y=sq(pi*(2*min(k,M-k))/M);
  I c=1;
  for (int j=24;j>0;j--)c=1-c*y/((2*j-1)*(2*j));
  cs[k]=c+sym(1e-22);
 }
}
I cubic(I p,I q,I r,I s,I x){return p+x*(q+x*(r+s*x));}
I dec(double x){return I(x)+sym(1e-14);}

I verify(I r) {
 // Reference coefficients at q=r^(-2). Variable z denotes nu=(X0^2)_{01}.
 I q=inv(sq(r)),D=1+q,oq=1-q,qq=sq(q);
 I sqi=1,qi=1,sum=0,B=0,p=1,A=1,v[N+1]{},u[N+1]{}; u[0]=1;
 for(int k=0;k<=180;k++){
  sum=sum+(2*k+1)*qi/sqi; B=B+qi/sqi;
  qi=qi*q;
  I tmp=sqi;
  sqi=sqi+p*q+p*qq;
  p=p*qq;
  if(k<N){
    A=A*r;
    u[k+1]=-(p/q)/(tmp*sqi);v[k+1]=u[k+1]*(A+inv(A));
  }
 }
 I t=rt((2*D/oq)/(sum+sym(1e-15)));
 I b=t*(B+sym(1e-16))/2,cc=b-t/2;
 I z=2*u[1];
 for(int k=1;k<N;k++)z=z+2*u[k]*u[k+1];
 z=sq(t)*z+sym(1e-22);

 // Fourier coefficients of the inverse symbol of V.
 I vmin=1,pw=1;
 for(int k=1;k<=N;k++){
  pw=pw*dec(1.1);
  vmin=vmin+v[k]*(pw+inv(pw))/2;
 }
 check(vmin.l>.05,"V minimum");
 I A1=0,A2=0;
 for(int j=0;j<=M/2;j++){
  I y=1;
  for(int k=1;k<=N;k++)y=y+cs[(k*j)%M]*v[k];
  I a=I((j==0||j==M/2)?1:2)/(y+sym(1e-12));
  A1=A1+a*(1+cs[j]); A2=A2+a*(1-cs[j]);
 }
 I m1=t/(A1/M+sym(3e-8)),m2=t/(A2/M+sym(3e-8));
 I m=(m1+m2)/2,n=(m1-m2)/2;

 // Polynomial coefficients for f.
 I s=sq(r),d=s-1;
 I p0=m*sq(cc)/(2*s);
 I p1=cc/(r*d)*(1-m*t+r*n*t-z*(s+1)/2);
 I p2=p0*(s+1)+2*n*b*cc/r+(m*sq(t)*(s+1)-2*r*n*sq(t)-2*t*(s+1))/sq(d);
 I p3=r*cc/d*(m*t-1-n*t/r+z*(s+1)/(2*s));
 I p4=m*sq(cc)/2;
 // Multiply F by x^2(x^2-1)/(x-r)^2, then subtract c x^2(x^2-1), x=1+y
 I c=dec(.15);
 I a0=p0+p1+p2+p3+p4,a1=p1+2*p2+3*p3+4*p4-2*c;
 I a2=p2+3*p3+6*p4-5*c,a3=p3+4*p4-4*c,a4=p4-c;

 auto positive=[&](I s,I t){
  I dx=dec(.15)-t;
  I b1=a1+2*dx,b2=a2+5*dx,b3=a3+4*dx,b4=a4+dx;
   I g=cubic(b1,b2,b3,b4,s)*s+a0;
   I f=cubic(b1,2*b2,3*b3,4*b4,s),w=b2+3*b3*s+6*b4*sq(s);
   check(g.l>0&&f.l>0&&w.l>0&&b3.l>0&&b4.l>0,"shift");
  };
 positive(dec(.45),dec(.161));positive(dec(.70),dec(.175));
 I e=dec(.15);
 I f=a0+e*cubic(a1,a2,a3,a4,e),g=cubic(a1,2*a2,3*a3,4*a4,e),zq=a2+3*a3*e+6*a4*sq(e);
 check(f.l>0&&a2.l>0&&a3.l>0&&a4.l>0&&g.h<0&&(4*f*zq-sq(g)).l>0,"polynomial");

 // Check both cubic numerators for f1 and f2.
 I gsum[300]{};
 for (int side:{0,1}){
  I g0=m*cc/(2*r),g3=m*cc/2;
  I g1=r*p1/(2*cc)+(side?n*cc/r:I(0));
  I g2=p3/(2*cc)+(side?I(0):n*cc);
  for(int j=0;j<300;j++){
   I x=I(1)+I(j,j+1)/100;
   I val=cubic(g0,g1,g2,g3,x)/sq(x);
   check(val.l>0);
   if(j<70){
    if(j<15) check(val.h+1e-8<(side?.48:.42),"g<1.15");
    if(j<45) check(val.h+1e-8<(side?.54:.42),"g<1.45");
    check(val.h+1e-8<(side?.61:.44),"g<1.7");
   }else{
    gsum[j]=gsum[j]+val;
    if(side)check((dec(.043)*gsum[j]-dec(.085)*(x-r)).h<0,"g large");
   }
  }
 }

 // Entries of U0 D^(-1) and of the residual N.
 I e0=cc*r,e1=cc/r;
 I x0=b*m+e0*n,x1=b*n+e0*m,y0=b*n+e1*m,y1=b*m+e1*n;
 I A11=b-x0*b-x1*e0,A22=b-y1*b-y0*e1,A12=(e0+e1)/2-x0*e1-x1*b;
 I U=A11+A22+2*A12 ;
 check(max(A11.h,A22.h)<.06699&&(U/(2*d)).h<.4099,"residual");
 check(x0.l>.8001&&x1.l>0&&x1.h<.07999&&y1.l>.8001&&y0.l>-.13999&&y0.h<0,"entries");
 check((4*A12).l>2*max(A11.h,A22.h)&&U.l>2*max(A11.h,A22.h),"small H");
 return t;
}

int main(){
 prepare();
 constexpr int splits=16384;
 check(verify(dec(1.141)).h<1.27507412&&verify(dec(1.145)).l>1.27515907,"range");
 for(int j=0;j<splits;j++)verify(dec(1.141)+I(j,j+1)*dec(.004)/splits);
 cout<<"checked "<<splits<<" intervals\n";
}
