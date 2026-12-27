// Inverse-Gram diagonal estimate. See ray-diagonal.md.
// The arithmetic and the bare reference formulas are those of ray-pair.cpp.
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

#include <array>

constexpr int U=74;
constexpr int V=2*U+1;
constexpr int TT=4*U;
using Row=array<I,V>;
using Mat=array<Row,V>;

void ldlt(Mat& a,int n) {
 for(int i=0;i<n;i++){
  check(a[i][i].l>0,"positive pivot");
  I r=inv(a[i][i]);
  for(int j=i+1;j<n;j++){
   I c=r*a[j][i];
   for(int k=j;k<n;k++) a[k][j]=a[k][j]-c*a[k][i];
  }
 }
}
I rho_check(I q) {
 I p[TT+1], g[TT+1], B[TT+1], A[TT+1], d[TT+1];
 p[0]=1;d[0]=1;
 for(int i=1;i<=TT;i++){
  p[i]=p[i-1]*q;
  d[i]=d[i-1]*(q*q)+q+1;
 }
 I S=0;
 for(int i=0;i<=TT;i++){
  g[i]=p[i]/d[i];S=S+(2*i+1)*g[i];
 }
 I t=rt( (2*(1+q)/(1-q))/(S+sym(1e-26)) );
 B[TT]=t*g[TT]/2+sym(1e-27);
 for(int i=TT-1;i>=0;i--) B[i]=B[i+1]+t*g[i]/2;
 A[0]=t;
 I alpha=0;
 for(int i=1;i<=2*U;i++){
  A[i]=-t*p[2*i-1]/(d[i]*d[i-1]);
  alpha=alpha-2*i*i*A[i];
 }
 I c=t*(1-q)/(1+q);
 check((alpha*c).l>.65,"alpha");
 I L=4.5,k=1+2*L/(1-q),s=L*(1+q)/(2*q);
 check(k.l>38.9&&k.h<40,"k");
 check(c.l>.165,"row sum");

 Mat K{},T{},Z{};
 for(int i=-U;i<=U;i++) for(int j=-U;j<=U;j++){
  int h=abs(i),n=abs(j);
  if(i==0)K[i+U][j+U]=j==0?B[0]-t:B[n]-L*(1-q)/q*t*g[n]/2;
  else if(j==0)K[i+U][j+U]=A[h]*(s-(1+L));
  else if(i*j<0)K[i+U][j+U]=A[h+n]*s*(inv(p[n])-p[n]);
 }
 for(int i=-U;i<=U;i++)for(int j=-U;j<=U;j++){
  I z=0;
  for(int h=-U;h<=U;h++)if(h==0||j==0||h*j<0) z=z+B[abs(i-h)]*K[h+U][j+U];
  T[i+U][j+U]=z;
 }

 // upper bound the sum of absolute autocorrelations with all |i|,|j|<=U.
 I J[4*U+1]{};
 for(int i=-U;i<=U;i++)for(int j=-U;j<=U;j++){
  I a=K[i+U][j+U];
  if(a.l==0&&a.h==0)continue;
  for(int n=-U-min(i,j);n<=U-max(i,j);n++)J[n+2*U]=J[n+2*U]+a*T[i+n+U][j+n+U];
 }
 I e=0;for(auto x:J)e=e+x.ab();

 // Lower bound the central principal square of the normalized operator.
 I u[V];
 for(int i=-U;i<=U;i++)u[i+U]=inv(rt(i==0?1+L:s*p[abs(i)]));
 for(int i=0;i<V;i++)for(int j=0;j<=i;j++)
  Z[i][j]=T[i][j]*u[i]*u[j]+(i==j?dec(.39):I(0));
 ldlt(Z,V);
 return e;
}
I radial(I r) {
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
 check((t-b).h<.01,"gap");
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

 I a0=p0+p1+p2+p3+p4,a1=p1+2*p2+3*p3+4*p4;
 I a2=p2+3*p3+6*p4,a3=p3+4*p4;
 I f1[4]={m*cc/(2*r),r*p1/(2*cc),p3/(2*cc)+n*cc,m*cc/2};
 I f2[4]={m*cc/(2*r),r*p1/(2*cc)+n*cc/r,p3/(2*cc),m*cc/2};
 I worst=50;
 for(int j=0;j<600;j++){
  I y=I(j,j+1)/2000,x=1+y;
  I P=a0+y*cubic(a1,a2,a3,p4,y);
  I b0=dec(.03),u=dec(.0392),aa=dec(.185),loss=0;
  for(auto& g : {f1,f2}){
   I G=cubic(g[0],g[1],g[2],g[3],x)/sq(x);
   check(G.l>.1,"positive slope");
   I t=r-x;
   I l=2*aa*sq(G+(t.h>0?dec(.016):I(0)));
   if((2*t*G-u).h>=0){
    I h=inv(t);
    I q=u*(b0-aa*u);
    I z=b0*G/q;
    I o=b0*G*h-q*sq(h)/2;
    if(h.h>=z.l&&h.l<=z.h)o=sq(b0*G)/(2*q);
    l.h=max(l.h,o.h);
   }
   loss=loss+l;
  }
  I bound=P-sq(x)*(sq(x)-1)*(loss+dec(.001));
  if(bound.l<worst.l)worst=bound;
 }
 return worst;
}
int main(){
 constexpr int splits=160;
 double top=0;
 for(int j=0;j<splits;j++){
  I q=dec(.763)+dec(.006)*I(j,j+1)/splits;
  top=max(top,rho_check(q).h);
 }
 check(top<1.19,"diagonal cost");
 cout<<"checked "<<splits<<" operator intervals, upper estimate "<<top<<endl;
 prepare();
 constexpr int parts=16384;
 I low=100,rmin=0;
 for(int j=0;j<parts;j++){
  I r=dec(1.141)+I(j,j+1)*dec(.004)/parts;
  I v=radial(r);
  if(v.l<low.l){low=v;rmin=r;}
 }
 cout<<"checked "<<parts<<" radial intervals, margin "<<low.l<<" at "<<rmin.l<<endl;
 check(low.l>0,"radial loss");
}
