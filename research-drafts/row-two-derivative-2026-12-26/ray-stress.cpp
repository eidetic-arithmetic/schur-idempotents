// Two-response tangent pressure test. See ray-stress.md.
#include <algorithm>
#include <array>
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
using namespace std;
void check(bool ok,const char* msg="check failed"){if(!ok)throw runtime_error(msg);}
static_assert(FLT_RADIX==2 && DBL_MANT_DIG==53 && FLT_EVAL_METHOD==0);
static_assert(numeric_limits<double>::is_iec559);
constexpr double tiny=1e-210,eps=0x1p-45;
// Degree two interval Taylor forms, two independent variables in [-1,1].
struct J{
 double m,x,y,e,p,q,r;
 J(double m=0,double x=0,double y=0,double e=0,double p=0,double q=0,double r=0):
   m(m),x(x),y(y),e(e),p(p),q(q),r(r){}
 double high()const{return abs(p)+abs(q)+abs(r)+e;}
 double rad()const{return (abs(x)+abs(y)+high())*(1+eps)+tiny;}
 double hi()const{return m+rad()+eps*abs(m)+tiny;}
 double lo()const{return m-rad()-eps*abs(m)-tiny;}
 double ab()const{return abs(m)+rad()+eps*abs(m)+tiny;}
};
J operator+(J a,J b){
 J t(a.m+b.m,a.x+b.x,a.y+b.y,a.e+b.e,a.p+b.p,a.q+b.q,a.r+b.r);
 t.e+=eps*t.ab()+tiny; return t;
}
J operator-(J a){return {-a.m,-a.x,-a.y,a.e,-a.p,-a.q,-a.r};}
J operator-(J a,J b){return a+(-b);}
J operator*(J a,J b){
 double z=abs(a.m)*b.e+a.e*abs(b.m)+a.high()*b.rad()+a.rad()*b.high();
 return {a.m*b.m,a.m*b.x+a.x*b.m,a.m*b.y+a.y*b.m,
  z*(1+eps)+eps*a.ab()*b.ab()+tiny,
  a.m*b.p+a.p*b.m+a.x*b.x,
  a.m*b.q+a.q*b.m+a.x*b.y+a.y*b.x,
  a.m*b.r+a.r*b.m+a.y*b.y};
}
J func(J a,double f,double d,double u,double v,double extra){
 double h=a.rad();
 double err=abs(d)*a.e+2*abs(u)*a.high()*h+v*h*h*h;
 return {f,d*a.x,d*a.y,
   err*(1+eps)+eps*(abs(f)+abs(d)*h+abs(u)*h*h)+extra+tiny,
   d*a.p+u*a.x*a.x,d*a.q+2*u*a.x*a.y,d*a.r+u*a.y*a.y};
}
J inv(J a){
 double l=a.lo();check(l>0,"positive reciprocal");double t=1/a.m;
 return func(a,t,-t*t,t*t*t,t*t*t/l,0);
}
J operator/(J a,J b){return a*inv(b);}
J sq(J a){return a*a;}
J root(J a){
 double l=a.lo();check(l>0,"positive root");double z=sqrt(a.m);
 return func(a,z,.5/z,-.125/(a.m*z),1/(16*l*l*sqrt(l)),0);
}
// log(1+m) by a reduced twice-atanh series.
double logarithm(double m){
 double z=m/(2+m);int n=0;
 if(abs(m)>.5){double t=frexp(1+m,&n);z=(t-1)/(t+1);}
 double a=z*z,u=1./41;
 for(int j=39;j>=1;j-=2)u=1./j+a*u;
 return 2*z*u+n*0.69314718055994530942;
}
J lg(J a){
 double l=1+a.lo()-eps;check(l>.05,"log domain");double t=1/(1+a.m);
 return func(a,logarithm(a.m),t,-.5*t*t,1/(3*l*l*l),8*eps*a.ab());
}
J parallel_sum(J a,J b){
 check(a.m>=0&&b.m>=0,"parallel signs");
 double z=a.m+b.m,p=b.m/z,u=a.m/z;
 double l=a.lo()+b.lo()-eps*z;check(l>0,"parallel domain");
 double D=p*a.rad()+u*b.rad(),H=p*a.high()+u*b.high();
 double x=p*a.x-u*b.x,y=p*a.y-u*b.y;
 double e=p*p*a.e+u*u*b.e+2*D*H/z+D*D*(a.rad()+b.rad())/(z*l);
 return {a.m*p,p*p*a.x+u*u*b.x,p*p*a.y+u*u*b.y,
   e*(1+eps)+eps*(p*a.ab()+u*b.ab())+tiny,
   p*p*a.p+u*u*b.p-x*x/z,p*p*a.q+u*u*b.q-2*x*y/z,p*p*a.r+u*u*b.r-y*y/z};
}
// Strip determinant, independent of quadrature.
J f0(J x,J t){return sq(x)/(sq(x)+sq(t));}
J hhi(J x){J y=sq(x);return inv(.259+y+.864*y/(.666+y));}
void strip(){
 double low=100;
 J c=.987,q=.762,Q=.770;
 for(int n=0;n<=2048;n++){
  J l=n/512.,u=l+1./512;
  auto top=[&](J a){return n==2048?J(1):f0(u,a);};
  J a=1-.61*top(.12)-.15*top(.5),b=.33+.21*f0(l/Q,.12)+.88*f0(l/Q,.5);
  auto inc=[&](J t){
   J end=n==2048?J(1):f0(u/q,t);
   return (inv(q)-1)*top(t)/c+(1-sq(q))*end*(1-f0(l,t))/(q*sq(c));
  };
  J z=inv(root(1+4*sq(J(.871))*hhi(l)*hhi(l/Q)/(sq(c)*q)));
  J g2=(1+sq(z)-1.898*z)/(1+sq(z)+1.898*z);
  J h=(inv(q)-1)*.16+.35*inc(.12)+1.1*inc(.5);
  J A=a*(c-g2/(c*q))-.002;
  J B=b*(c/Q-g2/c)-.002;
  J D=A*B-g2*sq(h);
  check(A.lo()>.05&&B.lo()>.05&&g2.hi()<.68,"strip margins");
  low=min(low,D.lo());
 }
 cout<<"strip determinant "<<low<<endl;check(low>.005);
}
constexpr int N=3328, K=16, T=3392, M=2*T+1;
using Vec=array<J,M>;
struct Green{
 Vec g,v,delta;
 void make(const Vec& s,J q){
  J f=2/(1+q),iq=inv(q); static Vec B,U;
  for(int j=0;j<M;j++){
   J t=s[j],src=q*sq(t);
   J z=j<K?iq*f*(1-q)+J(0,0,0,1e-25):iq*B[j-K];
   J d=j<K?J(0,0,0,1e-25):iq*U[j-K];
   B[j]=parallel_sum(f,z+src);
   U[j]=sq(f/(f+z+src))*(2*src+d);
  }
  static Vec C,V;
  for(int j=M-1;j>=0;j--){
   J t=s[j],src=iq*iq*sq(t);
   J z=j+K>=M?q*f+J(0,0,0,1e-25):C[j+K];
   J d=j+K>=M?J(0,0,0,1e-25):V[j+K];
   C[j]=q*parallel_sum(f,z+src);
   V[j]=q*sq(f/(f+z+src))*(2*src+d);
   J h=inv(sq(t)+B[j]+C[j]);
   g[j]=h;v[j]=-1+h*(2*sq(t)+U[j]+V[j]);delta[j]=h*(B[j]-U[j]);
  }
 }
};
using Row=array<J,5>;
Row operator+(const Row& x,const Row& y){Row z;for(int i=0;i<5;i++)z[i]=x[i]+y[i];return z;}
Row operator-(const Row& x,const Row& y){Row z;for(int i=0;i<5;i++)z[i]=x[i]-y[i];return z;}
Row operator*(J a,const Row& x){Row z;for(int i=0;i<5;i++)z[i]=a*x[i];return z;}
using Mat=array<Row,5>;
void prod(Mat& H,const Row& x,const Row& y){
 for(int i=0;i<5;i++)for(int j=0;j<5;j++)H[i][j]=H[i][j]+x[i]*y[j]+x[j]*y[i];
}
void bal(Mat& H,J t,J s,const Row& x,const Row& y){
 J l=f0(s,.12),u=f0(s,.5);
 J a=-1+.61*l+.15*u,b=.33+.21*l+.88*u,c=-.16-.35*l+1.1*u;
 prod(H,x,t*(.5*a*x+c*y));prod(H,y,t*.5*b*y);
}
double box(double lo,double hi){
 J a((lo+hi)/2,(hi-lo)/2,0,1e-15),ia=inv(a);
 J q=sq(sq(sq(sq(a)))),d=2*q/(1+q),iq=inv(q);
 check(q.lo()>.762&&q.hi()<.770,"q range");
 static Vec grid;grid[T]=1;
 for(int n=1;n<=T;n++)grid[T-n]=a*grid[T-n+1],grid[T+n]=ia*grid[T+n-1];
 static Green G;G.make(grid,q);
 J mu=-lg(a-1)*J(0.63661977236758134308,0,0,1e-16);
 const Row x={1},y={0,1},R={0,0,1},W={0,0,0,1},Z={0,0,0,0,1};
 const Row le={0,0,.89,-2.885,.17},lp={0,0,-.98,-.205,1.675};
 J L[3][3]={};
 for(int n=T-N;n<=T+N;n++){
  J s=grid[n],h=G.g[n],k=G.g[n+K]*iq,v=G.v[n+K],p=G.delta[n+K];
  J z=2/(1+root(1+4*sq(d)*h*k)),g=sq(d)*h*k*sq(z),b=d*h*z,c=d*k*z;
  Row u=g*x-p*R+k*d*sq(1-b)*W+k*Z;
  Row a0=g*y-g*(p+v)*R+h*d*sq(1-c)*W+g*k*Z;
  Row w=v*R-u-y;
  Row ce=(-h)*(x+a0)+k*w-2*b*k*((1-b)*W-z*x+w);
  Row cp=v*u+p*(u+y);
  Mat H={};bal(H,iq,grid[n+K],u,y);bal(H,-1,s,x,a0);
  prod(H,.55*k*Z,u+y);prod(H,le,ce);prod(H,lp,cp);
  J A=H[0][0]-.002,B=H[0][1],C=H[1][1]-.002,I=inv(A*C-sq(B));
  for(int i=2;i<5;i++)for(int j=2;j<=i;j++){
   J hi=H[i][0],ki=H[i][1];
   J P=H[i][j]-I*((hi*C-ki*B)*H[j][0]+(ki*A-hi*B)*H[j][1]);
   L[i-2][j-2]=L[i-2][j-2]+s*P;
  }
 }
 for(int i=0;i<3;i++)for(int j=0;j<=i;j++)
  L[i][j]=L[i][j]*mu+J(0,0,0,2e-8)-(i==j?.0015:0);
 for(int j=0;j<2;j++){
  J u=inv(L[j][j]);
  for(int i=j+1;i<3;i++)for(int k=j+1;k<=i;k++)
   L[i][k]=L[i][k]-L[i][j]*u*L[k][j];
 }
 return L[2][2].lo();
}
#ifndef RAY_STRESS_LIBRARY
int main(){
 check(fegetround()==FE_TONEAREST);
 strip();
 constexpr int count=12;
 double low=1,lo=.98323;
 for(int j=1;j<=count;j++){
  double hi=j==count?.98372:.98323+j*.00049/count;
  double z=box(lo,hi);check(isfinite(z));
  low=min(low,z);lo=hi;
 }
 cout<<"boxes "<<count<<" final pivot "<<low<<endl;
 check(low>.00001);
}
#endif
