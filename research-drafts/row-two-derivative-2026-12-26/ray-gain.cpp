// Strong pressure dissipation from incoming mismatch. See ray-gain.md.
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
constexpr int N=760, K=6, T=796, M=2*T+1;
using Vec=array<J,M>;
struct Green{
 Vec g,v;
 void make(const Vec& s,J q,J r){
  J f=2/(1+q),iq=inv(q); Vec B,U;
  for(int j=0;j<M;j++){
   J t=s[j]/r,src=q*sq(t);
   J z=j<K?iq*f*(1-q)+J(0,0,0,1e-25):iq*B[j-K];
   J d=j<K?J(0,0,0,1e-25):iq*U[j-K];
   B[j]=parallel_sum(f,z+src);
   U[j]=sq(f/(f+z+src))*(2*src+d);
  }
  Vec C,V;
  for(int j=M-1;j>=0;j--){
   J t=s[j]/r,src=iq*iq*sq(t);
   J z=j+K>=M?q*f+J(0,0,0,1e-25):C[j+K];
   J d=j+K>=M?J(0,0,0,1e-25):V[j+K];
   C[j]=q*parallel_sum(f,z+src);
   V[j]=q*sq(f/(f+z+src))*(2*src+d);
   J h=inv(sq(t)+B[j]+C[j]);
   g[j]=h/r;
   v[j]=-1+h*(2*sq(t)+U[j]+V[j]);
  }
 }
};
J phi(J h,J k,J w){
 J x=sq(w)*h*k;
 return 2*x/(1+root(1+4*x));
}
J err(double x=1e-10){return J(0,0,0,x);}
struct Base{
 J a,q,d,w0,b,A0,m0; Vec s; Green h;
 void init(double lo,double hi){
  a=J((lo+hi)/2,(hi-lo)/2,0,1e-15);
  q=sq(sq(a)*a);w0=2*q/(1+q);
  d=-lg(a-1)*J(0.63661977236758134308,0,0,1e-16);
  s[T]=1;J ia=inv(a);
  for(int n=1;n<=T;n++)s[T-n]=a*s[T-n+1],s[T+n]=ia*s[T+n-1];
  h.make(s,q,1);
  b=A0=m0=0; J hnorm=0;
  for(int j=T-N;j<=T+N;j++){
   hnorm=hnorm+s[j]*sq(h.g[j]);
   J f=phi(h.g[j],h.g[j+K]/q,w0);
   b=b+s[j]*f;A0=A0+s[j]*lg(f);m0=m0-s[j]*f*h.v[j+K];
  }
  check((hnorm*d+err()).hi()<1.6,"bare norm");
  b=b*d/w0+err();A0=A0*d+err();m0=m0*d/q+err();
 }
};
J gamma(int mode,J r,J s){
 if(mode==0||mode==1){
  J a=mode==0?J(.145):.05+.095*(.70-r)/.31;
  J v=sq(s/a);
  return -8*sq(.68-r)*(1-3*v)/(sq(1+v)*(1+v));
 }
 if(mode==5)return .43/sq(1+sq(s/.2));
 return 0;
}
double e0=1,p0=0,l0=1,r0=0;
double trial(const Base& B,int mode,J r){
 const auto &g=B.h.g, &s=B.s;
 Green K0;K0.make(s,B.q,r);
 J T0=0,F=0,D=0,X=0,Y=0,L=0,R=0;
 constexpr double beta=.474;
 J w=B.w0+beta*(r-B.q);
 if(w.hi()>2.5)return -1;
 for(int j=T-N;j<=T+N;j++){
  J ga=gamma(mode,r,s[j]);
  J gp=g[j]-ga,k=K0.g[j],f=phi(gp,k,w),a=phi(gp,k,2.5);
  L=L+s[j]*a/(1+2*a);
  if(mode==3){
   J t=f/(1+2*f),u=t*(1+f);
   R=R+s[j]*sq(u*(K0.v[j]/r+2*beta/w)-beta*g[j]); T0=T0+s[j]*t;
   X=X+s[j]*u*B.h.v[j]*K0.v[j];Y=Y+s[j]*u*K0.v[j];
  }else{
   J f0=phi(g[j],g[j+K]/B.q,B.w0); R=R+s[j]*sq((f+ga/g[j])/(1-ga/g[j])-f0-(w-B.w0)*g[j]);
   J extra=mode==2||mode==4?J(0):lg(-ga/g[j])+ga*(sq(s[j])+w);
   F=F+s[j]*(2*f-lg(f)+extra);
   D=D+s[j]*(2*f/w+ga);
  }
 }
 R=R*B.d+err(1e-7); double low=(L*(2./(2.5*2.5))*B.d+err()).lo()-.020000001;
 if(low<=0)return -1;
 if(mode==3){
  X=X*B.d+err();Y=Y*B.d+err();T0=T0*B.d+err();
  J A=-(X+2*Y)/sq(r),bb=2*Y/r/w,C=2*T0/sq(w);
  J E=A+2*beta*bb+sq(J(beta))*C;
  J H=bb+beta*C;
  e0=min(e0,E.lo());p0=max(p0,H.ab());l0=min(l0,low);r0=max(r0,R.hi());
  return 1;
 }
 J C0=B.A0+B.m0*(r-B.q);
 J E=C0-2*w*B.b+F*B.d+err();
 J H=D*B.d-2*B.b+err();
 J lower=E-sq(H)/(2*low);

 return lower.lo()/R.hi();
}
int main(){
 check(fegetround()==FE_TONEAREST);
 constexpr double edges[]={.259,.39,.68,.725,.89,1.8,3.821};
 constexpr int nq[]={5,11,12,5,6,4},nr[]={22,115,27,13,96,64};
 int n=0;double worst=1;
 auto interpolate=[](double a,double b,int j,int m){return !j?a:j==m?b:a+(b-a)*j/m;};
 for(int mode=0;mode<=5;mode++){
  double low=1;
  for(int k=0;k<nq[mode];k++){
   auto a=[&](int j){return interpolate(.95591,.95717,j,nq[mode]);};
   Base B;B.init(a(k),a(k+1));
   int a0=mode;
   auto grid=[&](int j){return interpolate(edges[a0],edges[a0+1],j,nr[mode]);};

   for(int j=0;j<nr[mode];j++){
    double l=grid(j),h=grid(j+1);
    J r((l+h)/2,0,(h-l)/2,1e-14);
    double u=trial(B,mode,r);
    check(isfinite(u)&&u>((mode==0||mode==5)?.01001:.001901),"gain");
    low=min(low,u);
    n++;
   }
  }
  if(mode==3){low=(e0-p0*p0/l0)/(2*r0);
   check(e0>.0007901&&p0<.004519&&l0>.1211&&r0<.17399,"central bounds");
   cout<<"E P L R "<<e0<<" "<<p0<<" "<<l0<<" "<<r0<<endl;}
  cout<<"mode "<<mode<<" low "<<low<<endl;worst=min(worst,low);
 }
 cout<<"boxes "<<n<<" low "<<worst<<endl;
 check(worst>.00175);
}
