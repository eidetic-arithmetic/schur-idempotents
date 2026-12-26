// Variable-tilt comparison. See ray-jensen.md.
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
constexpr int N=110, J=180;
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
struct Params{
 I x,L,V,A,r; // r=exp(-A)
 I f(I d)const{
  EW u(-d),v(-2*d);
  I m=.39;
  I R=sq(r)*v.e;
  I U=-2*r*v.x;
  I p1=r*(2*V*v.x+L*(u.x-u.e/A));
  I p2=-4*V*v.p+L*(u.x/A-u.p);
  return m*sq(x*U)+2*x*p2-sq(m*x*U*R+p1)/(m*(1+sq(R)));
 }
};
I price(I q){
 I z=1,P=0;
 for(int i=0;i<180;i++,z=z*q)P=P+(2*i+1)*z/(1-z*z*q);
 return 2*(1+q)/(P*sq(1-q));
}
double solve(I h,int steps){
 I r=ex(-h),q=sq(r);check(price(q.l).h<1.281*1.281);
 array<I,N+J+1> X,Y,P;P[0]=1;
 for(int i=1;i<=N+J;i++){
  P[i]=P[i-1]*q;
  X[i]=sq(1-q)*sq(P[i])/((q-sq(P[i]))*(1-q*sq(P[i])));
 }
 Y[N+J]=I(0,1e-31);
 for(int i=N+J-1;i>=0;i--)Y[i]=Y[i+1]+.5*(1-q)*P[i]/(1-q*sq(P[i]));
 I total=0;
 for(int n=1;n<=N;n++){
  I V=0;
  for(int j=1;j<=J;j++)
   V=V+.5*X[j]*(1-P[j])*(Y[abs(n-j)]-Y[n+j]/P[j]);
  V=V+sym(1e-39);
  I L=.25*n*sq(1-q)*P[n]/(q*(1-sq(P[n])));
  Params p{X[n],L,V,n*h,power(r,n)};
  double mn=n==1?100.:0.;
  for(int j=0;j<steps;j++){
   I R=I(j,j+1)/steps;
   I d=n*(I(1.4)*R-h);
   mn=min(mn,p.f(d).l);
  }
  total=total+n*n*I(mn);
 }
 return total.l;
}

int main(){
 check(fegetround()==FE_TONEAREST);
 constexpr int boxes=200, steps=260;
 double worst=10;
 for(int i=0;i<boxes;i++){
  I h=.13189+(.2121-.13189)*I(i,i+1)/boxes;
  double x=solve(h,steps);
  check(x>.0105,"direction bound");
  worst=min(worst,x);
 }
 cout<<boxes<<" boxes, "<<steps<<" directional intervals, worst "<<worst<<endl;
}
