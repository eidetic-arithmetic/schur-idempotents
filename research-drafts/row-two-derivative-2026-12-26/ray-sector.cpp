// Schur steps for the bare unitary. See ray-sector.md.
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
struct J {
 I c,d;
 static double h;
 J(double x=0):c(x),d(0){}
 J(I a,I b):c(a),d(b){}
 I box()const{return c+sym(h)*d;}
};
double J::h;
J operator+(J a,J b){return {a.c+b.c,a.d+b.d};}
J operator-(J a,J b){return {a.c-b.c,a.d-b.d};}
J operator*(J a,J b){return {a.c*b.c,a.box()*b.d+a.d*b.box()};}
J operator/(J a,J b){
 I B=b.box();return {a.c/b.c,(a.d*B-a.box()*b.d)/sq(B)};
}
constexpr int N=260;
double test(double l,double h){
 double m=(l+h)/2;
 J::h=(I(l,h)-m).ab(); J r(m,1),q=r*r;
 array<J,N+1> A,N0,D;
 J s=1,v=1; N0[0]=1;
 for(int n=1;n<=N;n++){
  s=s*r;v=v*q;A[n]=(-2)*s*(1-v)/(1+v);
  for(int k=1;k<=n;k++)N0[n]=N0[n]+A[k]*N0[n-k];
  N0[n]=N0[n]/n;
 }
 for(int n=1;n<=N;n++) N0[n]=(1+q)*N0[n];
 N0[0]=q;D[0]=1;
 for(J b:{q,(-2)*r/(1+q),q*(1+q)/(1+q*q)}){
  array<J,N+1> C;
  for(int j=0;j<=N;j++){
   if(j)C[j-1]=N0[j]-b*D[j];
   D[j]=D[j]-b*N0[j];
  }
  N0=C;
 }
 constexpr double Z[]={1,-1.7174,.8077,-.0069,-.0115,-.0103,-.0064,-.0027};
 I num(2e-8),den(2e-8);
 for(int j=0;j<=N+7;j++){
  J c,d;
  for(int k=0;k<=7;k++)if(j>=k&&j-k<=N){
   c=c+Z[k]*N0[j-k];d=d+Z[k]*D[j-k];
  }
  num=num+c.box().ab();if(j)den=den+d.box().ab();
 }
 I verdict=num/(D[0].box()-den);
 return verdict.h;
}
int main(){
 check(fegetround()==FE_TONEAREST);
 double worst=0;
 int n=128;
 auto at=[&](int i){return .8734+(.877-.8734)*i/n;};
 for(int i=0;i<n;i++)worst=max(worst,test(at(i),at(i+1)));
 cout<<n<<" worst "<<worst<<endl;
 check(worst<.40);
}
