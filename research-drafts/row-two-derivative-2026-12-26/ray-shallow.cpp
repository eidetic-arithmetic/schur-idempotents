// A weighted pressure gain at small static admittance. See ray-shallow.md.
#define main ray_state_main
#include "ray-state.cpp"
#undef main
#include <vector>

namespace shallow {
void radial(){
 double worst=1;
 for(int j=0;j<2;j++){
  int nq=j?4:6,nr=j?64:96;
  double l=j?1.8:1.029,h=j?3.821:1.8;
  for(int k=0;k<nq;k++){
   Base B;B.init(.95591+.00126*k/nq,.95591+.00126*(k+1)/nq);
   for(int i=0;i<nr;i++){
    J r(l+(h-l)*(i+.5)/nr,0,(h-l)*.5/nr,1e-14);
    double v=trial(B,4+j,r);
    check(v>.005,"radial comparison");
    worst=min(worst,v);
   }
  }
 }
 cout<<"radial "<<worst<<endl;
}
double sqr(double x){return x*x;}
double lower(double x){return x*(1-1e-11);}
double upper(double x){return x*(1+1e-11);}
struct Bare{double L,R,h;};
Bare bare(double a,double b,double s,bool up){
 // L upper edges q=a, lower q=b. R reverse.
 double f=2/(1+a),d=2*b/(1+b);
 double L=up?f:f*(1-a),R=up?d:0;
 constexpr int N=108;
 double prod=a*b,t=1;
 for(int i=1;i<N;i++)t*=prod;
 double X=b*s*s*t,Y=s*s/a/t;
 for(int i=0;i<N;i++){
  double u=X+L/a,v=Y+b*R;
  L=f*u/(f+u);R=d*v/(d+v);
  X/=prod;Y*=prod;
 }
 return {L,R,1/(s*s+L+R)};
}
struct Shape{double hl,hu,rl,ru,ll,lu;};
Shape shape(double a,double b,double s,double S){
 Bare v=bare(b,a,s,false),u=bare(a,b,S,true);
 return {lower(u.h),upper(v.h),lower(v.R),upper(u.R),lower(v.L),upper(u.L)};
}
double lower_piece(double x,double y,double d,double g,double b){
 // d (x−b)² − g x²
 if(d<=g)return min(d*sqr(x-b)-g*sqr(x),d*sqr(y-b)-g*sqr(y));
 double p=clamp(d*b/(d-g),x,y);
 double t=2*(d*(p-b)-g*p);
 return d*sqr(p-b)-g*sqr(p)+min(t*(x-p),t*(y-p));
}
struct Box{double s,S,h,H,R,U,l,L,k,K,t,T;};
struct W{
 vector<Box> cells;
 double q0,q1,r0,r1,amin,amax,B;bool late;
 int num=0;
 void init(double a,double b,double r,double R,double step){
  q0=a;q1=b;r0=r;r1=R;

  double rr=sqrt(r*R),rx=sqrt(R/r);
  for(double s=0x1p-23;s<256;){
   double S=s*step;
   Shape g=shape(a,b,s,S),u=shape(a,b,s/rr,S/rr);
   double t=1,T=1;
   if(r<.68){
    auto len=[](double v){return v<=.39?.145:.05+.095*(.70-v)/.31;};
    double X=sqr(s/len(r)),Y=sqr(S/len(R));
    auto fun=[](double z){return (3*z-1)/sqr(1+z)/(1+z);};
    double ghl=min(fun(X),fun(Y)),ghu=fun(clamp(1.,X,Y));
    t-=8*ghu*(ghu<0?sqr(.68-R)/g.hu:sqr(.68-r)/g.hl);
    T-=8*ghl*(ghl<0?sqr(.68-r)/g.hl:sqr(.68-R)/g.hu);
   }
   if(r>=1.8){
    t=1-.43/(sqr(1+sqr(s/.2))*g.hl);
    T=1-.43/(sqr(1+sqr(S/.2))*g.hu);
   }
   check(t>.45&&T<10,"test range");
   cells.push_back({s,S,g.hl,g.hu,g.rl,g.ru,g.ll,g.lu,lower(u.hl/rr/rx),upper(u.hu/rr*rx),t-1e-9,T+1e-9});
   s=S;
  }
 }
 double value(double w,double W){
  num++;
  auto wstar=[](double q,double r){return 2*q/(1+q)+.474*(r-q);};
  double e=max({0.,wstar(q0,r0)-W,w-wstar(q1,r1)});
  double cost=late?.0015*e*e+.0042*sqr(sqrt(r0)-sqrt(q1)):.01*e*e;
  double sum=0;
  for(auto Z:cells){
   auto [s,S,h,H,R,U,l,L,k,K,t,T]=Z;
   double f=max(0.,.5*(sqrt(1+4*w*w*h*k*t)-1)-1e-10);
   double P=(1+sqrt(1+4*W*W*H*K*t))/(2*t)+1e-10;
   // X*=m_*-1-h(w−R)
   double w0=(w+W)/2,dh=(H-h)/2,dw=(W-w)/2,h0=(h+H)/2;
   double m=(1+sqrt(1+4*w0*w0*h0*k*T))/(2*T);
   double M=(1+sqrt(1+4*w0*w0*h0*K*t))/(2*t);
   double aL=2*w*k/sqrt(1+4*w*w*H*k*T),aU=2*W*K/sqrt(1+4*W*W*h*K*t);
   double err=dw*H*max(abs(aL-1),abs(aU-1))+dh*max(abs(w0*(aL/2-1)+R),abs(w0*(aU/2-1)+U))+1e-8;
   double xstar=m-1-h0*(w0-R)-err,Xstar=M-1-h0*(w0-U)+err;
   double xl=h*(s*s+.45*s/(.671+s)+R)-1;
   xl=max(xl,(amin*w-L)*(amin*w<L?H:h));
   double xh=amax*W+1.415*S-l;
   xh=min(xh*(xh<0?h:H),H*(3.284-l));
   xl-=1e-11;xh+=1e-11;
   check(xl>-.999999999 && xl<=xh && xh<=14,"input range");
   check(P>.08 && P<40 && f<55 && xstar>-20 && Xstar<44,"pivot range");
   double res=1e6;
   // Negative arguments use the one possible interior minimum.
   if(xl<0){
    double e=min(0.,xh),y=xl,b=max(xstar,xl);
    e=min(e,b);
    double D=.5/(P*P)+f/(P*max(.2,P+e-b))-1e-9;
    check(D>1e-4 && D<1000,"negative curvature");
    double g=B/(2*D),v=1-b-g,det=v*v+4*b;
    auto add=[&](double z){res=min(res,D*sqr(z-b)-B*(z-logarithm(z)));};
    add(y);add(e);
    add(clamp((sqrt(max(0.,det))-v)/2,y,e));
   }
   if(xh>0){
    double y=max(0.,xl);
    while(y<xh){
     double z=min(xh,y+.3*(1+y)),b=min(z,Xstar);
     double D=(.5+f)/(P*(P+z-b))-1e-9;
     check(D>0 && D<1000,"positive curvature");
     res=min(res,lower_piece(y,z,D,B/(2+y)+1e-9,b));
     y=z;
    }
   }
   check(abs(res)<1e4,"finite cost");
   sum+=res*(S-s);
  }
  return cost+.6366197723675813*sum-8e-6;
 }
 double run(double w,double W,double step){
  double v=value(w,W);
  if(v>0||W-w<step)return v;
  double m=(W+w)/2,l=run(w,m,step);
  if(l<0)return l;
  return min(l,run(m,W,step));
 }
};
long long total=0,ncalls=0;double worst=1;
bool attempt(double q0,double q1,double r0,double r1,int level,bool late){
 W test;test.late=late;
 test.init(q0,q1,r0,r1,1+.022/(1+level));
 double al[]={0,.02,.03,.04,.043,.05,.06,.085,.12,.20};
 int m=late?1:9;
 bool ok=true;
 for(int j=0;j<m;j++){
  test.amin=al[j];test.amax=late?.0041:al[j+1];
  if(late)test.B=.004001;
  else{
   double k=j<=3?1+min(.04,test.amax):.04*(1+1/test.amin);
   if(j&&k<r0-1e-11)continue;
   test.B=max(j?0.:.004001,1-sqrt(r0/k))+1e-10;
  }
  ++ncalls;
  double v=test.run(max(.45,r0/2.22)-1e-12,min(2.,2*r1)+1e-12,.002);
  if(v>0)worst=min(worst,v);
  else{
   ok=false;
   if(level==4)printf("failure %d %.8f %.8f %.8f %.8f band %d gap %.8f\n",late,q0,q1,r0,r1,j,v);
   break;
  }
 }
 total+=test.num;
 if(ok||level>=4)return ok;
 double a=(q0+q1)/2,b=(r0+r1)/2;
 return attempt(q0,a,r0,b,level+1,late)&&attempt(q0,a,b,r1,level+1,late)&&attempt(a,q1,r0,b,level+1,late)&&attempt(a,q1,b,r1,level+1,late);
}
}
int main(){
 check(fegetround()==FE_TONEAREST);
 shallow::radial();
 for(int j=0;j<5;j++){
  double cuts[]={.26,.39,.68,1.041,1.8,3.821};int counts[]={9,20,21,14,16};
  auto val=[&](int i){return i==0?cuts[j]:i==counts[j]?cuts[j+1]:cuts[j]+(cuts[j+1]-cuts[j])*i/counts[j];};
  for(int i=0;i<counts[j];i++){
   if(!shallow::attempt(.76299,.76901,j==3&&i==0?1.03:val(i),val(i+1),0,j>=3))return 1;
  }
  printf("j %d calls %lld boxes %lld margin %.9g\n",j,shallow::ncalls,shallow::total,shallow::worst);fflush(stdout);
 }
}
