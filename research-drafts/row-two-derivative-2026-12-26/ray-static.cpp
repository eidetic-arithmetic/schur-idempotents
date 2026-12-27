// Extension of the signed scalar check to larger static slopes.
#define RAY_CHARGE
#include "ray-pure.cpp"

F large_slope(const Model& m,I x){
 auto [r,h,t,omega,c,beta,alpha,C,U,P,T]=m;
 I d=x-h,S=0,K=0,fact=1;
 for(int k=1;k<=34;k++){
  fact=fact/k;
  if(k>=2){
   I term=fact;
   for(int i=2;i<k;i++)term=term*d;
   if(k%2)S=S+term;else K=K+term;
  }
 }
 S=S+sym(1e-38L);K=K+sym(1e-38L);
 I sc=1+d*S,sh=(r-inv(r))/2,ch=(r+inv(r))/2;
 I ee=sq(expsmall(x/2)),sx=(ee-inv(ee))/2,th=(r-1)/(r+1);
 I vx=d*(sc+alpha*d*K);
 I Z=c*(S+alpha*K)-U[1]*(1-sq(th))*(2*S-d*K-th*sc)/(2*(2+sq(d)*K+th*d*sc));
 I Zp=beta*(sh*(d*K-S)+ch*sc)/(2*sq(sh));
 Z=Z+Zp/sx;
 I cap=dec(.12L);
 I cost=dec(.145L)*sq(imin(vx,cap))+dec(.043L)*positive(vx-cap);
 if(vx.h>=cap.l){
  I a=dec(.238L)*(1-inv(ee));
  cost=cost+positive(sq(a)/(4*dec(1.03L))-dec(.11L)*sq(dec(.174L))/4);
 }
 I w=1,u=1;
 for(int n=1;n<=N;n++){
  w=w/r;u=u/ee;
  cost=cost+2*positive(C[n])*(u-w+n*w*d);
 }
 return (Z-cost/sq(d)-dec(.0001L)).l;
}
int main(){
 init();
 constexpr int B=32,L=300;
 F low=100;
 for(int j=0;j<B;j++){
  J R(dec(1.141L)+dec(.004L)*(2*j+1)/(2*B),dec(.004L)/(2*B),0,0);
  Model m;m.setup(R);
  for(int k=0;k<L;k++){
   I x=imin(I(.5L),I(L+k,L+k+1)/(4*L));
   F w=large_slope(m,x);
   if(w<low)low=w;
  }
 }
 cout<<"checked "<<B<<" by "<<L<<", margin "<<low<<endl;
 check(low>.0051L,"positive margin");
}
