// Signed inverse-Gram and Markov covariance checks for ray-charge.md.
#define RAY_CHARGE
#include "ray-pure.cpp"

constexpr int A0=86,A1=54,A2=4*A0;
I mat[2*A0+1][2*A0+1],mv[2*A0+1][2*A0+1];
F opcheck(I q){
 I p[A2+1],d[A2+1],a[A2+1],b[A2+1],g[A2+1];
 p[0]=1;d[0]=1;
 for(int i=1;i<=A2;i++){p[i]=p[i-1]*q;d[i]=d[i-1]*q*q+1+q;}
 I sum=0;
 for(int i=0;i<=A2;i++){
  g[i]=p[i]/d[i];sum=sum+(2*i+1)*g[i];
 }
 I t=rt((2*(1+q)/(1-q))/(sum+sym(1e-27L)));
 b[A2]=t*g[A2]/2+sym(1e-27L);
 for(int i=A2-1;i>=0;i--)b[i]=b[i+1]+t*g[i]/2;
 a[0]=t;
 for(int i=1;i<=2*A0;i++)a[i]=-t*p[2*i-1]/(d[i]*d[i-1]);
 I nu=0,nn[70];
 for(int n=1;n<=64;n++){
  I z=0;
  for(int j=-105;j<=105;j++)z=z+a[abs(j)]*a[abs(j-n)];
  nn[n]=z+sym(1e-30L);
 }
 I c=t*(1-q)/(1+q);
 for(int j=1;j<=64;j++){
  I y=I(4)/(j*j),z=sq(c)-nn[1]*y;
  for(int n=2;n<=64;n++) z=z-nn[n]*imin(4,n*n*y);
  check((49*(z-dec(1e-10L))-1-39*y).l>0,"symbol");
 }
 I L=I(4.5L),s=L*(1+q)/(2*q);
 for(int h=-A0;h<=A0;h++)for(int j=-A0;j<=A0;j++){
  int i=h-j,m=abs(i),n=abs(j);
  I x=0;
  if(i==0)x=j==0?b[0]-t:b[n]-L*(1-q)/q*t*g[n]/2;
  else if(j==0)x=a[m]*(s-1-L);
  else if(i*j>0)x=a[m+n]*s*(inv(p[n])-p[n]);
  mat[A0+h][A0+j]=x;
 }
 for(int l=-A0;l<=A0;l++)for(int j=-A1;j<=A1;j++){
  I x=0;
  for(int h=-A0;h<=A0;h++)if((h-j)*j>=0)x=x+b[abs(l-h)]*mat[A0+h][A0+j];
  mv[A0+l][A0+j]=x;
 }
 I total=dec(.00001L);
 for(int j=0;j<=A1;j++){
  I c0=dec(.001L)*p[j];
  for(int k=-A0;k<=A0;k++){
   I x=0;
   for(int l=-A0;l<=A0;l++)if((l-k)*k>=0)x=x+mv[A0+l][A0+j]*mat[A0+l][A0+k];
   c0=c0+x.ab();
  }
  check((18*c0-(j==0?I(1)+L:s*p[j])).h<0,"profile");
  total=total+(j==0?1:2)*c0;
 }
 return total.h;
}
int operator_check(){
 constexpr int nb=128;
 F high=0;
 for(int i=0;i<nb;i++){
  I q=dec(.763L)+dec(.006L)*I(i,i+1)/nb;
  high=max(high,opcheck(q));
 }
 cout<<"checked "<<nb<<" operator intervals, upper bound "<<high<<endl;
 check(high<1.34L,"cost"); return 0;
}
struct Charge{
 Row np,nm,nn;
 void setup(const Model &m){
  I q=inv(sq(m.r)), b[N+1],qj=1,Sj=1,rj[N+1];
  rj[0]=1;
  for(int i=0;i<=N;i++){
   b[i]=m.t*qj/(2*Sj);qj=qj*q;Sj=1+q+q*q*Sj;
   if(i)rj[i]=rj[i-1]*m.r;
  }
  I B=0;
  for(int i=N;i>=0;i--){
   B=B+b[i];
   np[i]=positive(m.U[i]-B*rj[i]);
   nm[i]=positive(m.U[i]-B/rj[i]);
   nn[i]=positive(m.U[i]-B*(rj[i]+inv(rj[i]))/2);
  }
 }
};
I capped(I k,I den,I d){
 // k theta - den theta^2, 0<=theta, theta*|d|<=.01.
 check(den.l>0,"positive detector");
 I a=I(k.h)/(2*I(den.l));
 if(d.l>0)a=imin(a,dec(.01L)/I(d.l));
 if(d.h<0)a=imin(a,dec(.01L)/I(-d.h));
 return k*a-den*a*a;
}
F mark(const Model& m,const Slope& s,const Charge& chg){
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
 I p=dec(.054L),a=dec(.145L);
 I w=positive((-vx-p)/2);
 check(w.h<.042L&&vx.h<.12L,"max w");
 I invgap=w.h>0?inv(-d):I(0);
 I drift=w.h>0?imin(p*invgap,dc):dc;
 I W=w*invgap;
 I dd=imin(p,positive(-vx));
 I base=dec(3.71L)-40*dd,fac=dec(1.34L)/dec(3.14L);
 I pen=positive(1-rt(a*base/fac));
 I cost=fac*sq(drift)/base;
 if(pen.h>0)cost=cost+dec(.12L)*sq(pen)/(18*dec(3.14L)*sq(d));
 I increase=positive(a*sq(dc)-cost);
 I kup=0,kdown=0,J0=chg.nn[0],J1=chg.np[0];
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
  I F1=z.l>.01L?(b1-a1)/z:(a1+b1)/2;
  kdown=kdown+(2*n)*positive(P[n]+T[n])*F1;
  kup=kup+(2*n)*positive(-P[n]-T[n])*k0;
  J0=J0+2*y*chg.nn[n];
  J1=J1+y*(chg.np[n]+chg.nm[n]);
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
 cost=cost+sq(W)*(quad+entropy+dec(1.03L))+2*W*mix*invgap;
 kdown=kdown+dec(.000001L)+2*W*(J1+dec(.000001L));
 kup=kup+dec(.000001L); J0=J0+dec(.000001L);
 check(J0.h<.75L,"mark square");
 I pay=0;
 if(d.l<0){
  pay.h=max(pay.h,(sq(kdown)/(4*(dec(2.5L)-J0))+dec(.005L)).h);
  pay.h=max(pay.h,(capped(kdown,dec(.93L)-J0,d)+dec(.001L)).h);
 }
 if(d.h>=0){
  pay.h=max(pay.h,(sq(kup)/dec(1.2L)+dec(.005L)+increase).h);
  pay.h=max(pay.h,(capped(kup,dec(.06L),d)+dec(.001L)+increase).h);
 }
 return (Z-cost-pay).l;
}

int main(){
 operator_check();init();
 constexpr int B=32,L=600;
 F low=100;
 for(int j=0;j<B;j++){
  J R(dec(1.141L)+dec(.004L)*(2*j+1)/(2*B),dec(.004L)/(2*B),0,0);
  Model m;m.setup(R);Charge c;c.setup(m);
  for(int k=0;k<L;k++){
   Slope s;s.set(I(k,k+1)/(4*L));
   F w=mark(m,s,c);
   if(w<low){
    low=w;
    if(low<=.001)cerr<<"new minimum "<<low<<" r="<<m.r.l<<" H="<<s.H.l<<endl;
   }
  }
 }
 cout<<"checked "<<B<<" by "<<L<<", margin "<<low<<endl;
 check(low>.0001L,"positive margin");
}
