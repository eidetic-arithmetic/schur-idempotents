// Weighted inequalities for the local comparison. See ray-rate.md.
#define RAY_STRESS_LIBRARY
#include "ray-stress.cpp"

void strip(J a0,J c0){
 double low=100;
 J c=.987,q=.762,Q=.770;
 for(int n=0;n<=2048;n++){
  J l=n/512.,u=l+1./512;
  auto top=[&](J a){return n==2048?J(1):f0(u,a);};
  J a=1-.61*top(.12)-.15*top(.5),b=.33+.21*f0(l/Q,.12)+.88*f0(l/Q,.5);
  auto inc=[&](J t){
   J end=n==2048?J(1):f0(u/q,t);
   return .34*top(t)/c+a0*(1-sq(q))*end*(1-f0(l,t))/(q*sq(c));
  };
  J z=inv(root(1+4*sq(J(.871))*hhi(l)*hhi(l/Q)/(sq(c)*q)));
  J g2=(1+sq(z)-1.898*z)/(1+sq(z)+1.898*z);
  J h=.34*.16+.35*inc(.12)+1.1*inc(.5);
  J A=a*(c0*c-a0*g2/(c*q))-.0002;
  J B=b*(a0*c/Q-c0*g2/c)-.0002;
  J D=A*B-g2*sq(h);
  check(A.lo()>.05&&B.lo()>.05&&g2.hi()<.68,"strip margins");
  low=min(low,D.lo());
 }
 cout<<"strip determinant "<<low<<endl;check(low>.005);
}
double box(double lo,double hi,int mode,J a0,J c0){
 J a((lo+hi)/2,(hi-lo)/2,0,1e-15),ia=inv(a);
 J q=sq(sq(sq(sq(a)))),d=2*q/(1+q),iq=inv(q);
 check(q.lo()>.762&&q.hi()<.770,"q range");
 static Vec grid;grid[T]=1;
 for(int n=1;n<=T;n++)grid[T-n]=a*grid[T-n+1],grid[T+n]=ia*grid[T+n-1];
 static Green G;G.make(grid,q);
 J mu=-lg(a-1)*J(0.63661977236758134308,0,0,1e-16);
 const Row x={1},y={0,1},R={0,0,1},W={0,0,0,1},Z={0,0,0,0,1};
 Row le,lp;J weight;
 if(mode==0){
  le={0,0,.862,-2.824,.177-4*(q-.765)};
  lp={0,0,-1.007,-.184,1.67-49*(q-.765)};
  weight=.535+7.5*(q-.762);
 }else if(mode==1){
  le={0,0,.97,-2.85,-.11};lp={0,0,-.34,-.53,-.59};weight=.69;
 }else{
  le={0,0,.78,-2.65,.23};lp={0,0,-1.2,1.2*(1-q),J(1.2)*1.5};weight=.55;
 }
 J L[3][3]={};
 for(int n=T-N;n<=T+N;n++){
  J s=grid[n],h=G.g[n],k=G.g[n+K]*iq,v=G.v[n+K],p=G.delta[n+K];
  J z=2/(1+root(1+4*sq(d)*h*k)),g=sq(d)*h*k*sq(z),b=d*h*z,c=d*k*z;
  Row u=g*x-p*R+k*d*sq(1-b)*W+k*Z;
  Row av=g*y-g*(p+v)*R+h*d*sq(1-c)*W+g*k*Z;
  Row w=v*R-u-y;
  Row ce=(-h)*(x+av)+k*w-2*b*k*((1-b)*W-z*x+w);
  Row cp=v*u+p*(u+y);
  Mat H={};bal(H,a0*iq,grid[n+K],u,y);bal(H,-c0,s,x,av);
  prod(H,weight*k*Z,u+y);prod(H,le,ce);prod(H,lp,cp);
  J A=H[0][0]-.0002,B=H[0][1],C=H[1][1]-.0002,I=inv(A*C-sq(B));
  for(int i=2;i<5;i++)for(int j=2;j<=i;j++){
   J hi=H[i][0],ki=H[i][1];
   J P=H[i][j]-I*((hi*C-ki*B)*H[j][0]+(ki*A-hi*B)*H[j][1]);
   L[i-2][j-2]=L[i-2][j-2]+s*P;
  }
 }
 for(int i=0;i<3;i++)for(int j=0;j<=i;j++)
  L[i][j]=L[i][j]*mu+J(0,0,0,2e-8)-(i==j?.0001:0);
 for(int j=0;j<2;j++){
  J u=inv(L[j][j]);
  for(int i=j+1;i<3;i++)for(int k=j+1;k<=i;k++)
   L[i][k]=L[i][k]-L[i][j]*u*L[k][j];
 }
 return L[2][2].lo();
}
int main(){
 check(fegetround()==FE_TONEAREST);
 for(int mode=0;mode<3;mode++){
  J a=mode==1?.7:1,c=mode==0?.98:1;
  strip(a,c);
  constexpr int count=12;
  double low=1,lo=.98323;
  for(int j=1;j<=count;j++){
   double hi=j==count?.98372:.98323+j*.00049/count;
   double z=box(lo,hi,mode,a,c);check(isfinite(z));
   low=min(low,z);lo=hi;
  }
  cout<<"mode "<<mode<<" boxes "<<count<<" final pivot "<<low<<endl;
  check(low>.00001);
 }
}
