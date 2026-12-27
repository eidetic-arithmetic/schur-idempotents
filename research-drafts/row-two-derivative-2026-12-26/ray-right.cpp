// Right-hand transport, using the scalar bounds in ray-half.cpp.
#define RAY_HALF_LIBRARY
#include "ray-half.cpp"

void ratio_test(){
  for(int i=22900;i<77100;i++){
    I h=I(i,i+1)/100000;
    I Q=rat(73,100)/h;
    if(Q.h<1.5)continue;
    I U=1+inv(I(Q.h));
    I v=i<50000?h:1-h;
    I z=tmax*h-(U-1)*(rat(1233,1000)-tmax*v);
    if(z.h<=0)continue;
    check((z*tmax).h<1);
    check((c*sq(h*(1-z*tmax))-sq(z*(1-c))*U*(1-h)).l>0,"hQ");
  }
}
const I penalty=rat(3,10),reserve=rat(4,100);
I R(int n){
 if(!n)return 1;
 I y=2.5+4.5*(power(rat(5,3),n-1)-1);
 return I(min(y.h,power(I(2.5),n).h));
}
struct RightBox:Box{
 using Box::Box;
 double test(double& tail){
   I mult[J+1];
   for(int i=1;i<=J;i++){
     I s=hi(sqrt(R(i).h));
     check(sq(s).l>=R(i).h);
     mult[i]=.5*(s+inv(s));
   }
   for(int n=1;n<=N+1;n++){
     if(n==N+1){
       for(int i=n-J;i<=n+J;i++){
          rp[i]=I(0,rp[i].h);
          r[i]=q-rp[i];
       }
     }
     I u=(1+sq(r[n]))*b[0]-2*r[n]*b[1];
     for(int m=max(n-J,1);m<=n+J;m++)if(m!=n){
       u=u-mult[abs(n-m)]*entry(max(n,m),min(n,m)).ab();
     }
     g[n]=u-rat(1,10000000)-sq(r[n])*rat(1276,1000)*rat(48,100)*penalty;
     tail=min(tail,g[n].l);
   }
   for(int n=1;n<=N+1;n++)check(g[n].l>(reserve+rat(5,1000)).h,"margin");
   I sum=0;
   for(int n=1;n<=A;n++){
     I y=2.5*R(n-1);
     I W=1+(y+inv(y)-2)/(4-inv(penalty));
     sum=sum+W*jj(n)/(g[n]-reserve);
   }
   return sum.h;
 }
};
int main(){
 check(fegetround()==FE_TONEAREST);
 lambda_test();
 ratio_test();
 constexpr int boxes=100;
 double worst=0,tail=1;
 for(int i=0;i<boxes;i++){
   I q=rat(763,1000)+rat(6,1000)*I(i,i+1)/boxes;
   RightBox b(q);
   worst=max(worst,b.test(tail));
 }
 cout<<"boxes "<<boxes<<" worst "<<worst<<" residual diagonal "<<tail<<endl;
 check(worst<.96,"Schur bound");
}
