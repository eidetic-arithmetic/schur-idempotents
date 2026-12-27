// Variable weights for left transport. See ray-flex.md.
#define RAY_HALF_LIBRARY
#include "ray-half.cpp"
const I c0=rat(168,100);
I upper_root(I x){
 I s=hi(sqrt(x.h)); check(sq(s).l>=x.h);
 return s;
}
constexpr int N0=48;
void contraction(const Box& b){
 I U[N0][N0],Z[N0][N0];
 for(int i=0;i<N0;i++)for(int j=0;j<=i;j++){
    I x=(b.q*b.rp[i+1]+b.r[i+1]*b.rp[j+1])*b.b[i-j];
    U[i][j]=U[j][i]=x;
    double h=x.mid()+(i==j?.00008:0);
    for(int k=0;k<j;k++)h-=Z[i][k].l*Z[j][k].l;
    Z[i][j]=i==j?sqrt(h):h/Z[j][j].l;
    check(isfinite(Z[i][j].l));
 }
 for(int i=0;i<N0;i++){
    I err=0;
    for(int j=0;j<N0;j++){
       I v=0;
       for(int k=0;k<=min(i,j);k++)v=v+Z[i][k]*Z[j][k];
       err=err+I((v-U[i][j]).ab());
    }
    check(err.h<rat(8,10000).l,"contraction");
 }
}
struct Case{
 I s,A0,D0,F0,T,m;
};
const Case cases[]={
 {rat(17,10),rat(172,1000),rat(8,1000),rat(31,1000),rat(29,100),rat(26,10)},
 {I(2),rat(19,100),rat(15,1000),rat(45,1000),rat(28,100),rat(21,10)},
 {I(2.5),rat(24,100),rat(32,1000),rat(76,1000),rat(26,100),rat(15,10)}
};
struct Flex:Box{
 using Box::Box;
 double test(Case cs){
    I s4=upper_root(upper_root(cs.s));
    I mult[J+1];
    for(int a=1;a<=J;a++)mult[a]=.5*(power(s4,2*a)+power(s4,-2*a));
    for(int n=1;n<=N+1;n++){
      if(n==N+1){
        for(int i=n-J;i<=n+J;i++){
           rp[i]=I(0,rp[i].h);
           r[i]=q-rp[i];
        }
      }
      I u=(1+sq(r[n]))*b[0]-2*r[n]*b[1];
      for(int m=max(n-J,1);m<=n+J;m++)if(m!=n)
        u=u-mult[abs(n-m)]*entry(max(n,m),min(n,m)).ab();
      g[n]=u-rat(1,10000000);
      check(g[n].l>rat(6,100).h,"g");
    }
    I sa=0,sd=0,sf=0;
    for(int n=1;n<=A;n++){
      I r=jj(n)/g[n];
      I w=mult[n],v=.5*(power(s4,2*n-1)-power(s4,1-2*n));
      sa=sa+r*sq(w);
      sd=sd+r*sq(v);
      sf=sf+r*w*v;
    }
    I tail=rat(1,100000);
    check((sa+tail).h<cs.A0.l,"A0");
    check((sd+tail).h<cs.D0.l,"D0");
    check((sf+tail).h<cs.F0.l,"F0");
    return max({(sa/cs.A0).h,(sd/cs.D0).h,(sf/cs.F0).h});
 }
};
void corr(Case cs){
 // t in [T(1-1/H)/m,T]. Check nonnegative concave quadratic at both limits.
 I L=rat(9,10)-cs.A0;
 for(int i=10000;i<=15812;i++){
    I v=I(i,i+1)/10000;
    if(sq(v).l>cs.s.h)continue;
    I u=v-1,r=upper_root(inv(v));
    I C=sq(u)/v;
    I z=rat(1,2)*C+cs.F0*u*r;
    I Z=(1+cs.D0)*C;
    I A=c0*sq(v)-1;
    I t=cs.T;
    check((L-t).l>0);
    check(((L-t)*(A*t-Z)-sq(t+z)).l>0,"upper");
    // For t=u*b, divide by u.
    I b=t*(1+v)/(sq(v)*cs.m);
    check(((L-u*b)*(A*b-(1+cs.D0)*u/v)-u*sq(b+u*.5/v+cs.F0*r)).l>0,"lower");
 }
}
int main(){
 check(fegetround()==FE_TONEAREST);
 I q=rat(769,1000);
 check((rat(52,10)*power(q,N0+2)/(1-sq(q))).h<rat(1,10000).l);
 check(((inv(c0)-sq(q))/rat(26,10)).l>rat(9,10000).h);
 for(auto cs:cases)corr(cs);
 double worst=0;
 constexpr int boxes=300;
 for(int i=0;i<boxes;i++){
    I q0=rat(763,1000)+rat(6,1000)*I(i,i+1)/boxes;
    Flex b(q0);
    contraction(b);
    for(auto cs:cases){
        Flex y=b;
        worst=max(worst,y.test(cs));
    }
 }
 cout<<"boxes "<<boxes<<" worst ratio "<<worst<<endl;
}
