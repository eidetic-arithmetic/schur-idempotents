// Linear singleton correction for sharp cuts. See ray-lift.md.
#define RAY_HALF_LIBRARY
#include "ray-half.cpp"
#include <fstream>
namespace Lift {
// Value and first two derivatives in q.
struct D2{
 I a,b,c;
 D2(I a=0,I b=0,I c=0):a(a),b(b),c(c){}
};
D2 operator+(D2 x,D2 y){return {x.a+y.a,x.b+y.b,x.c+y.c};}
D2 operator-(D2 x,D2 y){return {x.a-y.a,x.b-y.b,x.c-y.c};}
D2 operator*(D2 x,D2 y){return {x.a*y.a,x.b*y.a+x.a*y.b,x.c*y.a+2*x.b*y.b+x.a*y.c};}
D2 operator/(D2 x,D2 y){
 I d=inv(y.a),a=d*x.a,b=d*(x.b-a*y.b);
 return {a,b,d*(x.c-2*b*y.b-a*y.c)};
}
template<class T>T tail(){return I(0,1e-55);}
template<>D2 tail<D2>(){return D2(I(0,1e-55),sym(1e-48),sym(1e-48));}
constexpr int neg=7,pos=15, TT=72, LT=40, KT=42, IT=20, IM=36, times=26;
constexpr int ymin=-neg-1,ymax=pos+1;
constexpr int cidx=ymin-1,zidx=ymax+1,mididx=zidx+3,rows=mididx+3-cidx;
constexpr int kd=-TT-KT-pos-2,ku=KT+neg+2,Span=ku-kd+1;
constexpr int k0=-TT-KT-2,k1=KT+2;
const I t=rat(127517,100000),rho=rat(5,8),s=inv(rho);
I ab(I x){return I(0,x.ab());}
I usqrt(I x){if(!x.h)return 0;I y=hi(sqrt(x.h));check(sq(y).l>=x.h);return I(0,y.h);}
template<class T>struct Poly{
  array<T,Span> data;
  T &operator[](int k){return data.at(k-kd);}
  const T &operator[](int k)const{return data.at(k-kd);}
};
template<class T>struct Row{
  array<Poly<T>,TT> data;
  Poly<T> &operator[](int n){return data.at(n-1);}
  const Poly<T> &operator[](int n)const{return data.at(n-1);}
};
template<class T>struct Fam{
  vector<Row<T>> data;
  Fam():data(rows){}
  Row<T> &operator[](int m){return data.at(m-cidx);}
  const Row<T> &operator[](int m)const{return data.at(m-cidx);}
};
template<class T>struct JetCon {
 // built with the exact q or with a parameter covering its full range
 T q;
 T Q[5*185],b[182],z[182],p5[182];
 T invJ[IM+1],off[IT+1],J0;
 T S1,S2;
 JetCon(T q):q(q){
  Q[0]=I(1);
  for(int j=1;j<5*185;j++)Q[j]=Q[j-1]*q;
  for(int j=181;j>=0;j--){
    T v=t*.5*(I(1)-q)*Q[3*j+1]/(I(1)-Q[2*j+1]);
    z[j]=j==181?v+tail<T>():z[j+1]+v;
    b[j]=z[j]+t*.5*Q[j];
    T x=t*.5*(I(1)-q)*Q[5*j+2]/(I(1)-Q[2*j+1]);
    p5[j]=j==181?x+tail<T>():p5[j+1]+x;
  }
  S1=(I(1)-Q[2])*I(.5)/q;
  S2=(I(1)-Q[4])*I(.5)/Q[2];
  J0=I(4)*S1*b[0]*b[1]-I(2)*S2*b[1]*b[1];
  for(int j=1;j<=IT;j++){
    T A=Q[j-1]*(b[j-1]-q*b[j]), B=(z[j-1]-z[j]/q)/Q[j-1];
    T A0=t*.5*(I(1)-Q[2])*Q[2*j],B0=A0*(I(1)-q)*q/(I(1)-Q[3]);
    T Ap=Q[j]*(z[j]-q*z[j+1]), Bp=(p5[j]-p5[j+1]/q)/Q[j];
    T Am=Q[j-1]*(z[j-1]-q*z[j]), Bm=(p5[j-1]-p5[j]/q)/Q[j-1];
    off[j]=(Ap*B-Bp*A+A0*Bm-B0*Am)/J0;
  }
  for(int it=1;it<=times;it++){
    T a[IM+1];a[0]=I(1)/J0;
    for(int j=0;j<=IM;j++)for(int k=1;k<=IT;k++){
       a[j]=a[j]+off[k]*invJ[abs(j-k)];
       if(j+k<=IM)a[j]=a[j]+off[k]*invJ[j+k];
    }
    for(int j=0;j<=IM;j++)invJ[j]=a[j];
  }
 }
 T C(int n)const{return Q[n-1]*(I(1)-Q[2])/(I(1)-Q[2*n]);}
 T edge(int n)const{return n?t*(I(1)-q)*(I(1)-q)*Q[2*n-1]/((I(1)-Q[2*n-1])*(I(1)-Q[2*n+1])):T(-t);}
 T delta(int i,int j)const{
   return z[i]*z[j]+t*.5*(Q[i]*p5[j]+Q[j]*p5[i]);
 }
 void kernel(int l,int n,Poly<T> &h)const{
   if(l<=0){
    int d=-l;
    for(int i=0;i<=KT;i++)h[i]=-I(2)*delta(d+i,d+i+n);
    for(int k=1;k<n;k++){
      T r=Q[k]*(I(1)-Q[2*(n-k)])/(I(1)-Q[2*n]);
      h[-k]=-I(2)*r*delta(d,d+n-k);
    }
   } else {
    for(int i=0;i<=KT;i++)h[-n-i]=I(2)*b[l+n+i]*b[l+i];
    for(int k=1;k<n;k++){
      int j=n-k;
      T w=z[l+k]-Q[k]*z[l]+b[l]*Q[2*j+k]*(I(1)-Q[2*k])/(I(1)-Q[2*n]);
      h[-k]=I(2)*b[abs(l-j)]*w;
    }
    if(l==1)for(int i=-n-KT;i<=KT;i++){
      h[i+1]=h[i+1]-rat(6,10)*b[abs(i)]*b[abs(i+n)];
    }
   }
 }
 void fill(Fam<T>&F,vector<Row<T>>*samples=nullptr)const{
   array<Poly<T>,2*LT+1> piv;
   for(int l=-LT;l<=LT;l++) kernel(l,1,piv[l+LT]);
   for(int n=1;n<=TT;n++){
     for(int k=1-n;k<=0;k++)F[cidx][n][k]=C(n);
     for(int l=-LT;l<=LT;l++){
       Poly<T> h;
       kernel(l,n,h);
       T f;
       T c=C(n);
       auto &v=piv[l+LT];
       for(int k=KT+1;k>=-n-KT;k--){
          f=T();
          for(int j=max(k,-KT-1);j<=min(k+n-1,KT+1);j++)f=f+v[j];
          h[k]=h[k]-c*f;
       }
       if(samples)(*samples)[l+LT][n]=h;
       for(int m=max(l-IM,ymin);m<=min(l+IM,ymax);m++){
         T v=invJ[abs(m-l)];
         for(int k=l<=0?1-n:-n-KT;k<=(l<=0?KT:l==1?KT+1:-1);k++)
           F[m][n][k]=F[m][n][k]+h[k]*v;
       }
     }
     for(int j=-1;j<=1;j++){
       for(int r:{-1,1}){
         int u=j?j:r;
         T f=S1*b[abs(r*n-u)];
         if(j)f=f-S2*b[abs(r*n-2*u)];
         else f=f+S1*b[abs(r*n+u)];
         F[zidx+j+1][n][r>0?0:-n]=f;
       }
     }
     for(int j=-1;j<=1;j++)for(int m=-neg;m<=pos;m++){
       I a=.5*(I(1)+power(rho,m));
       for(int k= -n-KT;k<=KT+1;k++)
        F[mididx+j+1][n][k-m]=F[mididx+j+1][n][k-m]+a*F[m+j][n][k];
     }
   }
 }
};
struct M3{
 I h[3][3];
 I* operator[](int i){return h[i];}
 M3 inverse(){
   I d=h[0][0]*h[1][1]-sq(h[0][1]);
   check(h[0][0].l>0&&d.l>0,"matrix minor");
   I det=d*h[2][2]-h[0][0]*sq(h[1][2])-h[1][1]*sq(h[0][2])+2*h[0][1]*h[1][2]*h[0][2];
   M3 R;
   for(int i=0;i<3;i++)for(int j=0;j<3;j++){
     int a=(i+1)%3,b=(i+2)%3,c=(j+1)%3,d=(j+2)%3;
     R[i][j]=(h[a][c]*h[b][d]-h[a][d]*h[b][c])/det;
   }
   return R;
 }
} kblock[38];
I K[rows][rows];
void weights(){
 ifstream f("ray-lift.dat");
 for(auto &H:kblock){
   for(int i=0;i<3;i++)for(int j=0;j<=i;j++){
     double a;f>>a;check(f.good()&&isfinite(a));H[i][j]=H[j][i]=a;
   }
 }
 auto add=[&](int r,int c,I mult,M3 &M){
    for(int i=0;i<3;i++)for(int j=0;j<3;j++)K[r+i-cidx][c+j-cidx]=K[r+i-cidx][c+j-cidx]+mult*M[i][j];
 };
 M3 H=kblock[0],D=H.inverse();
 add(mididx,mididx,.25,H);
 add(zidx,zidx,.25,D);
 for(int j=0;j<3;j++){
  K[zidx+j-cidx][mididx+j-cidx]=K[mididx+j-cidx][zidx+j-cidx]=-.25;
 }
 for(int m=-neg;m<=pos;m++)if(m){
   M3 H=kblock[m+19],D=H.inverse();
   I v=power(rho,m)-1; v=(m>0?-v:v)*.25;
   add(m-1,m-1,v,H);
   add(zidx,zidx,v,D);
 }
}
} // namespace
namespace Lift {
using grid=array<array<I,TT>,TT>;
grid metric(const JetCon<I>&J){
   constexpr int U=4;
   I E[U][2*U];
   for(int i=0;i<U;i++)for(int j=0;j<U;j++){E[i][j]=-J.edge(abs(i-j));E[i][U+j]=int(i==j);}
   for(int i=0;i<U;i++){
     I d=inv(E[i][i]);
     for(int j=0;j<2*U;j++)E[i][j]=E[i][j]*d;
     for(int r=0;r<U;r++)if(r!=i){
       I v=E[r][i];
       for(int j=0;j<2*U;j++)E[r][j]=E[r][j]-E[i][j]*v;
     }
   }
   grid R;
   for(int i=0;i<TT;i++)for(int j=0;j<TT;j++){
     I v=-J.edge(abs(i-j));
     for(int a=0;a<U;a++)for(int b=0;b<U;b++)
       v=v-J.edge(i+a+1)*J.edge(j+b+1)*E[a][U+b];
     R[i][j]=v;
   }
   return R;
}
// Laurent vectors, with convenient support.
constexpr int U=Span;
struct LP{
 I y[4*U+1];
 I&operator[](int k){return y[k+2*U];}
 const I&operator[](int k)const{return y[k+2*U];}
 double sumabs(int n)const{
   I z=0;for(int i=-n;i<=n;i++)z=z+I(y[i+2*U].ab());
   return z.h;
 }
};
inline void plus(I* dst,const I* in,I a,int n){
 if(a.ab()>0)for(int j=0;j<n;j++)dst[j]=dst[j]+in[j]*a;
}
void gram(LP&z,const Row<I>&g,const Row<I>&h,int d){
  for(int n=1;n<=TT;n++){
    const auto &a=g[n],&b=h[n];
    for(int k=kd;k<=ku;k++)if(a[k].ab()>0){
       int off=kd;
       if(d)off=max(kd,k);
       plus(&z[off-k],&b[off],a[k],ku-off+1);
    }
  }
}
struct Gram{
 LP z,t0,BK;
 vector<LP>b;
 Gram(const Fam<I>&F,const grid&R):b(rows){
   // G is the matrix F T_0 including the constraint row.
   // W equals K G on the other rows.
   Fam<I>G,W;
   for(int r=0;r<rows;r++)
     for(int i=0;i<TT;i++)for(int j=0;j<TT;j++)
       plus(&G[r+cidx][i+1][kd],&F[r+cidx][j+1][kd],R[i][j],Span);
   for(int r=1;r<rows;r++)for(int s=1;s<rows;s++)if(K[r][s].ab()>0)
     for(int i=1;i<=TT;i++)
       plus(&W[r+cidx][i][kd],&G[s+cidx][i][kd],K[r][s],Span);
   gram(z,F[cidx],G[cidx],1);
   for(int r=1;r<rows;r++){
     gram(t0,F[r+cidx],W[r+cidx],1);
     gram(b[r],F[cidx],G[r+cidx],0);
   }
   vector<LP>w(rows);
   for(int r=1;r<rows;r++)for(int s=1;s<rows;s++)
      plus(&w[r][-U],&b[s][-U],K[r][s],2*U+1);
   for(int r=1;r<rows;r++)for(int k=-U;k<=U;k++)plus(&BK[0],&w[r][k],b[r][k],U-k+1);
   for(int j=1;j<=2*U;j++){
     z[-j]=z[j];t0[-j]=t0[j];BK[-j]=BK[j];
   }
 }
 LP objective(I target){
   LP v;
   for(int i=-U;i<=U;i++)plus(&v[i-U],&z[-U],t0[i],2*U+1);
   for(int i=0;i<=2*U;i++)v[i]=v[i]-target*z[i]-BK[i];
   for(int i=1;i<=2*U;i++)v[-i]=v[i];
   return v;
 }
};
// upper bound on real symmetric trig polynomial
double upper(const LP&v,int steps=48){
 auto eval=[&](I x){
  I a=1,b=x,s=v[0];
  for(int i=1;i<=2*U;i++){
   s=s+2*v[i]*b;
   I r=2*x*b-a;a=b;b=r;
   if(!b.meet(I(-1,1)))throw runtime_error("Chebyshev");
  }
  return s;
 };
 I v1=0;
 for(int i=1;i<=2*U;i++)v1=v1+I(2*i*i)*v[i].ab();
 double t=-1e99;
 for(int i=0;i<=steps;i++)t=max(t,eval(rat(2*i-steps,steps)).h);
 return (I(t)+v1/steps).h;
}
template<class T> I rnorm(const Row<T>&r,int order=0){
 I f=0;
 for(int n=1;n<=TT;n++){
   I x=0;
   for(int k=kd;k<=ku;k++){
     if constexpr(is_same_v<T,I>)x=x+I(r[n][k].ab());
     else {
       auto v=r[n][k];
       x=x+I((order==2?v.c:order==1?v.b:v.a).ab());
     }
   }
   f=f+sq(x);
 }
 return usqrt(f);
}
I strip(const JetCon<D2>&J,const vector<Row<D2>>&samples){
 I d[2*LT+1],nrm[2*(LT+IM)+1];
 for(int l=-LT;l<=LT;l++)d[l+LT]=rnorm(samples[l+LT]);
 for(int i=0;i<=2*LT;i++)for(int j=-IM;j<=IM;j++)nrm[i+j+IM]=nrm[i+j+IM]+d[i]*ab(J.invJ[abs(j)].a);
 I cost=0;
 for(int m=-LT-IM-1;m<=LT+IM+1;m++)if(m< -neg||m>pos){
   I v=0;
   for(int j=-1;j<=1;j++)if(abs(m+j)<=LT+IM)v=v+sq(nrm[m+j+LT+IM]);
   cost=cost+power(s,max(-m,0))*usqrt(v);
 }
 return cost;
}

// Sharpened uncorrected bound with monotone ratio hypothesis.
struct Base : Box{
 using Box::Box;
 const I L=rat(1265,1000),beta=rat(34,100);
 void gersh(){
   for(int n=1;n<=N+1;n++){
     if(n==N+1){
       for(int i=n-J;i<=n+J;i++){
          rp[i]=I(0,rp[i].h);
          r[i]=q-rp[i];
       }
     }
     I u=(1+sq(r[n]))*b[0]-2*r[n]*b[1];
     for(int m=max(n-J,1);m<=n+J;m++)if(m!=n){
       int a=abs(n-m);
       I h=.5*(power(L,a)+power(L,-a));
       u=u-h*entry(max(n,m),min(n,m)).ab();
     }
     g[n]=u-rat(1,10000000);
   }
 }
 double test(I C,I reserve){
    gersh();
    for(int n=1;n<=N+1;n++)check(g[n].l>(reserve+rat(6,100)).h,"margin");
    I tau=rat(3,10),k=(1-2*tau)/(4*tau*beta),v=tau+(1-2*tau)*k*.5;
    I sum[2];
    for(int n=1;n<=A;n++){
       I y=jj(n);
       for(int i=0;i<2;i++){
         I x=i*rat(3,8);
         double w=0;
         for(I s:{I(1),power(L,n)}){
           I u=sq(s*(1-k*x)+inv(s))*.25/(1-C-v*x)+sq(s)*x/(8*tau*beta);
           w=max(w,u.h);
         }
         sum[i]=sum[i]+I(w)*y/(g[n]-reserve);
       }
    }
    return max(sum[0].h,sum[1].h);
 }
};

void unco(){
 double worst=0;constexpr int boxes=100;
 for(int i=0;i<boxes;i++){
   I q=rat(763,1000)+rat(6,1000)*I(i,i+1)/boxes;
   Base b(q);
   worst=max(worst,b.test(rat(69,100),0));
   JetCon<I> J(q);
   check(J.J0.l>rat(37,100).h&&J.off[1].h<rat(7,100).l,"J bounds");
 }
 cout<<"unadjusted "<<worst<<endl;
 check(worst<.98,"Schur");
}
double F2=0,c1=0,bound=0,proj=0,loss=0;
void derive(I q){
 JetCon<D2> J(D2(q,1));
 Fam<D2>F;
 vector<Row<D2>>samples(2*LT+1);
 J.fill(F,&samples);
 auto error=strip(J,samples);
 I e[rows],h=0;
 for(int i=1;i<rows;i++){
   e[i]=rnorm(F[i+cidx],2);

 }
 for(int i=1;i<rows;i++)for(int j=1;j<rows;j++)h=h+K[i][j].ab()*e[i]*e[j];
 F2=max(F2,usqrt(rat(26,10)*h).h);
 c1=max(c1,(rat(162,100)*rnorm(F[cidx],1)).h);
 loss=max(loss,error.h);
}
void sample(I q,I target){
 JetCon<I> J(q);
 auto T=metric(J);
 Fam<I>F;
 J.fill(F);
 Gram G(F,T);
 auto E=G.objective(target);
 bound=max(bound,(I(upper(E,1024))+1).h);
 proj=max(proj,G.BK.sumabs(2*U));
}
}
int main(){
 using namespace Lift;
 check(fegetround()==FE_TONEAREST);
 weights();unco();
 constexpr int boxes=16;
 for(int i=0;i<=boxes;i++){
   I q=rat(763,1000)+rat(6,1000)*i/boxes;
   sample(q,rat(168,100));
   if(i<boxes)derive(rat(763,1000)+rat(6,1000)*I(i,i+1)/boxes);
 }
 cout<<"boxes "<<boxes<<" P+1 "<<bound<<" projection "<<proj<<endl;
 cout<<"F'' "<<F2<<" c' "<<c1<<" strip "<<loss<<endl;
 check(bound<.999&&proj<.7,"anchors");
 check(F2<8000&&c1<17&&loss<.001,"derivative and strip bounds");
}
