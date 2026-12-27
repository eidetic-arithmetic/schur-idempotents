// Four transition pressure estimate. See ray-four.tex.
#define RAY_STRESS_LIBRARY
#include "ray-stress.cpp"
#include <iomanip>
using Line = array<J,12>;
using Saddle = array<array<J,27>,27>;
constexpr int cut = 3296;
struct Data {
    J rho, l, shrink;
    array<J,3> A;
    array<J,2> E;
    J rr,rw,ww;
    Data(const Green& G, int n, J d, J iq) {
        J h = G.g[n], k = G.g[n+K]*iq, v = G.v[n], vp = G.v[n+K];
        J r = sq(d)*h*k;
        l = root(1+4*r);
        shrink = 2/(1+l);
        rho = r*sq(shrink);
        J beta = d*h*shrink, U=r/l, V=U*shrink;
        A = {-G.delta[n+K], k*d*sq(1-beta), G.g[n+K]};
        E = {-V*vp, beta-2*V};
        rr = -U*(v+2)*vp;
        rw = 2*U*vp;
        ww = 2*V;
    }
};
void add(Saddle& P, const Green& G, int n, J s, J d, J iq, J b) {
    J a=1;
    Line B{},C{};
    array<Line,12> H{};
    for(int i=0;i<4;i++) {
        Data z(G,n+i*K,d,iq);
        int t=3*i;
        Line f{};
        for(int j=0;j<t;j++) f[j]=B[j]*z.shrink;
        f[t]=z.E[0]; f[t+1]=z.E[1];
        H[t][t]=z.rr; H[t+1][t]=z.rw; H[t+1][t+1]=z.ww;
        for(int j=0;j<=t+1;j++) {
            J w=z.l*f[j];
            C[j]=C[j]+a*z.shrink*w;
            for(int l=0;l<=j;l++) H[j][l]=H[j][l]+w*f[l];
        }
        for(int j=0;j<t;j++) B[j]=z.rho*B[j];
        for(int j=0;j<3;j++) B[t+j]=z.A[j];
        a=a*z.rho;
    }
    Data z(G,n+4*K,d,iq);
    J D=inv(1-(1+b)*sq(a)),W=sq(z.rho)/b;
    Line R{},V{};
    for(int i=0;i<12;i++) {
        R[i]=C[i]-b*a*B[i];
        V[i]=C[i]+a*B[i];
    }
    for(int i=0;i<12;i++) {
        for(int j=0;j<=i;j++) {
            J r=H[i][j], w=B[i]*B[j];
            P[i][j]=P[i][j]+s*(r-b*w-D*R[i]*R[j]);
            P[15+i][15+j]=P[15+i][15+j]-s*(D*V[i]*V[j]+W*w);
        }
        for(int j=0;j<12;j++) {
            J r=H[max(i,j)][min(i,j)];
            P[15+i][j]=P[15+i][j]+s*(r+B[i]*B[j]-D*V[i]*R[j]);
        }
        for(int j=0;j<2;j++) P[15+i][12+j]=P[15+i][12+j]+s*B[i]*z.l*z.shrink*z.E[j];
    }
    P[12][12]=P[12][12]+s*b*(z.l*sq(z.E[0])+z.rr);
    P[13][12]=P[13][12]+s*b*(z.l*z.E[1]*z.E[0]+z.rw);
    P[13][13]=P[13][13]+s*b*(z.l*sq(z.E[1])+z.ww);
}

void cell(double lo,double hi) {
    J a((lo+hi)/2,(hi-lo)/2,0,1e-15),ia=inv(a);
    J q=sq(sq(sq(sq(a)))),d=2*q/(1+q),iq=inv(q);
    check(q.lo()>.762&&q.hi()<.770,"q range");
    static Vec grid;
    grid[T]=1;
    for(int n=1;n<=T;n++) {
        grid[T-n]=a*grid[T-n+1];
        grid[T+n]=ia*grid[T+n-1];
    }
    static Green G;
    G.make(grid,q);
    J mu=-lg(a-1)*J(0.63661977236758134308,0,0,1e-16);
    J b=100*sq(sq(iq))/99-1;
    Saddle P{};
    for(int n=T-cut;n<=T+cut;n++) add(P,G,n,grid[n],d,iq,b);
    for(int i=0;i<27;i++) for(int j=0;j<=i;j++) P[i][j]=P[i][j]*mu;
    J discount=1;
    for(int i=2;i<12;i+=3) {
        discount=discount*q;
        P[14][i]=P[15+i][14]=discount;
    }
    for(int i=0;i<27;i++) for(int j=0;j<=i;j++) {
        J z=P[i][j];
        check(isfinite(z.ab())&&z.y==0&&z.q==0&&z.r==0&&z.e>=0);
        cout<<z.m<<" "<<z.x<<" "<<z.p<<" "<<z.e<<"\n";
    }
}
int main() {
    check(fegetround()==FE_TONEAREST);
    cout<<setprecision(17);
    constexpr int count=12;
    double lo=.98323;
    for(int j=1;j<=count;j++) {
        double hi=j==count?.98372:.98323+j*.00049/count;
        cell(lo,hi);
        lo=hi;
    }
}
