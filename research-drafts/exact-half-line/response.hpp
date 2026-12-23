// Response and energy enclosures over mass-ratio and price intervals.
#ifndef SCHUR_RESPONSE_HPP
#define SCHUR_RESPONSE_HPP
#include "linkgrid.hpp"

namespace response {
using namespace linkgrid;

// Arbitrary (binary64) frame for the free relative coordinates.
// The factorization itself need not be accurate: all products used
// to certify the frame are recomputed on intervals.
inline RealMatrix frame(const Matrix& H,int n) {
    RealMatrix a(n,Point(n)),b(n,Point(n));
    for(int j=0;j<n;++j) for(int k=j;k<n;++k) {
        double h=H[j][k].mid();
        for(int m=0;m<j;++m) h-=a[m][j]*a[m][k];
        a[j][k]=j==k?std::sqrt(h):h/a[j][j];
        require(a[j][j]>0,"factorization");
    }
    for(int j=n-1;j>=0;--j) for(int k=j;k<n;++k) {
        double h=j==k?1:0;
        for(int m=j+1;m<=k;++m) h-=a[j][m]*b[m][k];
        b[j][k]=h/a[j][j];
        require(std::isfinite(b[j][k]) && b[j][j]>0,"frame");
    }
    return b;
}
inline Matrix rotate(const Matrix& a,const RealMatrix& b) {
    int n=int(b.size());
    Matrix c(n,Row(n)),r=c;
    for(int i=0;i<n;++i) for(int j=0;j<n;++j) for(int k=j;k<n;++k)
        c[i][k]=c[i][k]+a[i][j]*b[j][k];
    for(int j=0;j<n;++j) for(int i=j;i<n;++i) for(int k=i;k<n;++k)
        r[i][k]=r[i][k]+b[j][i]*c[j][k];
    for(int i=0;i<n;++i) for(int k=i+1;k<n;++k) r[k][i]=r[i][k];
    return r;
}
inline Row transform(const Row& a,const RealMatrix& b) {
    int n=int(b.size());
    Row r(n);
    for(int j=0;j<n;++j) for(int k=j;k<n;++k) r[k]=r[k]+a[j]*b[j][k];
    return r;
}
inline I norm2(const Row& v) {
    I h;
    for(I a:v) h=plus(h,sq(a));
    return h;
}
inline I rownorm(const Row& v,const RealMatrix& b) {return root(norm2(transform(v,b)));}

struct Chart {
    // x_j(1+slope_j*lambda+r_j), r=B z, right mark b(1+lambda).
    RealMatrix B;
    Point slope,m;
    double maxm=0,omega=0,rel=0;    // omega bounds the physical relative movement
    double g0=0,eta0=0;
    I derivative,dmass,hll,curvature; // last interval includes the Taylor remainder
    I range;                         // lambda belongs to this interval
    Chart(const Trial& y,double price,double spread,double l):
               B(frame(y.H,y.d+1)),slope(y.d+1),m(y.d+1),range(-l,l) {
        require(l>=0 && l<.2 && spread>=0,"chart range");
        int n=y.d+1;
        Matrix q=rotate(y.H,B);
        Row h(n),p(n),g(n);
        double eta=0;
        for(int j=0;j<n;++j) {
            I err,b;
            for(int k=0;k<n;++k) {
                err=plus(err,abs(q[j][k]-int(j==k)));
                b=plus(b,sq(B[j][k]));
            }
            eta=max(eta,err.h);
            maxm=max(maxm,m[j]=root(b).h);
            h[j]=y.H[j][n];
            p[j]=y.x[j];
            g[j]=y.g[j]-p[j]*price;
        }
        Row z=transform(h,B);
        rel=1;
        for(int j=0;j<n;++j) {
            double a=0;
            for(int k=j;k<n;++k) a-=B[j][k]*z[k].mid();
            slope[j]=a;
            rel=max(rel,abs(a));
        }
        require(eta<.01 && maxm<1.e7 && rel<=2,"frame quality");
        omega=up(l*rel);
        Row mixed(n);
        hll=y.H[n][n];
        derivative=y.g[n];
        for(int j=0;j<n;++j) {
            I f=h[j];
            for(int k=0;k<n;++k) f=f+y.H[j][k]*slope[k];
            mixed[j]=f;
            hll=hll+slope[j]*(f+h[j]);
            derivative=derivative+slope[j]*g[j];
            dmass=dmass+slope[j]*p[j];
        }
        double t=rownorm(mixed,B).h;
        double scale=std::sqrt(max(1.e-20,hll.h));
        double C=(1+I(eta)+t/I(scale)+max(0.,(abs(hll)/sq(scale)-1).h)).h;
        double M=1;
        for(int j=0;j<n;++j)
            M=max(M,root(sq(I(scale)*m[j])+sq(slope[j])).h);
        double a=(I(M)*l).h;
        require(a<.5,"movement");
        I b=1-I(a);
        curvature=inflate(hll,(C*sq(scale)*a/b).h);
        eta0=(eta+C*(1/(sq(b)*b)-1)).h;
        g0=(rownorm(g,B)+spread*rownorm(p,B)+I(t)*l
                          +I(C)*scale*l*((1-I(a)*.5)/sq(b)-1)).h;
    }
};

struct Measure {
    // Norm at the anchor. Lowercase means a weighted supremum.
    I mean;
    double norm=0,sup=0;
    void accumulate(I W,I v) {mean=mean+W*v;}
};
struct Stats {
    Measure x,h,y,w;   // V-target, its linear term, absolute quadratic weight, W
    double S=0,Z=0,C=0,P=0;
    Matrix gram;       // uncentered
    Stats(const Grid& t,const Trial& trial,const Chart& chart,int e) {
        const double b=e?t.j.leaf:t.i.leaf;
        const I N=e?t.j.N:t.i.N;
        const double M=chart.maxm;
        const int d=trial.d,n=d+1,leaf=e*d;
        I c=I(trial.x[leaf])/t.mark(e);
        Row R(n);
        Matrix H(n,Row(n));
        Row X(count),J(count),Y(count),W(count);
        vector<int> sign(n);
        for(int j=0;j<n;++j) sign[j]=sign_at(e,j,d);
        for(int k=0;k<count;++k) {
            const auto& z=trial.out[e][k];
            const Entry& q=t.at(e,k);
            X[k]=z.value-t.target(e,k).v;
            J[k]=(e?-z.far:z.far);
            Y[k]=z.far_abs;
            for(int j=0;j<n;++j) {
                I a=chart.slope[j]-I(e);
                J[k]=J[k]+(sign[j]*a)*z.r[j];
                Y[k]=plus(Y[k],times(sq(a),z.r[j]));
                W[k]=plus(W[k],times(sq(chart.m[j]),z.r[j]));
                I u=times(z.r[j],q.w);
                R[j]=plus(R[j],u);
                for(int l=j;l<n;++l) H[j][l]=plus(H[j][l],times(u,z.r[l]));
            }
            x.accumulate(q.w,X[k]); h.accumulate(q.w,J[k]);
            y.accumulate(q.w,Y[k]); w.accumulate(q.w,W[k]);
        }
        // Each raw relative derivative is bounded in modulus by 38
        // in the sector. The squared denominator has inverse <= 1850
        // times min(1,s^-4). The slope differences are at most three.
        x.mean=integral(x.mean,4.e4)/N;
        h.mean=integral(h.mean,2.2e5)/N;
        y.mean=integral(y.mean,7.e5)/N;
        w.mean=integral(w.mean,(7.5e4*sq(M)).h)/N;
        for(int j=0;j<n;++j) {
            R[j]=sign[j]*integral(R[j],7.5e4)/N;
            for(int l=j;l<n;++l)
                H[j][l]=H[l][j]=(sign[j]*sign[l])*integral(H[j][l],3.e6);
        }
        gram=rotate(H,chart.B);
        I trace;
        for(int j=0;j<n;++j) trace=trace+gram[j][j];
        Row mean=transform(R,chart.B);
        I mean2=norm2(mean);
        S=root(trace-N*mean2).h;
        Row L=mean;
        for(int j=0;j<n;++j) L[j]=L[j]+c*chart.B[leaf][j];
        C=root(N*norm2(L)).h;
        Z=root(trace+N*(norm2(L)-mean2)).h;

        // In the tails V<=2^50*s^2 and B<=2^50*s^2. For V sum the
        // reciprocals at even distances from the receiver plus the far leaf.
        // Also use the unconditional V,B<=2. Bound suprema on a shorter
        // stencil, adjoining these analytic bounds at the two ends.
        I coeff=I(1)/trial.x[(1-e)*d];
        for(int j=2;j<d;j+=2) coeff=coeff+I(1)/trial.x[e?d-j:j];
        coeff=coeff*t.mark(e);
        I end=coeff+t.comparison(e).moment;
        int lo=0,hi=count-1;
        while(lo<radius && times(sq(t.at(e,lo+1).s),end).h<1.e-10) ++lo;
        while(hi>radius && t.at(e,hi-1).s.l>1.e6) --hi;
        lo-=order-1; hi+=order-1;
        require(lo>=0 && hi<count && hi-lo>=2*order-1,"tail cutoff");
        Row Xs,Js,Ys,Ws,Ps;
        I ex,ej,ey,ew;
        Row a(n);
        for(int k=0;k<count;++k) {
            const auto& q=t.at(e,k);
            I r=X[k]-x.mean,j=J[k]-h.mean;
            ex=plus(ex,times(q.w,sq(r))); ej=plus(ej,times(q.w,sq(j)));
            ey=plus(ey,times(q.w,sq(Y[k]))); ew=plus(ew,times(q.w,sq(W[k])));
            if(k<lo || k>hi) continue;
            Xs.push_back(r*q.inv);
            Js.push_back(j*q.inv);
            Ys.push_back(Y[k]*q.inv);
            Ws.push_back(W[k]*q.inv);
            for(int l=0;l<n;++l) a[l]=sign[l]*trial.out[e][k].r[l]-R[l];
            Ps.push_back(sq(q.inv)*norm2(transform(a,chart.B)));
        }
        // The squared integrals have centered or uncentered numerators.
        x.norm=root(integral(ex,1.e6)).h;
        h.norm=root(integral(ej,3.e7)).h;
        y.norm=root(integral(ey,2.3e8)).h;
        w.norm=root(integral(ew,(3.e6*sq(sq(M))).h)).h;

        x.sup=max(supremum(std::move(Xs),1000),((abs(x.mean)+2.e-10)/b).h);
        h.sup=max(supremum(std::move(Js),5500),((abs(h.mean)+4.e-10)/b).h);
        y.sup=max(supremum(std::move(Ys),15000),1.e-8);
        w.sup=max(supremum(std::move(Ws),(1700*sq(M)).h),(2.e-9*sq(M)).h);
        P=root(max(supremum(std::move(Ps),(3.e6*sq(M)).h),
                          sq((root(mean2)+I(2.e-10)*M)/b).h)).h;
    }
};

struct Box {double e,h;};
struct Adjustment {
    double q,loss,fixed;
    Adjustment(const Label& p,Box c,I prices) {
        require(c.e>=0 && c.h>=0 && c.h<.4,"input sizes");
        q=(I(c.h)*p.leaf).h;
        double a=(p.slope-prices).mag();
        I delta=a+sq(c.e)/((1-I(c.h))*p.leaf);
        I v=2*delta/p.N;
        require((v+q).h<p.leaf && (v/p.leaf+c.h).h<.4142,"positive leaf");
        loss=(delta*v).h;
        fixed=(2*sq(a)/p.N).h;
    }
};
inline void check_label(const Label& p,Box left,Box right,I prices) {
    Box both{(I(left.e)+right.e).h,(I(left.h)+right.h).h};
    Adjustment check(p,both,prices);
}

struct Side {
    double mass,small,ratio,eps,leaf,M;
    double dev,zeta,x,inf,S,Z,C,T,P,U,base;
    Side(const Grid& t,const Trial& trial,const Chart& chart,
         const Stats& a,int e,double q) {
        const Label& p=e?t.j:t.i;
        leaf=p.leaf;
        double l=chart.range.mag();
        int d=trial.d,j=e*d;
        I c=I(trial.x[j])/t.mark(e);
        I unit=1+e*chart.range;
        mass=(unit*t.mark(e)).h;
        small=(unit*t.mark(e)).l;
        ratio=reciprocal(unit).h;
        I shift=I(l)*ratio;
        double far=1;
        M=0;
        for(int k=0;k<=d;++k) {
            I change=1+chart.slope[k]*chart.range;
            far=max(far,(I(chart.slope[k])-e).mag());
            double m=(chart.m[k]/change).h;
            if(k==j) {
                I c1=c*change/unit;
                require(c1.l>q,"shifted mass");
                m=(I(m)/(1-I(q)/c1.l)).h;
            }
            M=max(M,m);
        }
        I r=shift/(1-shift*far);
        // Linear change and quadratic remainder of the response.
        I avg=abs(a.x.mean+c-leaf)+shift*abs(a.h.mean+c*(I(chart.slope[j])-e));
        I linear=a.x.norm+shift*a.h.norm;
        dev=(root(sq(linear)+p.N*sq(avg))+shift*r*a.y.norm).h;
        x=(linear+shift*r*a.y.norm).h;
        I point=a.x.sup+shift*a.h.sup+shift*r*a.y.sup;
        zeta=(point+avg/leaf).h;
        inf=(point+shift*r*a.y.mean/leaf).h;
        // Change in the gradient and control of the absolute second moment.
        double m=chart.maxm;
        auto err=[&](I w,I y) {return 2*r*root(w*y)+m*sq(r)*y;};
        I E=err(a.w.norm,a.y.norm),B=err(a.w.mean,a.y.mean),D=err(a.w.sup,a.y.sup);
        eps=E.h; base=a.S;
        S=((a.S+E)*ratio).h;
        Z=((a.Z+E)*ratio).h;
        C=((a.C+E)*ratio).h;
        P=((a.P+D+B/leaf)*ratio).h;
        I divisor=1-I(chart.omega);
        T=((a.w.norm+m*E)*ratio/divisor).h;
        U=((a.w.sup+m*D+(a.w.mean+m*B)/leaf)*ratio/divisor).h;
    }
};
inline double cross(const Stats& a,const Stats& b) {
    I t;
    for(int j=0;j<int(a.gram.size());++j)
        for(int k=0;k<=j;++k)
            t=t+(k==j?1:2)*a.gram[j][k]*b.gram[j][k];
    return root(t).h;
}

// Bounds on K and the penalties for a link. All value data are
// in units of the left mark. The price is interpolated separately.
struct Report {
    double lower_loss,upper_loss;
    double R,theta,kappa,g,g0,tau;
    I energy,mass,derivative,dmass,curvature;
    Box attained[2]{};
    double load=0;
    double central_gain;
    Report(const Grid& t,const Trial& y,const Chart& u,Box left,Box right,I prices)
        :g0(u.g0),energy(y.energy),mass(y.mass),derivative(u.derivative),
         dmass(u.dmass),curvature(u.curvature) {
        const Box box[2]={t.central?right:left,right};
        const Adjustment cost[2]={{t.i,box[0],prices},{t.j,box[1],prices}};
        Stats a(t,y,u,0),b(t,y,u,1);
        const Side z[2]={{t,y,u,a,0,cost[0].q},{t,y,u,b,1,cost[1].q}};
        I chi=(cross(a,b)+I(a.S)*z[1].eps+I(b.S)*z[0].eps
                       +I(z[0].eps)*z[1].eps)*z[0].ratio*z[1].ratio;
        tau=(y.tau*sq((1+I(u.omega))/(1-I(u.omega)))).h;
        double M=max(z[0].M,z[1].M);
        I k[2],w[2],G0=g0,eta=u.eta0,penalty,extra;
        for(int i:{0,1}) {
            const Side& v=z[i];
            I h=box[i].h,e=box[i].e;
            k[i]=1-I(v.zeta)-h;
            I mult=1/((1-I(v.zeta))*k[i]);
            w[i]=v.mass*e*mult;
            G0=G0+v.mass*e*(mult-1)*v.C;
            eta=eta+v.mass*(2*mult*e*v.T+2*h*sq(v.Z)/(sq(k[i])*k[i]));
            penalty=penalty+v.mass*e*v.dev/k[i];
            extra=extra+I(v.mass)*cost[i].loss;
        }
        I Y=I(tau)*box[0].h*box[1].h/(k[0]*k[1]);
        I E=tau*root(I(z[0].mass)*z[1].mass)*box[0].e*box[1].e
                              /(k[0]*k[1]*(1-Y));
        I m1=(2*(y.d+1))*I(M),m2=(6*(y.d+1))*sq(M);
        G0=G0+E*m1;
        eta=eta+E*(sq(m1)/(1-Y)+m2);
        g=(G0+root(sq(w[0]*z[0].S)+sq(w[1]*z[1].S)+2*w[0]*w[1]*chi)).h;
        kappa=(1-eta).l;
        require(kappa>0,"curvature");
        R=g/kappa;
        for(int j=0;j<19;++j) {
            double x=R*M;
            require(x<.5,"large radius");
            R=g*(1+x)*(1+x)/(kappa*(1+x/2));
        }
        R*=1.00001;
        theta=(I(R)*M).h;
        I plus1=1+I(theta),minus1=1-I(theta);
        I den=kappa*(1+I(theta)*.5)/sq(plus1);
        require(theta<1 && (den*R).l>g &&
               ((1+eta)*(1/(sq(minus1)*minus1)-1)).h<kappa,"ball");
        penalty=penalty+E;
        upper_loss=(penalty+extra).h;
        lower_loss=(penalty+I(z[1].mass)*cost[1].fixed+plus1*sq(g)/(2*I(kappa))).h;
        central_gain=(plus1*sq(g0)/(2*I(kappa))).h;

        I trans=tau*sq(plus1/minus1);
        for(int i:{0,1}) {
            int j=1-i;
            const Side& v=z[i];
            I Q=(1+I(v.zeta))*trans/(minus1*(minus1*(1-I(z[j].zeta))
                                                -(1+trans)*box[j].h));
            I remote=Q*root(I(z[j].mass)/v.small)*box[j].e;
            I first=(v.S*(g+G0)+w[i]*sq(v.S)+w[j]*chi)/(2*den);
            double variation=min(first.h,(I(v.S)*R).h);
            I N=i?t.j.N:t.i.N;
            attained[i].e=(I(v.x)+variation+v.T*sq(R)/minus1+remote).h;
            attained[i].h=(I(v.inf)+I(v.P)*R+v.U*sq(R)/minus1+
                                     Q*box[j].h+remote/(v.leaf*root(N))).h;
            const Box& goal=(i || t.central)?left:right;
            load=max({load,(I(attained[i].e)/goal.e).h,(I(attained[i].h)/goal.h).h});
        }
        require(std::isfinite(load),"load");
    }
};

} // namespace response
#endif
