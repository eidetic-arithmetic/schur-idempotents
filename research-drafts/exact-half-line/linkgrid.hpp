// Finite link calculations. See linkgrid.tex for conventions and constants.
#ifndef SCHUR_LINKGRID_HPP
#define SCHUR_LINKGRID_HPP
#include "stencil.hpp"

#include <istream>
#include <utility>
namespace linkgrid {
using namespace stencil;
using Matrix=vector<vector<I>>;
using Row=vector<I>;
using Point=vector<double>;
using RealMatrix=vector<Point>;
constexpr int count=2*radius+1;
struct Atom { double mu2,w; };
struct Signal {
    I v,q,r;    // sums of w times the first three powers of the atom
};
struct Cap {
    vector<Atom> atoms;
    I moment;   // bounds v(s) by moment*s^2
    void read(std::istream& in,int n) {
        require(n>0 && n<=256,"atoms");
        atoms.resize(n);
        I mass;
        for(auto& a:atoms) {
            require(bool(in>>a.mu2>>a.w) && a.mu2>0 && a.w>0,"atom");
            mass=mass+a.w;
            moment=moment+I(a.w)/a.mu2;
        }
        require(mass.h<=2 && moment.h<=0x1p50,"cap bounds");
    }
    Signal operator()(I s2) const {
        Signal z;
        for(const auto& a:atoms) {
            I f=ratio(s2,plus(s2,a.mu2)), t=times(a.w,f);
            z.v=plus(z.v,t);
            t=times(t,f);
            z.q=plus(z.q,t);
            z.r=plus(z.r,times(t,f));
        }
        return z;
    }
};

inline I weight(I s) {return times(s,factor());}
struct Entry {
    I s,measure;
    Signal a,b;
    I den,inv,w;
};
struct Label {
    double beta,leaf;
    Cap A,B;
    // Additional energy at the comparison leaf, slope and negative curvature.
    I energy,slope,N;
    vector<Entry> table;
    Entry entry(I s) const {
        I s2=sq(s);
        Signal a=A(s2),b=B(s2);
        I d=plus(plus(s2,leaf),plus(a.v,b.v)),v=reciprocal(d);
        return {s,weight(s),a,b,d,v,times(weight(s),sq(v))};
    }
    void read(std::istream& in) {
        int m,n;
        require(bool(in>>beta>>leaf>>m>>n) && leaf>=.1 && leaf<=.4
               && abs(beta)<=4,"label");
        A.read(in,m); B.read(in,n);
        table.resize(count);
        for(int k=0;k<count;++k) {
            Entry z=table[k]=entry(node(k-radius));
            I u=times(z.measure,z.inv);
            slope=plus(slope,u);
            N=plus(N,z.w);
            I q=plus(leaf,plus(z.a.q,z.b.q));
            energy=plus(energy,times(2,times(u,q)));
        }
        N=integral(N,2000);
        slope=integral(slope,50);
        energy=integral(energy,10000);
        require(N.l>0,"leaf curvature");
    }
};

struct Grid {
    double b;
    const Label &i,&j;
    bool central;
    vector<Entry> right;
    Grid(double b_,const Label& i_,const Label& j_,bool cold=false)
            :b(b_),i(i_),j(j_),central(cold),right(count) {
        require(b>=0.1 && b<=1,"mark ratio");
        require(!cold || (b==1 && &i==&j),"central link");
        for(int k=0;k<count;++k)
            right[k]=b==1?j.table[k]:j.entry(ratio(node(k-radius),b));
    }
    const Entry& at(int e,int k) const {return e?right[k]:i.table[k];}
    const Signal& input(int e,int k) const {
        const Entry& q=at(e,k);
        return (e || central)?q.b:q.a;
    }
    const Signal& target(int e,int k) const {
        const Entry& q=at(e,k);
        return (e || central)?q.a:q.b;
    }
    const Cap& comparison(int e) const {
        if(e) return j.A;
        return central?i.A:i.B;
    }
    double mark(int e) const {return e?b:1;}
};

struct Output {
    I value,far,far_abs;
    Row r;    // absolute partials, sign for a free site from sign_at
};
inline int sign_at(int end,int j,int d) {
    if(j==0 || j==d) return -1;
    return (end?(d-j):j)%2?1:-1;
}
struct Trial {
    int d;
    Point x;                  // leaf, open path, leaf
    Matrix H;                 // free directions then the right mark group
    I energy,mass;
    Row g;
    double tau=0;
    std::array<vector<Output>,2> out;

    Trial(const Grid& w,const Point& p):d(int(p.size())-1),x(p),
          H(d+2,Row(d+2)),g(d+2) {
        require(d>=3 && d%2==1 && d<=511,"spacing");
        for(double m:x) {
            require(m>=0x1p-40 && m<=4,"mass");
            mass=plus(mass,m);
        }
        for(int e:{0,1}) {
            I c=I(x[e*d])/w.mark(e);
            require(c.l>=.05 && c.h<=.5 && x[e?d-1:1]<=2*w.mark(e),
                    "leaf or first neighbor");
            out[e].resize(count);
        }

        // Paths in the inverse go through right or left cavity diagonals.
        Row t(d+1),L(d+1),R(d+1),xi(d+1),G(d+1),v(d+1);
        for(int k=0;k<count;++k) {
            I u=node(k-radius),nu=weight(u);
            for(int j=1;j<d;++j)
                xi[j]=t[j]=ratio(u,x[j]);
            for(int e:{0,1}) {
                I s=w.at(e,k).s;
                xi[e*d]=ratio(x[e*d],u);
                t[e*d]=plus(plus(s,xi[e*d]),ratio(w.input(e,k).v,s));
            }
            L[0]=reciprocal(t[0]);
            for(int j=1;j<=d;++j) L[j]=reciprocal(plus(t[j],L[j-1]));
            R[d]=reciprocal(t[d]);
            for(int j=d-1;j>=0;--j) R[j]=reciprocal(plus(t[j],R[j+1]));
            G[0]=R[0]; G[d]=L[d];
            v[0]=times(xi[0],G[0]);v[d]=times(xi[d],G[d]);
            for(int j=1;j<d;++j) {
                I a=plus(L[j-1],R[j+1]);
                G[j]=reciprocal(plus(t[j],a));
                v[j]=times(G[j],a);
            }

            // The right mark varies together with its attached cap.
            Signal U=w.input(1,k);
            I sr=w.at(1,k).s;
            I group=(2*U.q-U.v)/sr-sr;
            I increment;
            for(int j=0;j<=d;++j) {
                increment=plus(increment,v[j]);
                g[j]=plus(g[j],times(nu,v[j]));
                H[j][j]=plus(H[j][j],times(nu,sq(v[j])));
                I h=times(nu,times(xi[j],sq(G[j])));
                for(int l=j+1;l<=d;++l) {
                    h=times(h,sq(R[l]));
                    H[j][l]=plus(H[j][l],times(h,xi[l]));
                }
                int sign=((d-j)%2?-1:1)*(j>0 && j<d?-1:1);
                H[j][d+1]=H[j][d+1]+sign*(h*group);
            }

            I minor{1},divisor{1};
            for(int e:{0,1}) {
                I s=w.at(e,k).s;
                Signal a=w.input(e,k);
                const Row& path=e?L:R;
                Output& z=out[e][k];
                z.r.resize(d+1);
                z.value=times(s,path[e?d-1:1]);
                I h=s,prod=1;
                for(int j=1;j<=d;++j) {
                    int l=e?d-j:j;
                    prod=times(prod,path[l]);
                    h=times(h,sq(path[l]));
                    z.r[l]=times(h,xi[l]);
                }
                I other=w.at(1-e,k).s;
                Signal f=w.input(1-e,k);
                z.far=-h*((2*f.q-f.v)/other-other);
                z.far_abs=times(h,plus(other,ratio(f.v,other)));
                // At a mark g=(c+2*sum w F^2+V)/D.
                I gg=times(G[e*d],plus(xi[e*d],
                           ratio(plus(times(2,a.q),z.value),s)));
                increment=plus(increment,gg);
                if(e) {
                    g[d+1]=plus(g[d+1],times(nu,gg));
                    I correction=(8*a.r-6*a.q)*(G[d]/s);
                    H[d+1][d+1]=H[d+1][d+1]+nu*(sq(gg)-correction);
                }
                // prod is the reciprocal minor with this end deleted.
                minor=times(minor,prod);
                I constant=prod*(xi[(1-e)*d]+f.v/other);
                // Lower bound on the minor ratio over the next mesh cell.
                divisor=divisor*(1+I(0,.105)*(1-2*min(1.,constant.h)));
            }
            tau=max(tau,ratio(minor,divisor).h);
            energy=plus(energy,times(nu,increment));
        }
        // Tail outside the frequency grid for the product of inverse minors.
        tau=max(tau,0x1p-125);
        for(int j=0;j<=d;++j) {
            g[j]=integral(g[j],250);
            H[j][j]=integral(H[j][j],1200);
            for(int l=j+1;l<=d;++l) {
                int sign=((l-j)%2?-1:1)*(j==0?1:-1)*(l==d?1:-1);
                H[j][l]=H[l][j]=sign*integral(H[j][l],1200);
            }
            H[j][d+1]=H[d+1][j]=integral(H[j][d+1],1200);
        }
        g[d+1]=integral(g[d+1],500);
        H[d+1][d+1]=integral(H[d+1][d+1],2.e5);
        energy=integral(energy,(d+3)*500.);
    }
};

} // namespace linkgrid
#endif
