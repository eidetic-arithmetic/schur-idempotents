// Interval covering for Schur norms by individual path tests.
#include <iostream>
#include <iomanip>
#include <ctime>
#include <sstream>
#include <string>
#ifdef SCHUR_FINE
#ifndef SCHUR_WIDE
#define SCHUR_WIDE
#endif
#include "fine.hpp"
#endif
#include "response.hpp"
namespace paving {
using namespace response;
using std::cerr;
using std::cout;
using std::endl;
using std::istream;

// Only trial selection. No stationarity, positivity or accuracy
// conclusion in the proof depends on the search algorithm.
Point guess(const Grid& t,int d,double price,double decay) {
    int n=d+1;
    Point p(n),s(n),left(n),right(n),xi(n),g(n);
    RealMatrix H(n,Point(n));
    double a=std::sqrt(t.b);
    for(int j=1;j<d;++j) {
        double v=(std::pow(decay,j*.5)+a*std::pow(decay,(d-j)*.5))/
                  (1+std::pow(decay,d*.5));
        p[j]=v*v;
    }
    p[0]=t.i.leaf;
    p[d]=t.b*t.j.leaf;
    for(int iter=0;iter<14;++iter) {
        for(int j=0;j<n;++j) {
            std::fill(H[j].begin(),H[j].end(),0.);
            g[j]=-price*p[j];
        }
        for(int k=radius-363;k<=radius+363;k+=3) {
            double u=t.i.table[k].s.mid(),w=t.i.table[k].measure.mid()*3;
            s[0]=u+(p[0]+t.input(0,k).v.mid())/u;
            s[d]=u/t.b+(p[d]+t.b*t.input(1,k).v.mid())/u;
            xi[0]=p[0]/u; xi[d]=p[d]/u;
            for(int j=1;j<d;++j) {
                s[j]=u/p[j]; xi[j]=-s[j];
            }
            double q=0;
            for(int j=0;j<n;++j) {left[j]=q;q=1/(s[j]+q);}
            q=0;
            for(int j=d;j>=0;--j) {
                double G=1/(s[j]+q+left[j]);
                double h=G*((j==0 || j==d)?xi[j]:q+left[j]);
                g[j]+=w*h; H[j][j]+=w*h*h;
                double v=G*G*w*xi[j];
                for(int l=j+1;l<=d;++l) {
                    v*=-right[l]*right[l];
                    H[j][l]+=v*xi[l];
                }
                right[j]=q=1/(s[j]+q);
            }
        }
        // Symmetric elimination and triangular solve on the open chart.
        for(int j=0;j<n;++j) {
            require(H[j][j]>0,"search pivot");
            for(int k=j+1;k<n;++k) {
                double h=H[j][k]/H[j][j];
                for(int l=k;l<n;++l) H[k][l]-=h*H[j][l];
                g[k]-=h*g[j];
            }
        }
        double size=0;
        for(int j=d;j>=0;--j) {
            for(int k=j+1;k<n;++k) g[j]-=H[j][k]*g[k];
            g[j]/=H[j][j];
            size=max(size,abs(g[j]));
        }
        if(size<2.e-10) break;
        for(int j=0;j<n;++j) p[j]*=std::exp(max(-1.,min(g[j],1.)));
    }
    return p;
}

struct Price {
    I interval;
    double mid,spread,decay,v;
    Box left,right;
    int pieces;
    bool scale_states=false;
    double origin=0;
    void read(istream& in) {
        require(bool(in>>interval.l>>interval.h>>v>>decay>>pieces
                       >>left.e>>left.h>>right.e>>right.h),"prices");
        if(pieces<0) {
            require(pieces>=-4096 && bool(in>>origin) && origin>=1 && origin<interval.l,
                    "state origin");
            scale_states=true;
            pieces=-pieces;
        }
        require(interval.l>1.274 && interval.h<1.3 && interval.l<interval.h &&
                v>0 && v<=1 && decay>.5 && decay<1 && pieces>=1 && pieces<=4096,
                "price range");
        mid=interval.mid();spread=(interval-mid).mag();
    }
};
struct State {
    Label p;
    I allowed;
    void read(istream& in,const Price& v) {
        require(bool(in>>allowed.l>>allowed.h) && allowed.l<allowed.h,"states");
        p.read(in);
        check_label(p,v.left,v.right,v.interval);
    }
};
struct Cell {
    double lo,hi,b,rad;
#ifdef SCHUR_FINE
    fine::Value value;
#endif
    Report data;
    Report enclose(const Price& v,const Label& src,const Label& dst,
                          int d,double b,double l,bool cold) {
        Grid grid(b,src,dst,cold);
        Trial y(grid,guess(grid,d,v.mid,v.decay));
        Chart u(y,v.mid,v.spread,l);
#ifdef SCHUR_FINE
        value.evaluate(grid,y,u);
#endif
        return Report(grid,y,u,v.left,v.right,v.interval);
    }
    Cell(const Price& v,const Label& src,const Label& dst,int d,double L,double U,bool cold=false)
       :lo(L),hi(U),b((L+U)*.5),rad((I(lo,hi)/b-1).mag()),
        data(enclose(v,src,dst,d,b,rad,cold)) {
        require((cold && lo==1 && hi==1) ||
                (lo>0 && lo<b && b<hi && hi<=1),"cell intervals");
    }
#ifdef SCHUR_FINE
    I base(double price) const {return value.base(price);}
    I slope(double price,const Price&) const {return value.linear(price);}
#else
    I base(double price) const {return data.energy-data.mass*price;}
    I slope(double price,const Price& v) const {
        return data.derivative-(I(price)-v.mid)*data.dmass;
    }
#endif
    I edge(double point,double price,const Price& v) const {
        I l=I(point)/b-1;
        return base(price)+l*slope(price,v)-.5*sq(l)*data.curvature;
    }
    // Upper bound on K+lower penalty - b'(t+beta_j-left_j)
    // throughout the cell. Here b'=b*(1+lambda).
    double threshold(I delta,double t,const Price& v) const {
        I q=b*delta;
        double x=(slope(t,v)-q).mag(),h=data.curvature.l;
        I increment;
        if(h>0 && (I(rad)*h).h>x) increment=.5*sq(x)/h;
        else increment=I(rad)*x-.5*sq(rad)*h;
        return (base(t)+data.lower_loss-q+increment).h;
    }
};
struct Arrow {
    int source,dest,d;
    double l,r;
    vector<Cell> cells;
    // Returns an inner interval of states. Reversed endpoints denote empty.
    I cover(const Price& v,const State& i,const State& j,I prices) const {
        if(cells.empty()) return {1.,-1.};
        double floor=i.allowed.l,sup=-1.e20;
        double left=1.e20,right=-1.e20;
        // Keep each upper witness fixed over the price subinterval.
        for(const auto& z:cells) {
            double cap=1.e20,L=-1.e20,R=1.e20;
            for(double t:{prices.l,prices.h}) {
#ifdef SCHUR_FINE
                // Both endpoint charges were subtracted in the cell.
                I A(0.),B(0.);
#else
                I A=i.p.energy-I(t)*i.p.leaf-i.p.beta;
                I B=I(t)+j.p.beta;
#endif
                I kL=cells.front().edge(l,t,v)+cells.front().data.lower_loss;
                I kR=cells.back().edge(r,t,v)+cells.back().data.lower_loss;
                floor=max(floor,(z.threshold(B-j.allowed.l,t,v)-A).h);
                I k=z.base(t)-z.data.upper_loss;
                cap=min(cap,(k-z.b*(B-j.allowed.h)-A).l);
                L=max(L,((z.b*kL-l*k)/(I(z.b)-l)-A).h);
                R=min(R,((r*k-z.b*kR)/(I(r)-z.b)-A).l);
            }
            sup=max(sup,cap);
            left=min(left,L);
            right=max(right,R);
        }
        return {max(floor,up(left)),min({sup,down(right),i.allowed.h})};
    }
};

struct Batch {
    Price v;
    vector<State> labels;
    vector<vector<Arrow>> arcs;
    vector<std::pair<int,I>> seed;
    int cells=0,arr=0;
    double load=0;
    int min_gap=1000,max_gap=0;
    double first=1,last=0;
    I seed_argument(I t) const {
#ifdef SCHUR_FINE
        return t-v.mid;
#else
        return t;
#endif
    }
    void index(int i) const {require(i>=0 && i<int(labels.size()),"index");}
    void read(istream& in,bool diag) {
        v.read(in);
        int n,h,k;
        require(bool(in>>n>>h>>k) && n>0 && n<=512 && h>=1 && h<=128
                 && k>0 && k<100000,"counts");
        labels.resize(n); arcs.resize(n);
        for(auto& z:labels) z.read(in,v);
        for(int j=0;j<h;++j) {
            int i,d;
            require(bool(in>>i>>d) && d>=3 && d<=511 && d%2,"central spacing");
            index(i); min_gap=min(min_gap,d);max_gap=max(max_gap,d);
            const auto& l=labels[i];
            Cell central(v,l.p,l.p,d,1.,1.,true);
            const auto& a=central.data;
            if(v.scale_states && a.load>1) continue;
            require(a.load<=1,"seed response");
            load=max(load,a.load);
            // State affine tests. The fine mode centers at the price midpoint.
#ifdef SCHUR_FINE
            I base=central.base(v.mid)-.5*I(0,a.central_gain);
            I slope=central.value.coefficient.outer();
#else
            I base=I(l.p.beta)-.5*(a.energy+I(0,a.central_gain));
            I slope=1+.5*a.mass;
#endif
            seed.push_back({i,base});
            seed.push_back({i,slope});
            if(diag) cout<<"initial "<<i<<" load "<<a.load<<" states "
                         <<(base+slope*seed_argument(v.interval)).l/v.v<<" "
                         <<(base+slope*seed_argument(v.interval)).h/v.v<<endl;
        }
        for(int j=0;j<k;++j) {
            Arrow a{};
            int m;
            double l,r;
            require(bool(in>>a.source>>a.dest>>a.d>>l>>r>>m) &&
                    a.d>=3 && a.d%2 && a.d<=511 && m>=-512 && m<=512 && m!=0 &&
                    l>=.1 && l<r && r<1,"arrow");
            index(a.source); index(a.dest);
            min_gap=min(min_gap,a.d);max_gap=max(max_gap,a.d);
            first=min(first,l);last=max(last,r);
            auto& p=labels[a.source];auto& q=labels[a.dest];
            bool geometric=m<0;
            if(geometric) m=-m;
            double x=l;
            for(int u=0;u<m;++u) {
                double y=u+1==m?r:(geometric?
                    l*std::pow(r/l,(u+1.)/m):l+(r-l)*(u+1)/m);
                a.cells.emplace_back(v,p.p,q.p,a.d,x,y);
                if(diag && a.cells.back().data.load>1) {
                    auto& z=a.cells.back().data;
                    cout<<"trim "<<j<<" "<<u<<" "<<z.load
                        <<" "<<z.attained[0].e/v.v<<" "<<z.attained[0].h/v.v
                        <<" "<<z.attained[1].e/v.v<<" "<<z.attained[1].h/v.v<<endl;
                }
                x=y;
            }
            // Retain the longest consecutive run of good cells, if any.
            int best=0,at=0;
            for(int u=0,start=0;u<m;++u) {
                if(a.cells[u].data.load>1) start=u+1;
                if(u+1-start>best) {best=u+1-start;at=start;}
            }
            if(!best) continue;
            a.cells.erase(a.cells.begin()+at+best,a.cells.end());
            a.cells.erase(a.cells.begin(),a.cells.begin()+at);
            a.l=a.cells.front().lo; a.r=a.cells.back().hi;
            for(const auto& z:a.cells) {
                require(z.data.load<=1,"response");
                load=max(load,z.data.load);
            }
            if(diag) {
                I good=a.cover(v,p,q,v.mid);
                cout<<"arc "<<j<<" "<<a.source<<" "<<a.dest<<" "<<a.d<<" "<<best
                    <<" "<<good.l/v.v<<" "<<good.h/v.v<<endl;
            }
            cells+=best;++arr;
            arcs[a.source].push_back(std::move(a));
        }
    }

    bool check(bool diag,int choices) {
        vector<I> ref;
        for(const State& s:labels) ref.push_back(s.allowed);
        bool pass=true;
        double a=v.interval.l;
        for(int k=0;k<v.pieces;++k) {
            double b=k+1==v.pieces?v.interval.h:
                 v.interval.l+(v.interval.h-v.interval.l)*(k+1)/v.pieces;
            require(b>=a,"price division");
            I t(a,b); a=b;
            if(v.scale_states) {
                // These binary64 numbers just choose the test intervals
                // for this price piece.  All tests below use them verbatim.
                double scale=(t.mid()-v.origin)/(v.mid-v.origin);
                for(int i=0;i<int(ref.size());++i) {
                    I J(ref[i].l*scale,ref[i].h*scale);
                    require(J.l<J.h && std::isfinite(J.l) && std::isfinite(J.h),
                            "scaled interval");
                    labels[i].allowed=J;
                }
            }
            bool start=false;
            for(int j=0;j<int(seed.size());j+=2) {
                I X=seed[j].second+seed[j+1].second*seed_argument(t);
                I allowed=labels[seed[j].first].allowed;
                if(allowed.l<=X.l && X.h<=allowed.h) start=true;
            }
            if(!start) {
                if(diag) cout<<"missing seed "<<k<<endl;
                pass=false;
            }
            for(int c=0;c<choices;++c)
            for(int i=0;i<int(labels.size());++i) {
                I domain=labels[i].allowed;
                vector<I> ordered;
                for(const auto& z:arcs[i]) {
                    if((z.d/2)%choices!=c) continue;
                    I h=z.cover(v,labels[i],labels[z.dest],t);
                    if(h.l<=h.h) ordered.push_back(h);
                }
                std::sort(ordered.begin(),ordered.end(),
                          [](I x,I y){return x.l<y.l;});
                double x=domain.l;
                ordered.push_back(domain.h);
                for(I h:ordered) {
                    if(h.l>x) {
                        if(diag)cout<<"gap "<<k<<" "<<i<<" "<<x/v.v<<" "<<h.l/v.v<<" class "<<c<<endl;
                        pass=false;
                    }
                    x=max(x,h.h);
                }
            }
        }
        return pass;
    }
};
} // namespace paving

int main(int argc,char** argv) {
    using namespace paving;
    bool diag=false;
    int choices=1;
    for(int k=1;k<argc;++k) {
        if(std::string(argv[k])=="--detail") diag=true;
        else if(std::string(argv[k])=="--bits") choices=2;
        else throw std::runtime_error("arguments");
    }
    begin_check();
    cout<<std::setprecision(10);
    int n=0;
    bool pass=true;
    I chain;
    int min_gap=1000,max_gap=0;
    double first=1,last=0;
    for(;;) {
        std::cin>>std::ws;
        if(std::cin.eof()) break;
        Batch p;
        double begin=std::clock();
        p.read(std::cin,diag);
        bool ok=p.check(diag,choices);
        if(!n) chain=p.v.interval;
        else {
            require(p.v.interval.l<=chain.h && p.v.interval.h>=chain.l,"price gap");
            chain=hull(chain,p.v.interval);
        }
        min_gap=min(min_gap,p.min_gap);max_gap=max(max_gap,p.max_gap);
        first=min(first,p.first);last=max(last,p.last);
        cout<<(ok?"verified ":"failed ")<<++n<<" t "<<p.v.interval.l<<" "
            <<p.v.interval.h<<" labels "<<p.labels.size()<<" arcs "<<p.arr
            <<" cells "<<p.cells<<" load "<<p.load<<" seconds "
            <<(std::clock()-begin)/CLOCKS_PER_SEC<<endl;
        pass=pass && ok;
    }
    end_check();
    require(n>0 && pass,"coverage");
    cout<<std::setprecision(17)<<"covered "<<chain.l<<" "<<chain.h
        <<" choices "<<choices<<" gaps "<<min_gap<<" "<<max_gap<<" ratios "<<first<<" "<<last<<endl;
}
