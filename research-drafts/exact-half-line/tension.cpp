#include "wire.hpp"
namespace tension {
using namespace wire;
// Upper bound for the variation of the exterior message, in units
// of the pure mass at the cut.  k runs backwards towards the mark.
struct History {
    int H;
    vector<I> y,inv,dev;
    explicit History(int h):H(h),y(h+1),inv(h+1),dev(h+1) {
        for(int k=0;k<=H;++k) {
            inv[k]=omega()/pure(-k);
            I f=relative(max(1,H-k));
            int j=H-k;
            if(j>0) f=inflate(1,(power(r(),j)*(j%2?I(.04)*power(r(),j):I(.0068))+1.e-35).h);
            if(k==H) f=hull(f,reciprocal(amplitude()*omega()));
            y[k]=inv[k]/f;
            dev[k]=abs(inv[k]*(1-f)/f);
        }
    }
    I compare(I s,I& left,I& right) const {
        I t=sq(s), e=power(r(),H);
        I a=I(.85,8.)*e;
        I b=I(.85,4.4)*e;
        I delta=I(0,s.h<16?2.1:7.2)*e;
        for(int k=H-1;k>=1;k-=2) {
            I v=1+t*a*y[k+1],w=1+t*b*inv[k+1];
            delta=dev[k]+(delta+t*a*b*dev[k+1])/(v*w);
            a=y[k]+a/v; b=inv[k]+b/w;
        }
        I v=1+t*a*y[0],w=1+t*b*inv[0];
        left=s*a/v;right=s*b/w;
        return (delta+t*a*b*dev[0])/root(a*b*v*w);
    }
};
struct Influence {
    History h;
    int lo=-34,hi=34;
    I b;
    I p[D+1],res[D+1],source[D+1];
    Influence(const Half& a,const Half& other,int H):h(H),b(a.cut) {
        for(int j=0;j<=D;++j) {
            p[j]=a.actual[j]/b;
            source[j]=other.actual[j]/b;
            if(j) {
                int k=D-j+1;
                double c=k>=35?.125:k>=15?.100:.058;
                I prior=j==1?a.cut*I(.99999,1.00001):a.actual[j-1];
                res[j]=reciprocal(widen(c)*root(a.actual[j]*prior));
            }
        }
    }
    std::array<I,2> measure(I s) const {
        I left,right;
        I change=h.compare(s,left,right);
        I m=ratio(I(0,up(source[0].h*1.01)),s);
        for(int j=1;j<=D;++j)
            m=reciprocal(plus(ratio(s,source[j]),m));
        I slope=0,metric=0,through=1;
        for(int j=D;j>=1;--j) {
            I x=ratio(s,p[j]);
            I c=fraction(m,x);
            slope=1-c*plus(1,slope);
            slope={max(-1.,slope.l),min(1.,slope.h)};
            metric=res[j]*sq(slope)+sq(c)*metric;
            through=times(through,c);
            m=reciprocal(plus(x,m));
        }
        metric=metric+sq(slope)*(I(10)*power(r(),D+1)/(1-r()));
        I v=change*root(cap_variance(left*m)*cap_variance(right*m));
        return {v*root(metric),v*through*root(33)};
    }
    std::array<double,2> full(int width) const {
        I a(0),g(0);
        for(int k=lo;k<hi;++k)
            for(int j=0;j<width;++j) {
                double u=std::ldexp(1.,k)/width;
                I s((width+j)*u,(width+j+1)*u);
                auto z=measure(s);
                a=a+z[0]*u;g=g+z[1]*u;
            }
        I c=b*widen(.63661977236758134);
        return {(a*c).h,(g*c).h};
    }
};
} // namespace tension
int main() {
    using namespace tension;
    begin_check();
    {   // Sharper uniform bound for the energy estimate.
        History h(88);
        I a,b;
        double e=h.compare(I(0,0x1p-12),a,b).h;
        for(int k=-12;k<4;++k) for(int j=0;j<64;++j) {
            double u=std::ldexp(1.,k)/64;
            e=max(e,h.compare(I((64+j)*u,(65+j)*u),a,b).h);
        }
        require(e<.0000179,"relative message error");
        std::cout<<"history through 16 "<<e<<std::endl;
    }
    Polynomials f;
    const int n=2;
    for(int H:{88}) {
        double p=0,q=0;
        for(int i=-n;i<n;++i) {
            Half a(f,i,n),other(f,-i-1,n);
            auto z=Influence(a,other,H).full(64);
            p=max(p,z[0]);q=max(q,z[1]);
        }
        require(p<widen(.00085).l && q<widen(.0000001).l,"gradient");
        std::cout<<H<<" side "<<p<<" through "<<q<<std::endl;
    }
    end_check();
}
