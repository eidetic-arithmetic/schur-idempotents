// Integer interval and finite-horizon estimates for doublet.tex and peaks.tex.
// C++17 using signed 128-bit products. No input files.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using Z=std::int64_t;
using Wide=__int128_t;
constexpr Z D=4000, A=954, B=1045, E=1000000;
constexpr Z unit=10000000, inf=100*unit;
#ifdef SCHUR_RECURRENT
constexpr int end=70*D/100, horizon=47;
#else
constexpr int end=66*D/100, horizon=45;
#endif
constexpr int first=254*D/1000;
struct Arc {
    Z lo=0,hi=0,b=0;
    bool good(int j) const {return b>0 && lo>=j && hi<end;}
};
Z ceilq(Wide x,Wide y) {
    if(x<0 || y<=0) throw std::runtime_error("division");
    return (x+y-1)/y;
}
Arc branch(Z i,Z j,bool longer,bool grow) {
    // price Q in [i,i+1]/D, state X in [j,j+1]/D.
    // p/(DE) <= active coefficient <= P/(DE).
    Z p=i*(longer?624133:E), P=(i+1)*(longer?624135:E);
    // 0.238875 <= sX, coefficient/(sX) <= 0.79625,
    // with both lower and both upper bounds.
    if(A*j*8000<1911*1000*D || B*(j+1)*800>637*1000*D ||
       p*8000<1911*1000*B*(j+1) || P*800>637*1000*A*j) return {};
    // All ratios in [3/10,10/3].
    Z small=A*A*j*j,large=B*B*(j+1)*(j+1);
    if(10*small<3*P*D || 3*large>10*p*D) return {};
    Z lo=D-ceilq(Wide(100145)*P*D,Wide(100000)*E*j);
    Z hi=D-Wide(99981)*p*D/(Wide(100000)*E*(j+1));
    if(lo>hi) throw std::runtime_error("range");
    return {lo,hi,grow ? ceilq(Wide(unit)*P*D,small)
                       : ceilq(Wide(unit)*large,p*D)};
}
int check(bool grow) {
    int largest=0, count=0;
    Z worst=0;
    for(int i=258*D/1000;i<328*D/1000;++i) {
        int start=first;
        while(start<D/2 && !branch(i,start,true,grow).good(start+1)) ++start;
        if(start>=D/2-5) throw std::runtime_error("initial interval");
        std::vector<std::array<Arc,2>> arcs(end);
        for(int j=start;j<end;++j) arcs[j]={branch(i,j,false,grow),branch(i,j,true,grow)};
        std::vector<Z> v(end,unit),w(end);
        std::vector<Z> v2(end,inf),w2(end);
        bool ok=false;
        for(int n=1;n<=horizon;++n) {
            Z worst_now=0;
            for(int j=start;j<end;++j) {
                Z best=inf,both=0,later=inf;
                for(Arc a:arcs[j]) {
                    auto extend=[&](const std::vector<Z>& value) {
                        if(!a.good(start)) return inf;
                        Z m=*std::max_element(value.begin()+a.lo,value.begin()+a.hi+1);
                        return m==inf ? inf : std::min(inf,ceilq(Wide(m)*a.b,unit));
                    };
                    Z z=extend(v);
                    best=std::min(best,z);
                    both=std::max(both,z);
                    later=std::min(later,extend(v2));
                }
                w[j]=best;
                w2[j]=std::min(both,later);
                worst_now=std::max(worst_now,w2[j]);
            }
            v.swap(w);
            v2.swap(w2);
            if(10*worst_now<9*unit) {
                largest=std::max(largest,n);
                worst=std::max(worst,worst_now);
                ++count;
                ok=true;
                break;
            }
        }
        if(!ok) std::cout<<"failed "<<i<<" from "<<start<<std::endl;
    }
    std::cout<<"intervals "<<count<<" longest "<<largest<<" worst "<<worst<<"/"<<unit<<std::endl;
    return count==70*D/1000 ? 0 : 1;
}
int main() {
    if(check(false)) return 1;
#ifdef SCHUR_RECURRENT
    if(check(true)) return 1;
#endif
    return 0;
}
