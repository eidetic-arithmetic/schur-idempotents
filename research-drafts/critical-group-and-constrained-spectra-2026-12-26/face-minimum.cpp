// Exact nonbacktracking return tests for face-minimum.tex
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <set>
#include <utility>
#include <vector>

using namespace std;
using Point = pair<int,int>;
using Count = uint64_t;
constexpr int half_length=19, radius=10, side=2*radius+1;
constexpr int bits=side*side;
using Code = array<uint64_t,(bits+63)/64>;
int id(int x,int y) {
    assert(abs(x)<=radius && abs(y)<=radius);
    return side*(x+radius)+y+radius;
}
void add(Code& a, const Code& b) {
    for (int k=0;k<int(a.size());++k) a[k]^=b[k];
}

set<Point> support(int mask) {
    set<Point> out;
    array<Point,4> start{{{0,0},{1,0},{2,0},{1,1}}};
    for(int i=0;i<4;++i) if((mask>>i)&1) {
        auto [x,y]=start[i];
        for(int j=0;j<6;++j){
            out.emplace(x,y);
            auto t=x;x=-y;y+=t;
        }
    }
    return out;
}

// Reduction by every translate of g supported in the box.
// Use independent bits for the monomials that are not leading terms.
struct Reduction {
    Code mon[bits]{},edge[bits]{};
    Reduction(int mask){
        auto g=support(mask);
        int r=0;
        for (auto [x,y]:g) r=max({r,abs(x),abs(y)});
        int k=0;
        for (int x=-radius;x<=radius;++x) for(int y=-radius;y<=radius;++y) {
            int i=id(x,y);
            if (!g.empty()) {
                const auto [a,b]=*g.rbegin();
                if(max(abs(x-a),abs(y-b))<=radius-r) {
                    for(auto [u,v]:g) if(u!=a || v!=b) {
                        int j=id(x-a+u,y-b+v);
                        assert(j<i);
                        add(mon[i],mon[j]);
                    }
                    continue;
                }
            }
            mon[i][k/64]=uint64_t(1)<<(k%64);
            ++k;
        }
        assert(k==bits-(g.empty()?0:(side-2*r)*(side-2*r)));
        for(int x=-radius;x<=radius;++x) {
            Code partial{};
            for(int y=radius;y>=-radius;--y) {
                add(partial,mon[id(x,y)]);
                edge[id(x,y)]=partial;
            }
        }
    }
};

struct Path {
    Code key;
    int pos,last;
    bool operator<(const Path& b) const {
        return pos<b.pos || (pos==b.pos && key<b.key);
    }
};

struct HalfWalks {
    Reduction red;
    vector<Path> paths;
    HalfWalks(int mask):red(mask){}
    void visit(Path& w,int x,int y,int h,int n,int previous) {
        if(h==n) {
            w.pos=id(x,y);w.last=previous;
            paths.push_back(w);
            return;
        }
        for(int j=0;j<3;++j) if(j!=previous) {
            int nx=x+(h%2?-1:1)*(j==1), ny=y+(h%2?-1:1)*(j==2);
            int i=h%2?id(nx,ny):id(x,y);
            if(j==1) add(w.key,red.edge[i]);
            visit(w,nx,ny,h+1,n,j);
            if(j==1) add(w.key,red.edge[i]);
        }
    }
    Count count(int n) {
        paths.clear();
        paths.reserve(3<<(n-1));
        Path w{};
        visit(w,0,0,0,n,-1);
        assert(paths.size()==(3u<<(n-1)));
        sort(paths.begin(),paths.end());
        Count total=0;
        for(size_t i=0;i<paths.size();) {
            size_t j=i;
            Count by_letter[3]={};
            do {
                total+=2*((j-i)-by_letter[paths[j].last]++);
                ++j;
            } while(j<paths.size() && !(paths[i]<paths[j]));
            i=j;
        }
        return total;
    }
};

// Integral and odd-characteristic upper count. Up to length 24
// every face multiplicity is at most four in absolute value.
struct Test {
    int lim[3][2]{},multiplicity[3][2]{};
    void include(int x,int y) {
        const int coord[3]={x,y,x+y};
        for(int j=0;j<3;++j) for(int i=0;i<2;++i) {
            int z=(2*i-1)*coord[j];
            int &m=multiplicity[j][i], &b=lim[j][i];
            if(!m || z>b) {b=z;m=1;}
            else if(z==b) ++m;
        }
    }
    bool passes() const {
        if(!multiplicity[0][0]) return true;
        for(int j=0;j<3;++j)
            if(multiplicity[j][0]<2 || multiplicity[j][1]<2) return false;
        return true;
    }
};
struct OddWalks {
    static constexpr int length=24;
    int w[bits]{};
    Count total[length/2+1]{};
    bool accept() const {
        Test a,b;
        for(int x=-radius;x<=radius;++x){
            int v=0;
            for(int y=-radius;y<=radius;++y){
                v-=w[id(x,y)];
                assert(abs(v)<=4);
                if(v) a.include(x,y);
                if(v%3) b.include(x,y);
            }
            assert(!v);
        }
        return a.passes() || b.passes();
    }
    void visit(int x,int y,int h,int previous) {
        if(h%2==0) {
            if(max({abs(x),abs(y),abs(x+y)})>(length-h)/2) return;
            if(x==0 && y==0 && h && accept()) ++total[h/2];
        }
        if(h==length) return;
        for(int j=0;j<3;++j) if(j!=previous) {
            int d=(h%2?-1:1);
            int nx=x+d*(j==1),ny=y+d*(j==2);
            int i=h%2?id(nx,ny):id(x,y);
            if(j==1) w[i]+=d;
            visit(nx,ny,h+1,j);
            if(j==1) w[i]-=d;
        }
    }
};
int main() {
    OddWalks a;
    a.visit(0,0,0,-1);
    cout<<-1;
    for(int j=1;j<=a.length/2;++j) cout<<" "<<a.total[j];
    cout<<endl;
    for (int mask=0;mask<16;++mask) if(mask!=1) {
        HalfWalks b(mask);
        cout<<mask;
        for(int j=1;j<=half_length;++j) cout<<" "<<b.count(j);
        cout<<endl;
    }
}
