// Eliminate ordered donor/recipient pairs for all REAL transfer sizes.
// Input: raw Y (n little-endian uint64 heights), Y*Y (m little-endian
// unsigned 128-bit coefficients). Produced by check.py with exact arithmetic.
// The inequalities below round necessary lower bounds DOWN, even for real t.
#include <algorithm>
#include <climits>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

using namespace std;
using Wide = __int128_t;
using I = int64_t;
using Point = pair<int,I>;
constexpr int n=989586, m=2*n-1;
I a[3*n];
Wide c[m];
int ix[m];
I h(int i) {return a[i+n];}  // zero padding
void need(bool b) {if(!b) throw runtime_error("invalid input or certificate");}
I lower(Wide deficit,I v) {
    if(v<=0) return LLONG_MAX;
    return I(min<Wide>(LLONG_MAX,deficit/(2*Wide(v))));
}
int main(int argc,char **argv) {
    need(argc==3);
    const uint16_t one=1;
    need(*reinterpret_cast<const unsigned char*>(&one)==1);
    ifstream heights(argv[1],ios::binary), coeff(argv[2],ios::binary);
    need(bool(heights.read(reinterpret_cast<char*>(a+n),n*8)) && heights.peek()==EOF);
    need(bool(coeff.read(reinterpret_cast<char*>(c),m*16)) && coeff.peek()==EOF);
    for(int i=0;i<n;++i) need(0<=h(i) && h(i)<=h(0));
    need(h(0)<LLONG_MAX);
    for(int j=0;j<m;++j) need(c[j]>=0);
    iota(ix,ix+m,0);
    sort(ix,ix+m,[](int i,int j){return c[i]!=c[j]? c[i]>c[j] : i<j;});
    // Peak for the proposed integer move. Both exceptional squares are elsewhere.
    const Wide T=c[891063]-2*Wide(4580971992LL)*(h(891063-584266)-h(891063-31115));
    need(T>0 && c[ix[0]]-T>2*Wide(h(0)));
    vector<int> bad;
    for(int j:ix) if(c[j]>T) bad.push_back(j);

    // Every transfer of size t removes at most 2 t h(j-p) at index j.
    // The test above ensures t>1. A sentinel of LLONG_MAX exceeds every h(p).
    map<int,vector<Point>> groups;
    int donors=0;
    for(int p=0;p<n;++p) {
        I b=1;
        for(int j:bad) {
            b=max(b,lower(c[j]-T,h(j-p)));
            if(b>h(p)) break;
        }
        if(b<=h(p)) {groups[p/1000].emplace_back(p,b); ++donors;}
    }
    cout<<"high coefficients "<<bad.size()<<" donors "<<donors<<" groups "<<groups.size()<<endl;
    need(bad.size()==29 && donors==7764);
    vector<pair<int,int>> survivors;
    int64_t retained=0;
    for(const auto& block:groups) {
        const auto& P=block.second;
        I t0=LLONG_MAX;
        for(auto point:P) t0=min(t0,point.second);
        vector<int> Q(n);
        iota(Q.begin(),Q.end(),0);
        const int lo=P.front().first,hi=P.back().first;
        // A common necessary test for the whole block. Always keep q
        // whenever the exceptional index p+q is possible in the block.
        for(int i=0;i<20000 && !Q.empty();++i) {
            int j=ix[i];
            I A=0;
            for(auto point:P) A=max(A,h(j-point.first));
            Wide bound=c[j]>T?Wide(A)-1:A+(T-c[j])/(2*Wide(t0));
            if(bound>=h(0)) continue;
            int len=0;
            for(int q:Q) if(h(j-q)<=bound || (lo<=j-q && j-q<=hi)) Q[len++]=q;
            Q.resize(len);
        }
        retained+=int64_t(P.size())*Q.size();
        // Reuse effective rejecting rows as a speed-up only. Each is
        // rechecked with the current p and the current set of recipients.
        vector<int> first;
        for(auto [p,b]:P) {
            vector<Point> good;
            for(int q:Q) if(p!=q) {
                I t=b;
                for(int j:bad) if(p+q!=j) {
                    const I v=h(j-p)-h(j-q);
                    if(v<=0) {t=LLONG_MAX; break;}
                    if(2*Wide(v)*t<c[j]-T) t=max(t,lower(c[j]-T,v));
                    if(t>h(p)) break;
                }
                if(t<=h(p)) good.emplace_back(q,t);
            }
            vector<int> used;
            auto prune=[&](int j) {
                Wide d=T-c[j];
                I hp=h(j-p);
                size_t len=0;
                for(auto [q,t]:good) {
                    I hq=h(j-q);
                    if(hp>=hq || p+q==j || 2*Wide(hq-hp)*t<=d) good[len++]={q,t};
                }
                if(len<good.size()) used.push_back(j);
                good.resize(len);
            };
            for(int j:first) {if(good.empty()) break; prune(j);}
            for(int i=int(bad.size());i<m && !good.empty();++i) {
                int j=ix[i];
                if(T-c[j]>=2*Wide(h(0))*h(p)) break;
                prune(j);
            }
            for(auto v:good) survivors.emplace_back(p,v.first);
            first.swap(used);
        }
    }
    cout<<"block-filter pair count (before diagonal removal) "<<retained<<endl;
    for(auto [p,q]:survivors) cout<<"surviving pair "<<p<<" "<<q<<endl;
    need(survivors==vector<pair<int,int>>{{584266,31115}});
    cout<<"PASS elimination for real transfers"<<endl;
}
