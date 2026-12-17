// Full 9-ring double-error replay. Exact fixed-point arithmetic, no lookup of clean words.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
#ifdef NDEBUG
#error Compile with assertions enabled.
#endif
using I = std::int64_t;
using Word = std::array<I,9>;
constexpr Word p{3,5,7,11,13,17,19,23,29};
constexpr I M=3234846615LL, B=10920, K=15015;
Word w{};
struct Fold { int i,j; I m; };
std::vector<Fold> folds;
I mod(I a, I b) { I r=a%b; return r<0?r+b:r; }
I crt(const Word& y) {
    I s=0;
    for(int i=0;i<9;i++) s+=w[i]*y[i];
    return s%M;
}
// First valid harmonic is sufficient. All valid folds give the same offset.
I direct(I y) {
    for (auto [i,j,m] : folds) {
        I h=m*(2*y-B), k=(h+M)/(2*M), d=h-2*M*k;
        if(-m*K<d && d<m*K) return mod(k*(M/m),M);
    }
    return -1;
}
// 8 bins per observation. Unwrap coarsest to finest in precision (highest j first).
constexpr int L=32;
I lift(I y) {
    // The exact dyadic phase is computed from packed y here. The independent
    // local mixing and jitter experiments live in scaling_noise.py.
    I u=y, s=0;
    std::array<I,L> bins{};
    for(int j=0;j<L;j++) {
        bins[j]=((16*u+M)/(2*M))%8;
        u=(2*u)%M;
    }
    s=bins[L-1];
    I den=8;
    for(int j=L-2;j>=0;j--) {
        I diff=8*s-2*den*bins[j];
        if((diff < -4*den && diff > -12*den) || diff > 4*den) s+=den;
        den*=2;
    }
    return I(((__int128(s)*M+den/2)/den)%M);
}
// All inputs here have y in [0, N); t=2, so try dropping 0 through 4 largest.
I decode(I y, int& removed) {
    I N=M;
    for(int drop=0;drop<=4;drop++) {
        I z=y%N, a=2*z-B, b=2*N;
        I h0=0,h1=1,k0=1,k1=0;
        while(b) {
            I r=mod(a,b), q=(a-r)/b;
            // Test first, before squaring a potentially large denominator.
            I k=q*k1+k0;
            if(__int128(k)*k*K>N) break;
            I h=q*h1+h0;
            h0=h1; h1=h; k0=k1; k1=k; a=b; b=r;
        }
        if(N%k1==0) {
            I x=z-(N/k1)*h1;
            if(0<=x && x<=B) {
                int wrong=0;
                for(I q:p) wrong+=((y-x)%q!=0);
                if(wrong<=2) { removed=drop; return x; }
            }
        }
        N/=p[8-drop];
    }
    return -1;
}
int main() {
    for(int i=0;i<9;i++) {
        I m=M/p[i];
        for(I a=1;a<p[i];a++) if(a*m%p[i]==1) w[i]=a*m;
        assert(w[i]);
        for(int j=i+1;j<9;j++) folds.push_back({i,j,p[i]*p[j]});
    }
    std::vector<Word> faults(1);
    for(int i=0;i<9;i++) for(I a=1;a<p[i];a++) {
        Word e{}; e[i]=a; faults.push_back(e);
        for(int j=i+1;j<9;j++) for(I b=1;b<p[j];b++) {
            e[j]=b; faults.push_back(e); e[j]=0;
        }
    }
    assert(faults.size()==6007);
    I done=0;
    std::array<I,5> counts{};
    for(const Word& e:faults) for(I n=0;n<=B;n++) {
        Word y{};
        for(int i=0;i<9;i++) y[i]=(n+e[i])%p[i];
        I packed=crt(y);
        I offset=direct(packed);
        assert(offset>=0 && mod(packed-offset,M)==n);
        I observed=lift(packed);
        assert(observed==packed);
        int removed=-1;
        I x=decode(observed,removed);
        assert(x==n);
        ++counts[removed];
        for(int i=0;i<9;i++) {
            I saved=mod(y[i]-x,p[i]);
            assert(saved==e[i] && offset%p[i]==saved);
            assert((x+saved)%p[i]==y[i]);
        }
        ++done;
    }
    std::cout<<"cases="<<done<<" success, counts by dropped suffix length:";
    for(I c:counts) std::cout<<" "<<c;
    std::cout<<"\n";
}
