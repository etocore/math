# Silent bad readings cost twice as much as known erasures

Under the [phase-ambiguity theorem](2026-11-25-phase-diameter-shortcuts.md), suppose up to s signed readings can be arbitrarily wrong, with their identities not revealed. Separately, up to r signed readings can be erased with their identities revealed. Every other signed report has its specified error bound. The unsigned phase constraints remain as in that theorem. The **exact worst compatible-pair ambiguity** equals the largest augmented graph diameter after deleting up to r+2s signed chord labels.

For the upper bound, if two different worlds accept the same stream, remove the observed erased labels and the union of both worlds' possible corrupted-label sets. That removes at most r+2s and every remaining signed reading fits both worlds. Apply the diameter theorem to the survivors. For the lower bound choose a deletion set attaining the maximum. Distribute it into E, S1, S2 with sizes at most r,s,s. Invoke the mirrored shortest-distance construction on the remaining signed links to get identical unsigned observations and jointly feasible honest data on surviving links. Erase E. On S1 report the second world's true reading and let the first world mark it bad; on S2 do the reverse. Thus the codes' usual double-error-versus-erasure counting is sharp here too, for a continuous phase ambiguity rather than only an exact decoding threshold. The same reasoning applies to the [quadrature model](2026-11-25-phase-hardware-noise-budget.md) with its simultaneous amplitude feasibility assumptions. The result is about worst ambiguity and does not supply an efficient decoder or a half-diameter error guarantee.

## Four readings on 20 vertices
With zero error on honest chords, the four equally spaced cycle links from the earlier [finite optimum](2026-11-25-optimal-four-phase-chords.md) give 4a with up to one known erasure but **9a** with one silent bad value. The best any four exact signed links can do against one silent bad value is **7a**, from exhaustive finite replay covering all rotations and repeated links. One witness is (0,4), (0,9), (0,13), (4,13). The alternative (0,4), (0,9), (0,13), (4,15) also attains 7a while keeping 4a with no fault; its one-erasure guarantee is 6a. These design targets differ. Six links, all pairs on the four equally spaced anchors, suffice to retain the 4a guarantee against one silent bad report because K4 stays connected after any two deletions. We have not proved that six are necessary.

Replay output (exact bit mask contraction and BFS, 19,141,759 designs):
```text
two losses 9 (0,1) (0,1) (0,1) (0,1)
two losses 8 (0,2) (0,5) (0,7) (0,9)
two losses 7 (0,4) (0,9) (0,13) (4,13)
scanned 19141759 optimum 4 7
```
To find the simultaneous 4a/7a witness, add `if(!at_most(S,0,4))continue;` before the two-loss test; the same enumeration output then improves to 7 at (0,4),(0,9),(0,13),(4,15). Independent all-pairs shortest-path replay checked the displayed witness values and the six-link design.

[Lerman–Shi](https://arxiv.org/abs/1912.11347) treat robust group synchronization with arbitrary signed corruption and deterministic recovery guarantees. Our scope is the hybrid unsigned/signed model and exact weighted diameter when comparing two worlds, not priority over robust synchronization or coding distance. A related observational caution arises in networking: the [CAIDA SIGCOMM measurement study](https://www.caida.org/catalog/papers/2025_lessons_learned_from_operating_network/lessons_learned_from_operating_network.pdf) documents that capture overload can change the apparent traffic mix. This is a motivation to distinguish flagged losses from misleading observations, not a validation of our phase theorem for packet capture or evidence of a specific vendor issue.

```cpp
#include <array>
#include <cstdint>
#include <iostream>
#include <utility>
#include <vector>
using namespace std;
using U=uint32_t;
constexpr int n=20;
constexpr U all=(1u<<n)-1;
vector<pair<int,int>> E;
U ring(U s) { return ((s<<1)&all)|(s>>(n-1))|(s>>1)|((s&1)<<(n-1)); }
bool at_most(const array<int,4>& S,int skip,int bound) {
  U c[n];
  for(int i=0;i<n;++i)c[i]=1u<<i;
  for(int i=0;i<4;++i) if((skip&(1<<i))==0) {
    auto [a,b]=E[S[i]];
    U x=c[a], y=c[b], merged=x|y;
    if(x==y)continue;
    for(U s=merged;s;s&=s-1)c[__builtin_ctz(s)]=merged;
  }
  for(int i=0;i<n;++i) {
    if((c[i]&((1u<<i)-1))!=0)continue;
    U reached=c[i];
    for(int t=0;t<bound && reached!=all;++t) {
      U next=ring(reached)&~reached;
      for(;next;next&=next-1) reached|=c[__builtin_ctz(next)];
    }
    if(reached!=all)return false;
  }
  return true;
}
bool robust(const array<int,4>& S,int D) {
  for(int i=0;i<4;++i)for(int j=i+1;j<4;++j) if(!at_most(S,(1<<i)|(1<<j),D))return false;
  return true;
}
int main() {
  for(int i=0;i<n;++i)for(int j=i+1;j<n;++j)E.emplace_back(i,j);
  constexpr int m=n*(n-1)/2;
  array<int,4> star={3,7,11,15};
  int best=4, worst=10;
  if(!at_most(star,0,best)||!robust(star,worst))return 1;
  uint64_t tried=0;
  auto show=[](const char* label,int d,array<int,4> S) {
    cout<<label<<" "<<d;
    for(int e:S)cout<<" ("<<E[e].first<<","<<E[e].second<<")";
    cout<<endl;
  };
  for(int i=0;i<m;++i)for(int j=i;j<m;++j)for(int k=j;k<m;++k)for(int l=k;l<m;++l) {
    // By a rotation any design has a chord incident with vertex 0. Because
    // pairs are lexicographic, it is then the first chord.
    if(E[i].first!=0) continue;
    ++tried;
    array<int,4> S={i,j,k,l};
    while(best>0&&at_most(S,0,best-1))show("no loss",--best,S);
    while(worst>0&&robust(S,worst-1))show("two losses",--worst,S);
  }
  cout<<"scanned "<<tried<<" optimum "<<best<<" "<<worst<<endl;
}
```
