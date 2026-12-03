# Optimal four exact direction readings on a 20-peak ring

Under the [small-angle graph-diameter model](2026-11-25-phase-diameter-shortcuts.md), let all 20 adjacent magnitude edges have the same upper bound a with 10a<π/2. Each of four additional signed readings is exact, can connect any two vertices, and may be independently erased. We allow repeated endpoint pairs as distinct measurements. The minimum possible worst-case phase ambiguity is **4a without a loss** and **4a after any one signed reading is lost**. These optima are attained simultaneously.

## Design
Name the equally spaced anchors 0, 5, 10, and 15. Measure the four signed differences around any cycle on the anchors, e.g. (0,5), (0,10), (5,15), (10,15). Removing any one leaves those same anchors connected. Their zero-length edges therefore contract the same four anchors with or without a deletion. The remaining adjacent edges form a bouquet of four cycles, each five edges long. On each, the greatest vertex-to-hub distance is 2a. The largest distance between different cycles is exactly 4a, while within one it is 2a. For comparison, the earlier four-chord star also achieves 4a without a loss but degrades to 6a under one loss. Merely spreading the anchors is not enough; connecting them redundantly is what buys the guarantee.

This construction extends as an upper bound: use k equally spaced anchors and put a signed cycle through them for one-failure tolerance (k readings). For unequal spacing or odd lengths, use the actual discrete distances; do not substitute continuous diameter. More generally any signed graph on the anchor set that stays connected under r deletions keeps the same exact zero-length quotient for all r losses. This is a sufficient design principle, not a characterization of robust optima.

## Lower bound: exhaustive finite certificate
Take a as the unit. We enumerate every multiset of four unordered pairs of distinct labeled vertices, up to covering rotations. Every nonempty design can be rotated so that a chord has endpoint zero; after lexicographic sorting the first chord has endpoint zero. The program covers all such multisets (not quotienting out duplicates from different rotations). Exactly 19,141,759 designs are covered, equal to binom(193,4)−binom(174,4). Allowing fewer than four cannot give better ambiguity, since they can be padded with readings without worsening even the one-loss guarantee.

The test explicitly contracts the zero-length chord components as bitmasks. A BFS starts from all labels in a quotient vertex; at each unit step it adds a ring neighbor and that neighbor's entire zero-length component. For diameter ≤D every start component must reach the full ring after at most D such rounds. The tests find no instance with diameter ≤3, even with no loss; the one-loss optimum is therefore also ≥4. One-loss enumeration independently finds the witness cycle above. The replay is exact integer arithmetic and does not search phase configurations.

```text
one loss 5 (0,3) (0,8) (3,13) (8,13)
one loss 4 (0,5) (0,10) (5,15) (10,15)
scanned 19141759 optimum 4 4
```

[Demaine and Zadimoghaddam](https://erikdemaine.org/papers/Shortcuts_SWAT2010/paper.pdf) study network diameter with shortcuts, and [Bae et al.](https://doi.org/10.4230/LIPIcs.ISAAC.2017.9) study geometric circle shortcuts and discuss established work on the discrete cycle. Here the placement instance comes from the preceding phase theorem, chords have zero error length rather than physical traversal length, and the guarantee includes adversarial loss of a measurement. The finite optimum is not a claim of a general cycle augmentation theorem or worldwide novelty.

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
  for(int i=0;i<4;++i) if(i!=skip) {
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
  for(int i=0;i<4;++i) if(!at_most(S,i,D))return false;
  return true;
}
int main() {
  for(int i=0;i<n;++i)for(int j=i+1;j<n;++j)E.emplace_back(i,j);
  constexpr int m=n*(n-1)/2;
  array<int,4> star={3,7,11,15};
  int best=4, worst=6;
  if(!at_most(star,-1,best)||!robust(star,worst))return 1;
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
    while(best>0&&at_most(S,-1,best-1))show("no loss",--best,S);
    while(worst>0&&robust(S,worst-1))show("one loss",--worst,S);
  }
  cout<<"scanned "<<tried<<" optimum "<<best<<" "<<worst<<endl;
}
```
