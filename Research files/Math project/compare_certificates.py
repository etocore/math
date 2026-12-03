from itertools import combinations
import random,json
from context_benchmark import cert,partition
# exact two-forest union independence by Nash-Williams arboricity inequalities
# small graphs only; enumerate all vertex subsets

def union(n,edges):
 masks=[(s,2*(s.bit_count()-1)) for s in range(1,1<<n)]
 counts=[0]*len(masks);out=[]
 for e in sorted(edges):
  _,a,b=e; bits=(1<<a)|(1<<b)
  ix=[i for i,(s,c) in enumerate(masks) if s&bits==bits]
  if any(counts[i]>=masks[i][1] for i in ix):continue
  out.append(e)
  for i in ix:counts[i]+=1
 return out
rng=random.Random(2026); cases=0; larger=0;diff=0;maxclassic=0;maxunion=0; example=None;queries=0
for n in range(3,8):
 pairs=list(combinations(range(n),2))
 for _ in range(250):
  rng.shuffle(pairs); edges=[(i,*p) for i,p in enumerate(pairs[:rng.randint(1,len(pairs))])]
  a=cert(n,edges);b=union(n,edges); cases+=1; larger+=len(b)>len(a);diff+=a!=b
  if len(b)>len(a) and example is None:example=dict(n=n,edges=edges,classic=a,union=b)
  for drop in [None]+edges:
   for t in range(len(edges)):
    assert partition(n,edges,t,drop)==partition(n,a,t,drop)==partition(n,b,t,drop);queries+=1
  for drop in edges:
   remaining=[e for e in edges if e!=drop]
   maxclassic=max(maxclassic,len(set(a)^set(cert(n,remaining))))
   maxunion=max(maxunion,len(set(b)^set(union(n,remaining))))
print(json.dumps(dict(cases=cases,larger=larger,different=diff,queries=queries,classic_max_edits=maxclassic,union_max_edits=maxunion,example=example),indent=2))
