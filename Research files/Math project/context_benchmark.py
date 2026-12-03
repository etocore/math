import random,time,json
from itertools import combinations
class DSU:
 def __init__(self,n): self.p=list(range(n))
 def root(self,a):
  while self.p[a]!=a: self.p[a]=self.p[self.p[a]]; a=self.p[a]
  return a
 def add(self,a,b):
  a,b=self.root(a),self.root(b)
  if a==b:return False
  self.p[a]=b;return True

def cert(n,edges):
 # classical successive ordered spanning forests, not matroid union
 f,g=DSU(n),DSU(n);return [e for e in sorted(edges) if f.add(*e[1:]) or g.add(*e[1:])]
def partition(n,edges,t,drop):
 d=DSU(n)
 for e in edges:
  if e[0]<=t and e!=drop:d.add(*e[1:])
 m={};return tuple(m.setdefault(d.root(i),i) for i in range(n))
def run(n,m):
 r=random.Random(42);pairs=set()
 while len(pairs)<m:
  a,b=sorted(r.sample(range(n),2));pairs.add((a,b))
 edges=sorted((i,a,b) for i,(a,b) in enumerate(sorted(pairs)));r.shuffle(edges)
 # assign random order independent of endpoint
 edges=[(i,a,b) for i,(_,a,b) in enumerate(edges)]
 t=time.perf_counter();h=cert(n,edges);build=time.perf_counter()-t
 shards=[edges[i::4] for i in range(4)];local=[cert(n,s) for s in shards]; merged=cert(n,[e for s in local for e in s]);assert merged==h
 queries=[(r.randrange(m),r.choice(edges)) for _ in range(100)]
 t=time.perf_counter();ref=[partition(n,edges,x,y) for x,y in queries];full=time.perf_counter()-t
 t=time.perf_counter();out=[partition(n,h,x,y) for x,y in queries];small=time.perf_counter()-t;assert ref==out
 return dict(n=n,m=m,retained=len(h),shard_records=sum(map(len,local)),build_s=build,full_query_s=full,certificate_query_s=small,queries=len(queries))
if __name__=='__main__':
 for n,m in [(1000,1500),(1000,10000),(1000,100000)]:print(json.dumps(run(n,m)))
