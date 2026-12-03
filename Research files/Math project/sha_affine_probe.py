import hashlib, struct, time
K=[0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174]
IV=[0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19]
class Circuit:
 def __init__(self): self.gates=[]; self.cache={}
 def AND(self,a,b):
  if a==0 or b==0:return 0
  if a==1:return b
  if b==1:return a
  if a==b:return a
  if a==b^1:return 0
  key=tuple(sorted((a,b)))
  if key not in self.cache:
   self.cache[key]=1<<(9+len(self.gates));self.gates.append(key)
  return self.cache[key]
 def add(self,a,b):
  out=[];c=0
  for x,y in zip(a,b):
   p=x^y;out.append(p^c);c=self.AND(x,y)^self.AND(p,c)
  return out
 def sums(self,*xs):
  a=xs[0]
  for b in xs[1:]:a=self.add(a,b)
  return a
 def eval(self,words,nonce):
  v=1|(nonce<<1)
  for i,(a,b) in enumerate(self.gates):
   if (a&v).bit_count()%2 and (b&v).bit_count()%2:v|=1<<(9+i)
  return [sum(((x&v).bit_count()%2)<<i for i,x in enumerate(w)) for w in words]
def bits(x):return [(x>>i)&1 for i in range(32)]
def rot(x,n):return x[n:]+x[:n]
def xor(*xs):return [__import__('functools').reduce(int.__xor__,t) for t in zip(*xs)]
def build(r):
 c=Circuit(); w=[bits(0)]*16;w[3]=[1<<(i+1) for i in range(8)]+[0]*24;w[4]=bits(0x80000000);w[15]=bits(640)
 a,b,d,e,f,g,h,j=map(bits,IV)
 for i in range(r):
  S=xor(rot(f,6),rot(f,11),rot(f,25));ch=[z^c.AND(x,y^z) for x,y,z in zip(f,g,h)]
  t=c.sums(j,S,ch,bits(K[i]),w[i]);S0=xor(rot(a,2),rot(a,13),rot(a,22));maj=[c.AND(x,y)^c.AND(x^y,z) for x,y,z in zip(a,b,d)];u=c.add(S0,maj)
  a,b,d,e,f,g,h,j=c.add(t,u),a,b,d,c.add(e,t),f,g,h
 return c,[a,b,d,e,f,g,h,j]
def direct(r,nonce):
 M=0xffffffff;R=lambda x,n:((x>>n)|(x<<(32-n)))&M
 w=[0]*16;w[3]=nonce;w[4]=0x80000000;w[15]=640
 a,b,c,d,e,f,g,h=IV
 for i in range(r):
  t=(h+(R(e,6)^R(e,11)^R(e,25))+((e&f)^((~e)&g))+K[i]+w[i])&M;u=((R(a,2)^R(a,13)^R(a,22))+((a&b)^(a&c)^(b&c)))&M
  a,b,c,d,e,f,g,h=(t+u)&M,a,b,c,(d+t)&M,e,f,g
 return [a,b,c,d,e,f,g,h]
if __name__=='__main__':
 for r in [4,5,6,8,12,16]:
  c,w=build(r);t=time.perf_counter();v=[direct(r,n) for n in range(256)];dt=time.perf_counter()-t;t=time.perf_counter();assert all(c.eval(w,n)==v[n] for n in range(256));ct=time.perf_counter()-t
  print(r,len(c.gates),round(dt*1000,2),round(ct*1000,2),sum(x[0]>>24==0 for x in v),flush=True)
