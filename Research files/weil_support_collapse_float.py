#!/usr/bin/env python3
from __future__ import annotations
from fractions import Fraction
import json, math, numpy as np, scipy.linalg as sla
from scipy.integrate import quad
from scipy.special import digamma
PPS=[(2,2),(3,3),(4,2),(5,5),(7,7),(8,2),(9,3),(11,11),(13,13)]
Q=[q for q,p in PPS]
labels=[(-1,q) for q in reversed(Q)]+[(1,q) for q in Q]
mus=np.array([s*np.log(q)/2 for s,q in labels],float);N=len(labels);sg=.1
# primes and prime powers <=600
def primes(n):
 out=[]
 for x in range(2,n+1):
  if all(x%d for d in range(2,int(x**.5)+1)):out.append(x)
 return out
PPL=[]
for p in primes(600):
 k=1
 while p**k<=600:PPL.append((p**k,p));k+=1

def lag_key(a,b):
 s,qi=a;t,qj=b;x=Fraction(qi,1) if s==1 else Fraction(1,qi);y=Fraction(qj,1) if t==1 else Fraction(1,qj);r=x/y
 return 1/r if r<1 else r
lags={}
def integ(D):
 f=lambda r: np.exp(-sg*sg*r*r)*np.cos(r*D)*(np.real(digamma(.25+.5j*r))-np.log(np.pi))
 return quad(f,0,100,epsabs=2e-12,epsrel=2e-12,limit=500)[0]
for a in labels:
 for b in labels:
  k=lag_key(a,b)
  if k not in lags:lags[k]=integ(.5*np.log(k.numerator/k.denominator))
d=mus[:,None]-mus[None,:];G=lambda x:sg*np.sqrt(np.pi)*np.exp(-(x*x)/(4*sg*sg));B=G(d)
C0=sg*np.sqrt(2*np.pi)*np.exp(sg*sg/8);ppv=C0*np.exp(-mus/2);pmv=C0*np.exp(mus/2)
A=ppv[:,None]*pmv[None,:]+pmv[:,None]*ppv[None,:]
for q,p in PPL:
 l=np.log(q);A-=np.log(p)/np.sqrt(q)*(G(l-d)+G(-l-d))
for i,a in enumerate(labels):
 for j,b in enumerate(labels):A[i,j]+=2*sg*sg*lags[lag_key(a,b)]
TF={}
for q,p in PPS:
 l=np.log(q);TF[q]=-np.log(p)/np.sqrt(q)*(G(l-d)+G(-l-d))
def project(M,par):
 m=M.shape[0];h=m//2;C=np.zeros((m,h));s=1 if par=='even' else -1
 for j in range(h):C[j,j]=1;C[m-1-j,j]=s
 return C.T@M@C
def section(qmax):
 idx=np.array([i for i,(_,q) in enumerate(labels) if q<=qmax]);active=[q for q in Q if q<=qmax];out={}
 for par in ('even','odd'):
  As=project(A[np.ix_(idx,idx)],par);Bs=project(B[np.ix_(idx,idx)],par);vals,vecs=sla.eigh(As,Bs);v=vecs[:,0];Ts={};sens=[]
  for q in active:
   tq=project(TF[q][np.ix_(idx,idx)],par);Ts[q]=tq;sens.append(float(v@tq@v))
  out[par]={'A':As,'B':Bs,'T':Ts,'lambda':float(vals[0]),'sens':sens}
 return active,out
def minlam(sec,active,delta):
 vals=[]
 for x in sec.values():
  M=x['A'].copy()
  for i,q in enumerate(active):M+=delta[i]*x['T'][q]
  vals.append(float(sla.eigh(M,x['B'],eigvals_only=True)[0]))
 return min(vals)
def radial(sec,active,d):
 ans=[]
 for s in (1,-1):
  dd=s*d;lo=0.;hi=1e-8
  while minlam(sec,active,hi*dd)>0 and hi<4:hi*=2
  if hi>=4 and minlam(sec,active,hi*dd)>0:ans.append(None);continue
  for _ in range(60):
   m=(lo+hi)/2
   if minlam(sec,active,m*dd)>0:lo=m
   else:hi=m
  ans.append((lo+hi)/2)
 return ans
R={}
for qmax in Q:
 active,sec=section(qmax);S=np.array([sec['even']['sens'],sec['odd']['sens']]);U,sv,Vt=np.linalg.svd(S,full_matrices=True)
 dirs={'stiff':Vt[0]/np.linalg.norm(Vt[0])}
 if len(active)>=2:dirs['soft_row']=Vt[1]/np.linalg.norm(Vt[1])
 if len(active)>2:dirs['null']=Vt[2]/np.linalg.norm(Vt[2])
 R[str(qmax)]={'active':active,'lambdas':{p:sec[p]['lambda'] for p in sec},'sensitivity_rows':S.tolist(),'singular_values':sv.tolist(),'condition_ratio':float(sv[0]/sv[1]) if len(sv)>1 and sv[1]>0 else None,'directions':{k:v.tolist() for k,v in dirs.items()},'radii':{k:radial(sec,active,v) for k,v in dirs.items()}}
json.dump({'status':'exploratory float64, scipy quad; not certified','sections':R},open('/mnt/data/weil_support_collapse.json','w'),indent=2)
with open('/mnt/data/weil_support_collapse.txt','w') as f:
 f.write('EXPLORATORY SUPPORT-GROWTH / COEFFICIENT-CONE GEOMETRY\nfloat64 + scipy quad; not certified.\n\n')
 for k,v in R.items():f.write(f'qmax={k} active={v["active"]}\nlambdas={v["lambdas"]}\nsv={v["singular_values"]} ratio={v["condition_ratio"]}\nradii={v["radii"]}\ndirections={v["directions"]}\n\n')
print(json.dumps({k:{'active':v['active'],'lambdas':v['lambdas'],'sv':v['singular_values'],'ratio':v['condition_ratio'],'radii':v['radii']} for k,v in R.items()},indent=2))
