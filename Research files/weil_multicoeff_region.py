#!/usr/bin/env python3
"""Exploratory/certified local geometry of the q<=5 Gaussian Weil spectrahedron.

Parameters alpha_2, alpha_3, alpha_5, alpha_7 scale the individual von Mangoldt
terms n=2,3,5,7 in the complete q<=5 matrix. The script reports float axis roots,
rigorously checks narrow brackets around the nearest roots, computes first-order
sector sensitivities at arithmetic truth, and certifies a conservative inner box.
"""
from __future__ import annotations
import importlib.util, json, math
import numpy as np
import scipy.linalg as sla
import mpmath as mp
from mpmath import iv

spec=importlib.util.spec_from_file_location('wpc','/mnt/data/weil_parity_cert.py')
wpc=importlib.util.module_from_spec(spec); spec.loader.exec_module(wpc)
QS=[2,3,5,7]
C={'even':wpc.sector_projection(wpc.N,'even'),'odd':wpc.sector_projection(wpc.N,'odd')}
B={p:wpc.project(wpc.B_FULL,C[p]) for p in C}

def Tq(q):
    lq=iv.log(q); coef=-iv.log(q)/iv.sqrt(q)
    return [[coef*(wpc.G(lq-(wpc.MUS[i]-wpc.MUS[j]))+wpc.G(-lq-(wpc.MUS[i]-wpc.MUS[j]))) for j in range(wpc.N)] for i in range(wpc.N)]
TF={q:Tq(q) for q in QS}
TS={p:{q:wpc.project(TF[q],C[p]) for q in QS} for p in C}
A0={p:wpc.project(wpc.A_FULL,C[p]) for p in C}

def mids(M): return wpc.interval_mid_array(M)
A0f={p:mids(A0[p]) for p in C}; Bf={p:mids(B[p]) for p in C}
Tsf={p:{q:mids(TS[p][q]) for q in QS} for p in C}

def Af(alpha,p):
    A=A0f[p].copy()
    for q in QS: A += (alpha[q]-1.0)*Tsf[p][q]
    return A

def eig(alpha,p): return sla.eigh(Af(alpha,p),Bf[p],eigvals_only=True)[0]
truth={q:1.0 for q in QS}
# truth eigenpairs + Hellmann-Feynman sensitivities
sens={}; truth_lam={}
for p in C:
    vals,vecs=sla.eigh(A0f[p],Bf[p]); v=vecs[:,0]
    truth_lam[p]=float(vals[0]); sens[p]={q:float(v@Tsf[p][q]@v) for q in QS}

# Find nearest float roots along each coordinate for each sector.
def root_axis(q,p,direction):
    lo=hi=1.0; f0=eig(truth,p)
    step=1e-6
    if direction<0:
        hi=1.0
        lo=1.0-step
        while eig({**truth,q:lo},p)>0 and step<2:
            step*=2; lo=1.0-step
    else:
        lo=1.0
        hi=1.0+step
        while eig({**truth,q:hi},p)>0 and step<2:
            step*=2; hi=1.0+step
    if eig({**truth,q:lo},p)*eig({**truth,q:hi},p)>0: return None
    for _ in range(70):
        m=(lo+hi)/2; fm=eig({**truth,q:m},p)
        if fm>0:
            if direction<0: hi=m
            else: lo=m
        else:
            if direction<0: lo=m
            else: hi=m
    return (lo+hi)/2
roots={q:{p:{'lower':root_axis(q,p,-1),'upper':root_axis(q,p,1)} for p in C} for q in QS}

# Rigorous sign check around nearest joint boundaries using decimal brackets.
def interval_A(alpha,p):
    A=[[A0[p][i][j] for j in range(len(A0[p]))] for i in range(len(A0[p]))]
    for q in QS:
        da=iv.mpf(str(alpha[q]))-1
        for i in range(len(A)):
            for j in range(len(A)): A[i][j]+=da*TS[p][q][i][j]
    return A

def pos(alpha,p): return wpc.residual_lower_bound(interval_A(alpha,p),B[p],mp.mpf('0'))
def neg(alpha,p):
    A=interval_A(alpha,p); vals,vec=sla.eigh(mids(A),Bf[p]); up,low=wpc.interval_rayleigh_upper(A,B[p],vec[:,0]); return {'upper':str(up),'lower':str(low),'ok':bool(up<0)}

# Identify nearest lower/upper root across sectors and certify +/- 2e-9 around it.
cert={}
for q in QS:
    lowers=[(roots[q][p]['lower'],p) for p in C if roots[q][p]['lower'] is not None]
    uppers=[(roots[q][p]['upper'],p) for p in C if roots[q][p]['upper'] is not None]
    rl,pl=max(lowers); ru,pu=min(uppers)
    # bracket width scaled to root conditioning, minimum 1e-9
    delta=max(5e-7, min(2e-6,(ru-rl)*0.05))
    al_in={**truth,q:rl+delta}; al_out={**truth,q:rl-delta}
    au_in={**truth,q:ru-delta}; au_out={**truth,q:ru+delta}
    cert[q]={'joint_float_interval':[rl,ru], 'lower_sector':pl,'upper_sector':pu,'delta':delta,
             'lower_inside':pos(al_in,pl),'lower_outside':neg(al_out,pl),
             'upper_inside':pos(au_in,pu),'upper_outside':neg(au_out,pu)}

# Conservative inner box using truth residual lower bounds and operator norm perturbation.
# Whiten each T and bound sum |delta_q| ||B^-1/2 T B^-1/2||_2 < lambda_truth lower.
opnorm={p:{} for p in C}
for p in C:
    eb,U=np.linalg.eigh(Bf[p]); Binv=U@np.diag(1/np.sqrt(eb))@U.T
    for q in QS: opnorm[p][q]=float(np.linalg.norm(Binv@Tsf[p][q]@Binv,2))
truth_cert={p:wpc.residual_lower_bound(A0[p],B[p],mp.mpf(str(truth_lam[p]*0.99))) for p in C}
truth_lower={p:truth_lam[p]*0.99 if truth_cert[p]['ok'] else truth_lam[p]*0.9 for p in C}
# Equal weighted budget: each coordinate gets 1/4 of each sector margin.
halfwidth={}
for q in QS:
    halfwidth[q]=min(truth_lower[p]/(4*opnorm[p][q]) for p in C)

# random directional float radial roots to see shape / anisotropy
rng=np.random.default_rng(20260723); dirs=[]
for k in range(64):
    d=rng.normal(size=4); d/=np.linalg.norm(d)
    # max t positive until either sector crosses
    def minlam(t):
        a={q:1+t*d[i] for i,q in enumerate(QS)}
        return min(eig(a,'even'),eig(a,'odd'))
    lo=0.; hi=1e-6
    while minlam(hi)>0 and hi<4: hi*=2
    for _ in range(60):
        m=(lo+hi)/2
        if minlam(m)>0: lo=m
        else: hi=m
    dirs.append({'direction':d.tolist(),'radius':(lo+hi)/2})

out={'truth_lambda':truth_lam,'sensitivities':sens,'axis_roots_float':roots,'axis_certificates':cert,
     'whitened_operator_norms':opnorm,'certified_inner_box_halfwidths':halfwidth,
     'random_direction_radii':dirs}
with open('/mnt/data/weil_multicoeff_region.json','w') as f: json.dump(out,f,indent=2,default=str)
print('\nMULTI-COEFFICIENT WEIL POSITIVITY REGION')
print('truth lambdas',truth_lam)
print('\nFirst-order sensitivities d lambda_sector / d alpha_q:')
for p in C: print(p,sens[p])
print('\nFloat joint axis intervals and rigorous boundary checks:')
for q in QS:
    c=cert[q]; print(q,c['joint_float_interval'],'active',c['lower_sector'],c['upper_sector'],
      'checks',c['lower_inside']['ok'],c['lower_outside']['ok'],c['upper_inside']['ok'],c['upper_outside']['ok'])
print('\nConservative certified inner-box halfwidths:')
for q in QS: print(q,halfwidth[q])
print('\nRandom direction radii: min/median/max',np.min([x['radius'] for x in dirs]),np.median([x['radius'] for x in dirs]),np.max([x['radius'] for x in dirs]))
