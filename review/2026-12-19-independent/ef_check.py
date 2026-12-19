"""Check the formation-bound logic against Wootters' exact two-qubit E_F, and recompute the two-ion bounds."""
import numpy as np, sys
from indep import *
rng=np.random.default_rng(7)
def h2(x):
    x=np.clip(x,1e-300,1); y=np.clip(1-x,1e-300,1); return float(-(x*np.log2(x)+y*np.log2(y))) if 0<x<1 else 0.0
def S(r):
    v=np.linalg.eigvalsh(r); v=v[v>1e-15]; return float(-(v*np.log2(v)).sum())
def lower(r,da,db):
    pt=r.reshape(da,db,da,db).transpose(2,1,0,3).reshape(da*db,da*db)
    x=min(1,np.abs(np.linalg.eigvalsh(pt)).sum()-1)
    R=r.reshape(da,db,da,db)
    SA=S(np.einsum('iaja->ij',R)); SB=S(np.einsum('iaib->ab',R)); SAB=S(r)
    return max(h2((1-np.sqrt(1-x*x))/2), SA-SAB, SB-SAB, 0.0)
def wootters(r):
    sy=np.array([[0,-1j],[1j,0]]); Y=np.kron(sy,sy)
    R=r@Y@r.conj()@Y
    l=np.sqrt(np.abs(np.sort(np.linalg.eigvals(R).real)[::-1]))
    C=max(0,l[0]-l[1]-l[2]-l[3]); return h2((1+np.sqrt(1-C*C))/2)
def upper_eig(r,da,db):
    v,w=np.linalg.eigh(r); tot=0
    for p,psi in zip(v,w.T):
        if p>1e-14:
            M=psi.reshape(da,db); tot+=p*S(M@M.conj().T)
    R=r.reshape(da,db,da,db)
    return min(tot,S(np.einsum('iaja->ij',R)),S(np.einsum('iaib->ab',R)))
viol=0; gaps=[]
for k in range(3000):
    rank=rng.integers(1,5); rank=rank
    G=rng.normal(size=(4,rank))+1j*rng.normal(size=(4,rank)); r=G@G.conj().T; r/=np.trace(r)
    lo,ef,hi=lower(r,2,2),wootters(r),upper_eig(r,2,2)
    if lo>ef+1e-6 or ef>hi+1e-6: viol+=1
    gaps.append((lo,ef,hi))
g=np.array(gaps)
print('two-qubit random states: violations',viol,'of',len(g),'; mean lower/EF/upper',g.mean(0).round(4),'; frac lower==EF within 1e-6',np.mean(abs(g[:,0]-g[:,1])<1e-6).round(3))
# 2-ion bounds recomputed independently
P=params(2,'branch'); m=Model(P['omega'],P['eta'],P['nbar'],P['Om'],0,nc=20)
for per in (2.95,3.00):
    r,St=m.rho(per/P['Om']); d=m.d
    print(per,'lower',round(lower(r,2,d),6),'upper(ensemble)',round(min(m.ef_upper(St),S(m.reduced(r,[0]))),6),
          'S_spin',round(S(m.reduced(r,[0])),6),'S_full',round(S(r),6),'S_env',round(S(m.reduced(r,[1,2])),6))
