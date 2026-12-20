"""Observation 3: three-ion collective vs pairwise negativity under cutoff convergence.
Independent dense ED with real-symmetric gauge (local Fock phases i^n leave all
entropies and negativities unchanged). Usage: python obs3.py nc [nc ...]"""
import json, sys, time, numpy as np
from itertools import combinations
from scipy.linalg import eigh
from indep import disp, thermal, params

def run(nc, periods=(2.95,3.00,6.50), conv='branch', pcut=1e-10):
    P=params(3,conv); q=nc+1; N=3; d=q**N; dim=2*d
    ph=1j**np.arange(q)
    D=np.ones((1,1))
    E=np.zeros(1)
    for w,e in zip(P['omega'],P['eta']):
        Dj=(ph[:,None]*disp(nc,1j*e)*ph.conj()[None,:])
        assert abs(Dj.imag).max()<1e-12
        D=np.kron(D,Dj.real); E=(E[:,None]+w*np.arange(q)[None,:]).ravel()
    H=np.zeros((dim,dim)); H[:d,:d]=np.diag(E); H[d:,d:]=np.diag(E)
    H[:d,d:]=P['Om']/2*D; H[d:,:d]=P['Om']/2*D.T; del D
    t0=time.time(); ev,V=eigh(H,overwrite_a=True,check_finite=False); del H
    t_eig=time.time()-t0
    p=np.ones(1)
    for nb in P['nbar']: p=np.kron(p,thermal(nb,nc))
    retained=np.prod([1-(nb/(1+nb))**q for nb in P['nbar']])
    idx=np.nonzero(p>pcut)[0]
    C=(V[idx,:].T*np.sqrt(p[idx])[None,:])     # eigenbasis amplitudes of sqrt(p)|up,n>
    res=dict(nc=nc,dim=dim,retained=float(retained),kept_weight=float(p[idx].sum()),t_eig=t_eig,frames=[])
    dims=(2,q,q,q)
    def S(r):
        v=np.linalg.eigvalsh(r); v=v[v>1e-15]; return float(-(v*np.log2(v)).sum())
    def LN(r,da,db):
        v=np.linalg.eigvalsh(r.reshape(da,db,da,db).transpose(2,1,0,3).reshape(da*db,da*db)); return float(np.log2(np.abs(v).sum()))
    for per in periods:
        t=per/P['Om']
        St=V@(np.exp(-2j*np.pi*ev*t)[:,None]*C)
        T=St.reshape(2,q,q,q,-1)
        fr=dict(periods=per)
        fr['z']=float(2*(abs(St[:d])**2).sum()-1)
        # pair reduced states directly from the ensemble (never forming the full rho for pairs)
        letters='abcd'
        red={}
        for keep in [(0,),(1,),(2,),(3,)]+list(combinations(range(4),2)):
            a=''.join(letters[i] for i in range(4))
            b=''.join(letters[i] if i not in keep else letters[i].upper() for i in range(4))
            o=''.join(letters[i] for i in keep)+''.join(letters[i].upper() for i in keep)
            R=np.einsum(a+'k,'+b+'k->'+o,T,T.conj())
            m=int(np.prod([dims[i] for i in keep])); red[keep]=R.reshape(m,m)
        Ss={k:S(v) for k,v in red.items() if len(k)==1}
        fr['MI']={f'{a}{b}':Ss[(a,)]+Ss[(b,)]-S(red[(a,b)]) for a,b in combinations(range(4),2)}
        fr['LN']={f'{a}{b}':LN(red[(a,b)],dims[a],dims[b]) for a,b in combinations(range(4),2)}
        rho=St@St.conj().T
        t1=time.time()
        fr['LN_spin_all']=LN(rho,2,d)
        renv=np.einsum('iakib->ab'.replace('k',''),rho.reshape(2,d,2,d)) if False else rho.reshape(2,d,2,d).trace(axis1=0,axis2=2)
        fr['S_spin']=Ss[(0,)]; fr['S_env']=S(renv); fr['S_full']=S(rho)
        fr['I_spin_all']=fr['S_spin']+fr['S_env']-fr['S_full']
        # 3-mode-pairs and spin-with-two-modes negativities to localise the collective entanglement
        for keep in [(0,1,2),(0,1,3),(0,2,3)]:
            a='abcd'; b=''.join(c if i in keep else c.upper() for i,c in enumerate('abcd')).replace('A','a')
        del rho
        fr['t_ln']=time.time()-t1
        res['frames'].append(fr)
        print(json.dumps(dict(nc=nc,per=per,z=round(fr['z'],6),LN=fr['LN'],LNall=fr['LN_spin_all'],MI={k:round(v,5) for k,v in fr['MI'].items()}),default=float),flush=True)
    return res

if __name__=='__main__':
    allres=[]
    for nc in map(int,sys.argv[1:]):
        t0=time.time(); r=run(nc); r['t_total']=time.time()-t0; allres.append(r)
        print('nc',nc,'dim',r['dim'],'eig',round(r['t_eig'],1),'s total',round(r['t_total'],1),'s retained',round(r['retained'],5),flush=True)
        json.dump(allres,open(f'obs3_{"_".join(sys.argv[1:])}.json','w'),indent=1)
