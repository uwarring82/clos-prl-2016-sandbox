"""Observations 1 and 2 (two ions). Independent solver; no repository code."""
import json, numpy as np, time
from indep import *
from scipy.optimize import minimize
rng=np.random.default_rng(20261219)
P=params(2,'branch'); fitx=np.load('fitN2.npy')
Pfit=dict(omega=P['omega'],eta=P['eta']*fitx[0],nbar=[abs(fitx[1]),abs(fitx[2])],Om=P['Om'])
tfac=fitx[3]
out={}

def S(r):
    v=np.linalg.eigvalsh(r); v=v[v>1e-15]; return float(-(v*np.log2(v)).sum())

def discord_B_given_A(rab, db):
    """One-way discord with projective measurement on the qubit A (Ollivier-Zurek)."""
    R=rab.reshape(2,db,2,db)
    rB=np.einsum('iaib->ab',R); I=S(np.einsum('iaja->ij',R))+S(rB)-S(rab)
    def cond(x):
        th,ph=x; n=np.array([np.sin(th)*np.cos(ph),np.sin(th)*np.sin(ph),np.cos(th)])
        sx=np.array([[0,1],[1,0]]);sy=np.array([[0,-1j],[1j,0]]);sz=np.diag([1,-1])
        tot=0
        for s in (1,-1):
            Pi=(np.eye(2)+s*(n[0]*sx+n[1]*sy+n[2]*sz))/2
            rb=np.einsum('ji,iajb->ab',Pi,R); p=np.trace(rb).real
            if p>1e-14: tot+=p*S(rb/p)
        return tot
    best=min((cond((th,ph)),th,ph) for th in np.linspace(0,np.pi,13) for ph in np.linspace(0,2*np.pi,13))
    r=minimize(cond,[best[1],best[2]],method='Nelder-Mead',options=dict(xatol=1e-6,fatol=1e-10))
    J=S(rB)-min(r.fun,best[0])
    return I-J, I

def dephased_MI(rab, db):
    """MI of the sz x Fock-number outcome distribution (classical readout)."""
    p=np.real(np.diag(rab)).reshape(2,db); p=np.clip(p,0,None)
    pa=p.sum(1); pb=p.sum(0)
    m=p>1e-15
    return float((p[m]*np.log2(p[m]/np.outer(pa,pb)[m])).sum())

def snapshot(Pp, t, nc=16, label=''):
    m=Model(Pp['omega'],Pp['eta'],Pp['nbar'],Pp['Om'],0,nc=nc)
    r,_=m.rho(t); res={}
    for j in (1,2):
        rab=m.reduced(r,[0,j])
        dis,I=discord_B_given_A(rab,nc+1)
        res[f'mode{j}']=dict(MI=I,LN=m.logneg(rab,2,nc+1),discord_mode_given_spin=dis,
                             dephasedMI=dephased_MI(rab,nc+1))
    return res

T=lambda per,Om: per/Om
print('== Obs 1: MI vs LN at 2.95 / 3.00 periods ==',flush=True)
for lab,Pp,fac in (('nominal',P,1.0),('fit-to-Fig2a',Pfit,tfac)):
    for per in (2.95,3.00):
        r=snapshot(Pp,T(per,P['Om'])*fac,label=lab)
        out[f'obs1_{lab}_{per}']=r
        print(lab,per,{k:{q:round(v,4) for q,v in d.items()} for k,d in r.items()},flush=True)
print('== nbar variants at 3.00 periods ==')
for nb in ([0.3,1.0],[1.0,0.3],[0.65,0.65],[0.0,0.0],[0.3,0.3],[1.0,1.0]):
    Pp=dict(P,nbar=nb); r=snapshot(Pp,T(3.0,P['Om']),nc=16)
    out[f'nbar_{nb}']=r
    print(nb,{k:(round(d['MI'],4),round(d['LN'],4),round(d['discord_mode_given_spin'],4)) for k,d in r.items()},flush=True)
json.dump(out,open('obs1.json','w'),indent=1,default=float)
