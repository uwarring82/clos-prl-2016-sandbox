"""Does the archived 4th-order displacement polynomial (found on repro/effective-dimension)
plus the archived optical constants reproduce the published Fig. 2(a) lines?"""
import json, numpy as np
from math import factorial
from scipy.linalg import eigh, expm
from indep import thermal, B_END, RATIOS
fig=json.load(open('explorer/figure.json'))
arch=np.loadtxt('numerics/params/ref/1ion_wz0_num_nc20.dat')
hbar=1.054571817e-34; amu=1.66053906660e-27
k=2*np.pi*np.sqrt(2)/279.63e-9
def eta_single(f_MHz, m=25): return k*np.sqrt(hbar/(2*m*amu*2*np.pi*f_MHz*1e6))
def flipblock(nc,eta,kind):
    q=nc+1; a=np.diag(np.sqrt(np.arange(1,q)),1); X=eta*(a-a.T)
    if kind=='p4': return sum(np.linalg.matrix_power(X,j)/factorial(j) for j in range(5))
    return expm(np.pad(eta*(np.diag(np.sqrt(np.arange(1,q+30)),1)-np.diag(np.sqrt(np.arange(1,q+30)),1).T),0))[:q,:q]
def trace(N,nc,kind,eta_scale=1.0,renorm=False,times=None,w1=None,Om=None,nbar=None):
    r=np.array(RATIOS[N]); b=np.array(B_END[N]); w=w1*r
    eta=eta_scale*eta_single(w1)*b/np.sqrt(r)
    q=nc+1; d=q**N
    F=np.ones((1,1)); E=np.zeros(1)
    for wj,ej in zip(w,eta):
        F=np.kron(F,flipblock(nc,ej,kind)); E=(E[:,None]+wj*np.arange(q)[None,:]).ravel()
    H=np.zeros((2*d,2*d)); H[:d,:d]=np.diag(E); H[d:,d:]=np.diag(E); H[:d,d:]=Om/2*F; H[d:,:d]=Om/2*F.T
    p=np.ones(1)
    for nb in nbar:
        qq=nb/(1+nb); pj=qq**np.arange(q)/sum(qq**np.arange(101)); 
        p=np.kron(p,pj/pj.sum() if renorm else pj)
    ev,V=eigh(H); Vu=V[:d]
    rho_e=(Vu.T*p)@Vu  # sum_n p_n <a|up n><up n|b>, real
    G=rho_e*(Vu.T@Vu).T
    z=[]
    for t in times:
        ph=np.exp(-2j*np.pi*ev*t); z.append(2*np.real(ph@G@ph.conj())/p.sum()-1 if renorm else 2*np.real(ph@G@ph.conj())-p.sum())
    return np.array(z), eta
cfg={1:dict(w1=0.724,Om=0.73,nbar=[0.8],nc=20),2:dict(w1=0.707,Om=0.95,nbar=[0.3,1.0],nc=20),3:dict(w1=0.707,Om=1.28,nbar=[0.6,1.1,0.9],nc=11)}
tn=np.linspace(0,13,261)
print('single-ion eta at 0.724 MHz from archived constants:',round(eta_single(0.724),4))
# N=1 against the archived 2015 trace itself
ta=arch[:,0]; za=arch[:,1]; m=ta<=13
for kind in ('exp','p4'):
    z,eta=trace(1,20,kind,times=ta[m]/0.73,**{k_:v for k_,v in cfg[1].items() if k_!='nc'})
    print('N=1',kind,'eta',np.round(eta,4),'rms vs archived 2015 trace',round(float(np.sqrt(np.mean((z-za[m])**2))),5))
res={}
for N in (1,2,3):
    c=cfg[N]; ref=np.array(fig[str(N)]); zr=np.interp(tn,ref[:,0],ref[:,1])
    for kind in ('exp','p4'):
        z,eta=trace(N,c['nc'],kind,times=tn/c['Om'],w1=c['w1'],Om=c['Om'],nbar=c['nbar'])
        rms=float(np.sqrt(np.mean((z-zr)**2))); res[f'{N}_{kind}']=rms
        print('N',N,kind,'eta',np.round(eta,4),'nc',c['nc'],'rms vs digitized Fig2a',round(rms,5),'max',round(float(abs(z-zr).max()),4),flush=True)
json.dump(res,open('p4test.json','w'),indent=1)
