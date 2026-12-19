"""Frame dependence: lab (internal x motional) versus polaron (spin-conditioned displacement) split."""
import json, numpy as np
from indep import *
P=params(2,'branch'); nc=20
m=Model(P['omega'],P['eta'],P['nbar'],P['Om'],0,nc=nc)
U=m.polaron_U(); d=m.d; q=nc+1
# check: flip block of U H U^dag is ~ Om/2 * identity on low Fock states
Hp=U@m.H@U.conj().T
low=np.array([i for i in range(d) if max(np.unravel_index(i,(q,q)))<=8])
blk=Hp[:d,d:][np.ix_(low,low)]
print('polaron flip block deviation from Om/2*I on n<=8:',np.abs(blk-P['Om']/2*np.eye(len(low))).max())
occ=np.array(np.unravel_index(np.arange(d),(q,q)))
mask=np.zeros((d,d),int)
for j in range(2): mask|=(occ[j][:,None]!=occ[j][None,:]).astype(int)<<j
out={}
for per in (2.95,3.00):
    t=per/P['Om']
    lab=m.diagnostics(t,'lab'); pol=m.diagnostics(t,'polaron')
    r,_=m.rho(t); rp=U@r@U.conj().T
    Jl=np.bincount(mask.ravel(),(4*np.pi*np.imag(m.H[:d,d:]*r[d:,:d].T)).ravel(),minlength=4)
    Jp=np.bincount(mask.ravel(),(4*np.pi*np.imag(Hp[:d,d:]*rp[d:,:d].T)).ravel(),minlength=4)
    row=dict(z_lab=lab['z'],z_pol=pol['z'],MI_lab=list(lab['mi'].values()),MI_pol=list(pol['mi'].values()),
             LN_lab=list(lab['ln'].values()),LN_pol=list(pol['ln'].values()),
             Itot_lab=lab['Itot'],Itot_pol=pol['Itot'],LNall_lab=lab['lnall'],LNall_pol=pol['lnall'],
             J_lab=Jl.tolist(),J_pol=Jp.tolist(),S_spin_lab=lab['S'][0],S_spin_pol=pol['S'][0])
    out[per]=row
    print(per,json.dumps({k:(np.round(v,4).tolist() if isinstance(v,list) else round(v,4)) for k,v in row.items()}))
json.dump(out,open('frame.json','w'),indent=1)
