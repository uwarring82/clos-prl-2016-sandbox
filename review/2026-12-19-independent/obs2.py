"""Observation 2: robustness of the spin-up current reversal between 2.95 and 3.00 periods (two ions)."""
import json, numpy as np, time
from indep import *
from scipy.optimize import brentq
rng=np.random.default_rng(20261219)
P=params(2,'branch'); fitx=np.load('fitN2.npy')
out={}
def cur(Pp,t,nc):
    m=Model(Pp['omega'],Pp['eta'],Pp['nbar'],Pp['Om'],0,nc=nc)
    J,fd=m.currents(t); return m,J,fd
t1,t2=2.95/P['Om'],3.00/P['Om']
print('== cutoff dependence (nominal) ==')
for nc in (8,10,14,20):
    for t in (t1,t2):
        m,J,fd=cur(P,t,nc)
        print(nc,round(t*P['Om'],3),np.round(J,5),'net',round(J.sum(),5),'fd',round(fd,5),flush=True)
        out[f'nc{nc}_{t*P["Om"]:.2f}']=dict(J=J.tolist(),fd=fd)
# order-resolved split of mode-2 current at 3.00
m=Model(P['omega'],P['eta'],P['nbar'],P['Om'],0,nc=16)
for t in (t1,t2):
    print('order split mode 2 (dn2 -> current) at',round(t*P['Om'],2),{k:round(v,4) for k,v in m.currents_by_order(t,1).items() if abs(v)>1e-4})
    print('order split mode 1 at',round(t*P['Om'],2),{k:round(v,4) for k,v in m.currents_by_order(t,0).items() if abs(v)>1e-4})
# local maximum of P_up near 3 periods
dP=lambda t: m.currents(t)[0].sum()
ts=brentq(dP,t1,t2); print('local max of P_up at',ts*P['Om'],'periods'); out['tmax_periods']=ts*P['Om']
Jm,_=m.currents(ts); print('channels at the turning point',np.round(Jm,5)); out['J_at_max']=Jm.tolist()
# Monte Carlo over Table III uncertainties (eta not tabulated: +-3% common scale assumed)
print('== Monte Carlo ==',flush=True)
rows=[]
t0=time.time()
for k in range(200):
    w1=0.707+0.002*rng.standard_normal(); r2=1.73+0.01*rng.standard_normal()
    Om=0.95+0.03*rng.standard_normal(); n1=abs(0.3+0.1*rng.standard_normal()); n2=abs(1.0+0.2*rng.standard_normal())
    ks=1+0.03*rng.standard_normal()
    Pp=dict(omega=[w1,w1*r2],eta=P['eta']*ks*np.array([1,np.sqrt(np.sqrt(3)/r2)]),nbar=[n1,n2],Om=Om)
    mm=Model(Pp['omega'],Pp['eta'],Pp['nbar'],Om,0,nc=12)
    Ja,_=mm.currents(t1); Jb,_=mm.currents(t2)
    # fixed physical times (experiment clock), nominal-period labels
    rows.append([w1,r2,Om,n1,n2,ks,*Ja,*Jb])
rows=np.array(rows); np.save('mc_obs2.npy',rows)
Ja=rows[:,6:10]; Jb=rows[:,10:14]
na,nb=Ja.sum(1),Jb.sum(1)
print('MC time',round(time.time()-t0,1),'s')
print('fraction with net sign change +/- :',np.mean((na>0)&(nb<0)))
print('fraction with any sign change:',np.mean(np.sign(na)!=np.sign(nb)))
print('fraction carrier>0 at both:',np.mean((Ja[:,0]>0)&(Jb[:,0]>0)),' mode2<0 at both:',np.mean((Ja[:,2]<0)&(Jb[:,2]<0)))
print('fraction carrier(2.95)>carrier(3.00):',np.mean(Ja[:,0]>Jb[:,0]))
print('net 2.95 percentiles',np.round(np.percentile(na,[5,50,95]),3),' net 3.00',np.round(np.percentile(nb,[5,50,95]),3))
out['mc']=dict(n=len(rows),signchange_pm=float(np.mean((na>0)&(nb<0))),anychange=float(np.mean(np.sign(na)!=np.sign(nb))),
  carrier_pos_both=float(np.mean((Ja[:,0]>0)&(Jb[:,0]>0))),mode2_neg_both=float(np.mean((Ja[:,2]<0)&(Jb[:,2]<0))))
json.dump(out,open('obs2.json','w'),indent=1)
