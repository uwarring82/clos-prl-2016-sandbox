"""Does the time-resolved spoke count N_corr track the static D_eff? Window 5-13 periods."""
import json, numpy as np
from indep import *
def window_stats(m,Om,npts=41):
    rows=[]
    for per in np.linspace(5,13,npts):
        D=m.diagnostics(per/Om)
        w=np.array([D['mi'][(0,j)] for j in range(1,m.N+1)])
        Ncorr=w.sum()**2/(w**2).sum() if w.sum()>1e-9 else np.nan
        rows.append([D['z'],Ncorr,w.sum(),D['Itot'],D['S'][0],D['lnall']])
    a=np.array(rows)
    return dict(sz_mean=a[:,0].mean(),sz_std=a[:,0].std(),Ncorr=np.nanmean(a[:,1]),W=a[:,2].mean(),Itot=a[:,3].mean(),Sspin=a[:,4].mean(),LNall=a[:,5].mean())
out=[]
P=params(2,'branch')
for wz in (0.0,0.25,0.5,0.75,1.0,1.5,2.0):
    m=Model(P['omega'],P['eta'],P['nbar'],P['Om'],wz,nc=12)
    r=dict(N=2,wz=wz,deff=m.deff(),**window_stats(m,P['Om'])); out.append(r)
    print({k:round(float(v),4) for k,v in r.items()},flush=True)
P1=params(1,'branch')
for eta in (0.2,0.54,0.9):
    m=Model(P1['omega'],[eta],P1['nbar'],P1['Om'],0,nc=24)
    r=dict(N=1,eta=eta,deff=m.deff(),**window_stats(m,P1['Om'])); out.append(r)
    print({k:round(float(v),4) for k,v in r.items()},flush=True)
P3=params(3,'branch')
for wz in (0.0,1.0):
    m=Model(P3['omega'],P3['eta'],P3['nbar'],P3['Om'],wz,nc=6)
    r=dict(N=3,wz=wz,deff=m.deff(),**window_stats(m,P3['Om'],npts=21)); out.append(r)
    print({k:round(float(v),4) for k,v in r.items()},flush=True)
json.dump(out,open('deff_scan.json','w'),indent=1,default=float)
