import json, numpy as np
from indep import *
fig=json.load(open('explorer/figure.json'))
tn=np.linspace(0,13,261)
for N,nc in ((2,16),(3,8)):
    ref=np.array(fig[str(N)]); zr=np.interp(tn,ref[:,0],ref[:,1])
    for conv in ('branch','com'):
        P=params(N,conv)
        m=Model(P['omega'],P['eta'],P['nbar'],P['Om'],0,nc=nc); d=m.d
        z=np.array([2*(abs(m.states(t/P['Om'])[:d])**2).sum()-1 for t in tn])
        print(N,conv,np.round(P['eta'],4),'nc',nc,'rms',round(float(np.sqrt(np.mean((z-zr)**2))),4),'max',round(float(abs(z-zr).max()),3),flush=True)
        np.save(f'trace_N{N}_{conv}.npy',z)
