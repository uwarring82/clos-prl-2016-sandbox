import json, numpy as np, time
from indep import *
from scipy.optimize import minimize
fig=json.load(open('explorer/figure.json'))
tn=np.linspace(0,13,261); ref=np.array(fig['2']); zr=np.interp(tn,ref[:,0],ref[:,1])
P=params(2,'branch')
def run(x,nc=12):
    k,n1,n2,s=x
    m=Model(P['omega'],P['eta']*k,[abs(n1),abs(n2)],P['Om'],0,nc=nc)
    return fast_sz(m, s*tn/P['Om'])
loss=lambda x: float(np.sqrt(np.mean((run(x)-zr)**2)))
t0=time.time(); print('nominal nc12',loss((1,0.3,1.0,1)), time.time()-t0, flush=True)
best=None
for x0 in [(1,0.3,1.0,1),(1.08,0.3,1.0,1.0),(0.92,0.3,1.0,1.0)]:
    r=minimize(loss,x0,method='Nelder-Mead',options=dict(xatol=1e-3,fatol=1e-5,maxiter=250))
    print(x0,'->',np.round(r.x,4),round(r.fun,4),flush=True)
    if best is None or r.fun<best.fun: best=r
np.save('fitN2.npy',best.x)
z=run(best.x,nc=16); print('best at nc16 rms',np.sqrt(np.mean((z-zr)**2)))
