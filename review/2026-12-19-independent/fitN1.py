import json, numpy as np
from indep import *
from scipy.optimize import minimize
fig=json.load(open('explorer/figure.json'))
arch=np.loadtxt('numerics/params/ref/1ion_wz0_num_nc20.dat')
print('archive shape',arch.shape, arch[:3], arch[-2:])
ref=np.array(fig['1'])
def trace(eta,nbar,Om,w=0.724,nc=20,tt=None):
    m=Model([w],[eta],[nbar],Om,0,nc=nc)
    d=m.d
    out=[]
    for t in tt:
        S=m.states(t); out.append(2*(abs(S[:d])**2).sum()-1)
    return np.array(out)
tn=np.linspace(0,13,261)
for (eta,nbar,Om) in [(0.54,0.8,0.73),(0.54,1.0,0.73)]:
    z=trace(eta,nbar,Om,tt=tn/Om); zr=np.interp(tn,ref[:,0],ref[:,1])
    print(eta,nbar,Om,'rms',np.sqrt(np.mean((z-zr)**2)))
def loss(x):
    eta,nbar=x
    z=trace(eta,nbar,0.73,tt=tn/0.73); zr=np.interp(tn,ref[:,0],ref[:,1])
    return np.sqrt(np.mean((z-zr)**2))
best=None
for eta in np.arange(0.40,0.75,0.02):
    for nbar in np.arange(0.3,1.6,0.1):
        l=loss((eta,nbar))
        if best is None or l<best[0]: best=(l,eta,nbar)
print('grid best',best)
r=minimize(loss,[best[1],best[2]],method='Nelder-Mead',options=dict(xatol=1e-4,fatol=1e-6))
print('refined',r.x,r.fun)
