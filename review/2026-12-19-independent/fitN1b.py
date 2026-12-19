import json, numpy as np
from indep import *
from scipy.optimize import minimize
fig=json.load(open('explorer/figure.json'))
ref=np.array(fig['1']); tn=np.linspace(0,13,261); zr=np.interp(tn,ref[:,0],ref[:,1])
cache={}
def model(eta,nbar,w=0.724,Om=0.73,nc=20):
    m=Model([w],[eta],[nbar],Om,0,nc=nc); return m
def loss(x,ret=False):
    eta,nbar,s=x
    m=model(eta,nbar); d=m.d
    z=np.array([2*(abs(m.states(s*t/0.73)[:d])**2).sum()-1 for t in tn])
    if ret: return z
    return np.sqrt(np.mean((z-zr)**2))
for x0 in [(0.54,0.8,1.0),(0.54,0.8,0.95),(0.6,0.8,1.05),(0.5,1.0,1.0)]:
    r=minimize(loss,x0,method='Nelder-Mead',options=dict(xatol=1e-4,fatol=1e-7,maxiter=400))
    print(x0,'->',np.round(r.x,4),round(r.fun,5))
