import json, sys, numpy as np
from indep import *
repo='explorer/'
p=json.load(open(repo+'preset2.json')); c=p['config']
ent=json.load(open(repo+'entanglement2.json'))
m=Model(c['omega'],c['eta'],c['nbar'],c['drive'],c['det'],nc=c['nc'],spin=c['spin'])
print('deff',m.deff(),'branch',p['deff'])
for i in (59,60):
    t=c['cycles']*i/((c['steps']-1)*c['drive'])
    D=m.diagnostics(t); J,fd=m.currents(t)
    f=p['frames'][i]; e=ent[i]
    print(i, 'z %.6f vs %.6f'%(D['z'],f['z']))
    print('  MI', [round(v,6) for v in D['mi'].values()], 'branch', [round(v,6) for v in f['mi']])
    print('  Itot %.6f vs %.6f'%(D['Itot'],f['total']))
    print('  LN', [round(v,6) for v in D['ln'].values()], round(D['lnall'],6), 'branch', [round(v,6) for v in e['ln']], round(e['lnAll'],6))
    print('  EF upper %.6f branch %s'%(D['ef_upper'],e['ef']))
    print('  J', np.round(J,6), 'sum',J.sum(),'fd',fd, 'branch',np.round(f['curr'],6))
