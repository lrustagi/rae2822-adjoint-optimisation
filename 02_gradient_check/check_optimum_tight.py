#!/usr/bin/env python3
"""Follow-up to check_optimum.py: tighter adjoint (residual 1e-7.5 instead of 1e-6) and a smaller FD step at the same design."""

import sys, os, json, shutil, numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE + '/../03_optimisation')
import adoptlib as a

H = json.load(open(a.HERE + '/results/L2_n16.json'))
e = H['evals'][6]
e['dir'] = a.run_path(e['dir'])
g = next(q for q in H['grads'] if q['i'] == 6)
c1, c2 = g['c']
P = a.Problem('L2', 9, a.W + '/runs/fd_final')
out = {}
r = a.result(e['dir'])
p = P.root + '/tight'
os.makedirs(p, exist_ok=True)
[
    shutil.copy(f"{e['dir']}/{f}", p)
    for f in (
        'mesh.su2',
        'restart_flow.dat',
        'run.cfg',
        'history.csv',
        'log',
        'flow.meta',
        'adj_JD_custom.dat',
        'adj_JM_custom.dat',
    )
]
r['dir'] = p
P.last_adj = dict(JD=e['dir'] + '/adj_JD_custom.dat', JM=e['dir'] + '/adj_JM_custom.dat')
gd, ad, i1 = P.adjoint(
    r, 'JD', expr=(f'DRAG - ({c1:.12f}) * LIFT', c1, 'DRAG'), CONV_RESIDUAL_MINVAL=-7.5
)
print('JD', i1['log'][-1], ad, flush=True)
gm, am, i2 = P.adjoint(
    r, 'JM', expr=(f'MOMENT_Z - ({c2:.12f}) * LIFT', c2, 'MOMENT_Z'), CONV_RESIDUAL_MINVAL=-7.0
)
print('JM', i2['log'][-1], am, flush=True)
out['tight'] = dict(cd=list(gd), cm=list(gm))
print('cd orig ', np.round(g['cd'], 4))
print('cd tight', np.round(gd, 4))
print('cm orig ', np.round(g['cm'], 3))
print('cm tight', np.round(gm, 3), flush=True)
for h in (1e-4,):
    q = []
    for s in (1, -1):
        P.last, P.aoa = e['dir'] + '/restart_flow.dat', e['AOA']
        d = np.array(e['d'])
        d[9] += s * h
        q.append(P.primal(d, tag=f'h{h}_{s}', CONV_RESIDUAL_MINVAL=-9, ITER=3000))
    out['fd9'] = dict(
        h=h,
        cd=(q[0]['CD'] - q[1]['CD']) / 2 / h,
        cm=(q[0]['CMZ'] - q[1]['CMZ']) / 2 / h,
        one_sided=[(q[0]['CD'] - e['CD']) / h, (e['CD'] - q[1]['CD']) / h],
    )
    print(out['fd9'], flush=True)
json.dump(out, open(HERE + '/gradcheck_final_L2_tight.json', 'w'), indent=1)
