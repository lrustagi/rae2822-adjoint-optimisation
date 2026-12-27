#!/usr/bin/env python3
"""Adjoint vs central finite differences, total derivatives at fixed lift (Case 2, baseline shape).
usage: check_baseline.py LEVEL FFD_DEGREE STEPS VARIABLES (the first three variables use all steps)
"""

import sys, os, json
import numpy as np

sys.path.insert(
    0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '03_optimisation')
)
import adoptlib as a

level, deg = sys.argv[1], int(sys.argv[2])
steps = [float(v) for v in sys.argv[3].split(',')]
dvs = [int(v) for v in sys.argv[4].split(',')]
seed = f'{a.W}/runs/c2_{level}/restart_flow.dat'
P = a.Problem(
    level,
    deg,
    f'{a.W}/runs/fd_{level}',
    seed=seed,
    aoa=a.result(f'{a.W}/runs/c2_{level}')['AOA'],
    CONV_RESIDUAL_MINVAL=-11 if level == 'L1' else -10,
)
r0 = P.primal(np.zeros(P.ndv), tag='base')
g = P.gradients3(r0)
s0, a0 = P.last, P.aoa
out = dict(
    level=level,
    base={k: r0[k] for k in ('CD', 'CL', 'CMZ', 'AOA', 'res')},
    adj=dict(cd=list(g['cd']), cm=list(g['cm']), al=list(g['al'])),
    raw={k: (list(v) if hasattr(v, '__len__') else float(v)) for k, v in g['raw'].items()},
    adj_res=[i['h']['rms[A_Rho]'] for i in g['info']],
    fd=[],
)
fn = os.path.join(os.path.dirname(os.path.abspath(__file__)), f'gradcheck_{level}.json')
print('adjoint', g['cd'], g['cm'], flush=True)
for k in dvs:
    for h in (steps if k in dvs[:3] else steps[1:2]):
        v = []
        for sgn in (1, -1):
            P.last, P.aoa = s0, a0
            d = np.zeros(P.ndv)
            d[k] = sgn * h
            v.append(P.primal(d, tag='fd'))
        c = {
            q: (v[0][K] - v[1][K]) / 2 / h for q, K in (('cd', 'CD'), ('cm', 'CMZ'), ('al', 'AOA'))
        }
        out['fd'].append(
            dict(dv=k, h=h, ok=bool(v[0]['ok'] and v[1]['ok']), res=[v[0]['res'], v[1]['res']], **c)
        )
        json.dump(out, open(fn, 'w'), indent=1)
        print(
            k,
            h,
            'cd',
            c['cd'],
            g['cd'][k],
            f"{100*(c['cd']/g['cd'][k]-1):+.2f}%",
            'cm',
            c['cm'],
            g['cm'][k],
            f"{100*(c['cm']/g['cm'][k]-1):+.2f}%",
            flush=True,
        )
