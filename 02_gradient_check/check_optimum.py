#!/usr/bin/env python3
"""Finite-difference check of the fixed-lift adjoint gradient at a near-optimal L2 design (evaluation 6 of L2_n16)."""

import sys, os, json, numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE + '/../03_optimisation')
import adoptlib as a

H = json.load(open(a.HERE + '/results/L2_n16.json'))
k = 6
e = H['evals'][k]
g = next(q for q in H['grads'] if q['i'] == k)
h = 3e-4
out = []
P = a.Problem('L2', 9, a.W + '/runs/fd_final')
for v in (3, 9, 13):
    r = []
    for s in (1, -1):
        P.last, P.aoa = a.run_path(e['dir']) + '/restart_flow.dat', e['AOA']
        d = np.array(e['d'])
        d[v] += s * h
        r.append(P.primal(d, tag=f'dv{v}_{s}', CONV_RESIDUAL_MINVAL=-8, ITER=2500))
    fd, fm = [(r[0][q] - r[1][q]) / 2 / h for q in ('CD', 'CMZ')]
    out.append(
        dict(
            dv=v,
            fd_cd=fd,
            adj_cd=g['cd'][v],
            fd_cm=fm,
            adj_cm=g['cm'][v],
            res=[q['res'] for q in r],
        )
    )
    print(out[-1], f"{100*(g['cd'][v]/fd-1):+.2f}% {100*(g['cm'][v]/fm-1):+.2f}%", flush=True)
    json.dump(out, open(HERE + '/gradcheck_final_L2.json', 'w'), indent=1)
