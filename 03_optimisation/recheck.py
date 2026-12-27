#!/usr/bin/env python3
"""Fine-mesh (L3) re-evaluation of the baseline and the optimised shape at Case 2 conditions."""

import sys, os, json, subprocess, numpy as np, adoptlib as a

which = sys.argv[1]
H = json.load(open(f'{a.HERE}/results/L2_n16.json'))
e = H['evals'][H['iters'][-1]['i']]
src = f'{a.W}/runs/c2_L2' if which == 'baseline' else a.run_path(e['dir'])
d = [] if which == 'baseline' else e['d']
P = a.Problem(
    'L3', 0 if which == 'baseline' else H['deg'], f'{a.W}/runs/L3_{which}', aoa=a.result(src)['AOA']
)
sd = f'{a.W}/runs/L3_{which}/seed.dat'
subprocess.check_call(
    [sys.executable, a.HERE + '/../tools/interp.py', src + '/restart_flow.dat', sd]
)
P.last = sd
slope = 0.28 if which == 'optimised' else 0.14
runs = []
al = P.aoa
for i in range(3):
    r = P.primal(
        np.array(d),
        tag=f'run{i}',
        FIXED_CL_MODE='NO',
        AOA=repr(float(al)),
        CFL_ADAPT_PARAM='( 0.5, 1.02, 2.0, 100.0, 1e-3 )',
        CONV_RESIDUAL_MINVAL=-7.3,
        ITER=2500,
        OUTPUT_WRT_FREQ=500,
    )
    runs.append({k: float(r[k]) for k in ('CD', 'CL', 'CMZ', 'AOA', 'res', 'it', 't', 'area')})
    print(which, runs[-1], flush=True)
    if len(runs) > 1:
        slope = (runs[-1]['CL'] - runs[-2]['CL']) / (runs[-1]['AOA'] - runs[-2]['AOA'])
    out = dict(runs=runs, slope=slope, A0=float(P.A0), dir=a.run_name(r['dir']))
    if len(runs) > 1:
        q = sorted(runs, key=lambda z: abs(z['CL'] - 0.824))[:2]
        w = (0.824 - q[1]['CL']) / (q[0]['CL'] - q[1]['CL'])
        out.update({k: w * q[0][k] + (1 - w) * q[1][k] for k in ('CD', 'CL', 'CMZ', 'AOA')})
        print(which, 'at Cl 0.824:', out['CD'], out['CMZ'], out['AOA'], flush=True)
    json.dump(out, open(f'{a.HERE}/results/L3_{which}.json', 'w'), indent=1)
    if len(runs) > 1 and abs(runs[-1]['CL'] - 0.824) < 0.0015:
        break
    al += (0.824 - runs[-1]['CL']) / slope if abs(runs[-1]['CL'] - 0.824) > 5e-4 else 0.02
