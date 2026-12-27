#!/usr/bin/env python3
"""Three-point variant of Case 2: min mean Cd over Mach numbers at Cl=0.824; Cm limit at M=0.734; area >= baseline.
usage: multipoint.py LEVEL NAME start.json M1,M2,M3 maxiter"""

import sys, os, json, time, numpy as np
from scipy.optimize import minimize
import adoptlib as a

level, name, start, Ms, maxit = (
    sys.argv[1],
    sys.argv[2],
    sys.argv[3],
    [float(v) for v in sys.argv[4].split(',')],
    int(sys.argv[5]),
)
SX, SF, SG, SA = 0.01, 0.02, 0.05, 0.01
S = json.load(open(start))
deg = S['deg']
x0 = np.array(S['iters'][-1]['d']) / SX
sd = f'{a.W}/runs/c2_{level}'
Ps = [
    a.Problem(
        level,
        deg,
        f'{a.W}/runs/mp_{name}/M{m}',
        seed=f'{sd}/restart_flow.dat',
        aoa=a.result(sd)['AOA'],
        MACH_NUMBER=m,
    )
    for m in Ms
]
k0 = Ms.index(0.734)
hist = f'{a.HERE}/results/{name}.json'
H = dict(level=level, deg=deg, Mach=Ms, evals=[], iters=[])
C = {}
t0 = time.time()


def ev(x):
    k = np.asarray(x).tobytes()
    if k not in C:
        rs = []
        for P in Ps:
            r = P.primal(np.asarray(x) * SX)
            if not r['ok']:
                P.last = f'{sd}/restart_flow.dat'
                P.aoa = 3.0
                r = P.primal(np.asarray(x) * SX)
            rs.append(r)
        C[k] = dict(r=rs)
        H['evals'].append(
            dict(
                d=list(map(float, np.asarray(x) * SX)),
                CD=[float(r['CD']) for r in rs],
                CMZ=[float(r['CMZ']) for r in rs],
                AOA=[float(r['AOA']) for r in rs],
                dir=[a.run_name(r['dir']) for r in rs],
                ok=[bool(r['ok']) for r in rs],
            )
        )
        json.dump(H, open(hist, 'w'), indent=1)
        print(
            f"  eval {len(H['evals'])} CD",
            [round(1e4 * r['CD'], 2) for r in rs],
            'mean',
            round(1e4 * np.mean([r['CD'] for r in rs]), 3),
            'CMz',
            round(rs[k0]['CMZ'], 5),
            f'{time.time()-t0:.0f}s',
            flush=True,
        )
    return C[k]


def gr(x):
    c = ev(x)
    if 'g' not in c:
        c['g'] = [P.gradients(r) for P, r in zip(Ps, c['r'])]
    return c['g']


cons = [
    dict(
        type='ineq',
        fun=lambda x: (0.092 - ev(x)['r'][k0]['CMZ']) / SG,
        jac=lambda x: -gr(x)[k0]['cm'] * SX / SG,
    ),
    dict(
        type='ineq',
        fun=lambda x: Ps[0].dA @ (np.asarray(x) * SX) / SA,
        jac=lambda x: Ps[0].dA * SX / SA,
    ),
]


def cb(x):
    c = ev(x)
    H['iters'].append(
        dict(
            d=list(map(float, np.asarray(x) * SX)),
            CD=[float(r['CD']) for r in c['r']],
            CMZ=[float(r['CMZ']) for r in c['r']],
            i=[
                json.dumps(list(map(float, np.asarray(x) * SX))) == json.dumps(e['d'])
                for e in H['evals']
            ].index(True),
        )
    )
    json.dump(H, open(hist, 'w'), indent=1)
    print('ITER', len(H['iters']), flush=True)


res = minimize(
    lambda x: np.mean([r['CD'] for r in ev(x)['r']]) / SF,
    x0,
    jac=lambda x: np.mean([g['cd'] for g in gr(x)], 0) * SX / SF,
    method='SLSQP',
    bounds=[(-4, 4)] * len(x0),
    constraints=cons,
    callback=cb,
    options=dict(maxiter=maxit, ftol=5e-6, disp=True),
)
