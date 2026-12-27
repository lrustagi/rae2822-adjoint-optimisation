#!/usr/bin/env python3
"""ADODG Case 2: min Cd s.t. Cl=0.824 (eliminated through alpha), Cm>=-0.092, area>=baseline.
usage: optimise.py LEVEL FFD_DEGREE NAME [start.json] [maxiter]"""

import sys, os, json, time
import numpy as np
from scipy.optimize import minimize
import adoptlib as a

level, deg, name = sys.argv[1], int(sys.argv[2]), sys.argv[3]
start = sys.argv[4] if len(sys.argv) > 4 and sys.argv[4] != '-' else None
maxit = int(sys.argv[5]) if len(sys.argv) > 5 else 40
CMZ_MAX = 0.092
SX, SF, SG, SA = 0.01, 0.02, 0.05, 0.01
root = f'{a.W}/runs/opt_{name}'
hist = os.path.join(a.HERE, 'results', f'{name}.json')
os.makedirs(os.path.dirname(hist), exist_ok=True)
sd = os.environ.get('SEED', f'{a.W}/runs/c2_{level}')
P = a.Problem(level, deg, root, seed=f'{sd}/restart_flow.dat', aoa=a.result(sd)['AOA'])
H = dict(level=level, deg=deg, ndv=P.ndv, A0=float(P.A0), evals=[], grads=[], iters=[])
cache = {}
t0 = time.time()


def ev(x):
    k = np.asarray(x).tobytes()
    if k not in cache:
        r = P.primal(np.asarray(x) * SX)
        if not r['ok']:
            P.last = f'{a.W}/runs/c2_{level}/restart_flow.dat'
            P.aoa = 3.0
            r = P.primal(np.asarray(x) * SX, tag=f'e{P.n:03d}r')
        cache[k] = r
        H['evals'].append(
            dict(
                d=list(map(float, r['d'])),
                ok=bool(r['ok']),
                t=time.time() - t0,
                dir=a.run_name(r['dir']),
                **{q: float(r[q]) for q in ('CD', 'CL', 'CMZ', 'AOA', 'area', 'res', 'it')},
            )
        )
        json.dump(H, open(hist, 'w'), indent=1)
        print(
            f"  eval {len(H['evals']):3d} CD {1e4*r['CD']:8.3f} CL {r['CL']:.5f} CMz {r['CMZ']:.5f} a {r['AOA']:.4f} A/A0 {r['area']/P.A0:.5f} res {r['res']:.1f} it {r['it']} t {time.time()-t0:.0f}s",
            flush=True,
        )
    return cache[k]


def gr(x):
    r = ev(x)
    if 'g' not in r:
        r['g'] = P.gradients(r)
        H['grads'].append(
            dict(
                i=len(H['evals']) - 1,
                cd=list(r['g']['cd']),
                cm=list(r['g']['cm']),
                c=list(map(float, r['g']['c'])),
                dJda=list(map(float, r['g']['dJda'])),
                log=[i['log'] for i in r['g']['info']],
            )
        )
    return r['g']


f = lambda x: ev(x)['CD'] / SF if ev(x)['ok'] else 5.0
cons = [
    dict(
        type='ineq',
        fun=lambda x: (CMZ_MAX - ev(x)['CMZ']) / SG,
        jac=lambda x: -gr(x)['cm'] * SX / SG,
    ),
    dict(type='ineq', fun=lambda x: P.dA @ (np.asarray(x) * SX) / SA, jac=lambda x: P.dA * SX / SA),
]


def cb(x):
    r = ev(x)
    H['iters'].append(
        dict(
            i=len(H['evals']) - 1,
            d=list(np.asarray(x) * SX),
            **{q: float(r[q]) for q in ('CD', 'CL', 'CMZ', 'AOA', 'area')},
        )
    )
    json.dump(H, open(hist, 'w'), indent=1)
    print(f"ITER {len(H['iters'])} CD {1e4*r['CD']:.3f} CMz {r['CMZ']:.5f}", flush=True)


x0 = np.zeros(P.ndv)
if start:
    S = json.load(open(start))
    assert S['deg'] == deg
    x0 = np.array(S['iters'][-1]['d']) / SX
res = minimize(
    f,
    x0,
    jac=lambda x: gr(x)['cd'] * SX / SF,
    method='SLSQP',
    bounds=[(-4, 4)] * P.ndv,
    constraints=cons,
    callback=cb,
    options=dict(maxiter=maxit, ftol=2e-6, disp=True),
)
H['message'] = str(res.message)
H['final_d'] = list(res.x * SX)
H['nit'] = int(res.nit)
json.dump(H, open(hist, 'w'), indent=1)
