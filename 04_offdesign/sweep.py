#!/usr/bin/env python3
"""Fixed-lift Mach sweep (and optional lift sweep) for baseline and optimised shapes.
usage: sweep.py LEVEL NAME design.json|baseline mach|cl v1,v2,... [index of evaluation]"""

import sys, os, json, numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE + '/../03_optimisation')
import adoptlib as a

level, name, src, kind, vals = (
    sys.argv[1],
    sys.argv[2],
    sys.argv[3],
    sys.argv[4],
    [float(v) for v in sys.argv[5].split(',')],
)
if src == 'baseline':
    P = a.Problem(
        level,
        0,
        f'{a.W}/runs/sw_{name}',
        seed=f'{a.W}/runs/c2_{level}/restart_flow.dat',
        aoa=a.result(f'{a.W}/runs/c2_{level}')['AOA'],
    )
    d = []
else:
    H = json.load(open(src))
    e = H['evals'][int(sys.argv[6])] if len(sys.argv) > 6 else H['evals'][H['iters'][-1]['i']]
    P = a.Problem(
        level,
        H['deg'],
        f'{a.W}/runs/sw_{name}',
        seed=(
            a.run_path(e['dir']) + '/restart_flow.dat'
            if H['level'] == level
            else f'{a.W}/runs/c2_{level}/restart_flow.dat'
        ),
        aoa=e['AOA'] if H['level'] == level else 2.75,
    )
    d = e['d']
fn = f'{HERE}/{name}_{kind}.json'
out = []
s0, a0 = P.last, P.aoa
ref = 0.734 if kind == 'mach' else 0.824
for side in (
    sorted([v for v in vals if v >= ref]),
    sorted([v for v in vals if v < ref], reverse=True),
):
    P.last, P.aoa = s0, a0
    for v in side:
        r = P.primal(
            np.array(d),
            tag=f'{kind}{v:.4f}',
            **({'MACH_NUMBER': v} if kind == 'mach' else {'TARGET_CL': v}),
            CONV_RESIDUAL_MINVAL=-7.2,
            ITER=1600,
        )
        out.append(
            dict(
                v=v,
                **{k: float(r[k]) for k in ('CD', 'CL', 'CMZ', 'AOA', 'res')},
                dir=a.run_name(r['dir']),
                ok=bool(r['ok']),
            )
        )
        out.sort(key=lambda q: q['v'])
        json.dump(out, open(fn, 'w'), indent=1)
        print(
            name,
            kind,
            v,
            f"CD {1e4*r['CD']:.2f} CL {r['CL']:.4f} a {r['AOA']:.3f} CMz {r['CMZ']:.4f} res {r['res']:.1f} it {r['it']} {r['t']:.0f}s",
            flush=True,
        )
