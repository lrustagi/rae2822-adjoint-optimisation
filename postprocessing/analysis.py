#!/usr/bin/env python3
"""Optimality check, load redistribution and off-design flow features quoted in the report."""

from fieldlib import *

H = json.load(open(f'{REPO}/03_optimisation/results/L2_n16.json'))
last = H['evals'][H['iters'][-1]['i']]


def optimality():
    P = a.Problem('L2', H['deg'], f'{a.RUNS}/tmp_analysis')
    print('gradient norm of Cd per evaluation:')
    for g in H['grads']:
        print(f"  {g['i']}: {np.linalg.norm(g['cd']):.4f}")
    g = H['grads'][-1]
    cd, cm = np.array(g['cd']), -np.array(g['cm'])
    A = np.stack([cm, P.dA], 1)
    mu = np.linalg.lstsq(A, cd, rcond=None)[0]
    print(f'multipliers: moment {mu[0]:.4f}, area {mu[1]:.4f}')
    print(f'norm of the remainder: {np.linalg.norm(cd - A @ mu):.4f}')


PARTS = [
    ('Upper, $x/c<0.10$', True, 0, 0.1),
    ('Upper, $0.10$ to $0.35$', True, 0.1, 0.35),
    ('Upper, $0.35$ to $0.58$', True, 0.35, 0.58),
    ('Upper, $0.58$ to $1$', True, 0.58, 2),
    ('Lower, $x/c<0.35$', False, -1, 0.35),
    ('Lower, $0.35$ to $1$', False, 0.35, 2),
]


def loads(path):
    """Normal force and quarter-chord moment of the surface pressure, split by PARTS, and the total."""
    s = surf(path)
    x, y, cp = s['x'], s['y'], s['cp']
    dx, dy = np.diff(x), np.diff(y)
    xm, ym, cpm = [0.5 * (v[1:] + v[:-1]) for v in (x, y, cp)]
    cn = -cpm * dx
    cm = -cn * (xm - 0.25) + cpm * dy * ym
    upper = np.arange(len(xm)) >= s['nle']
    out = []
    for _, up, lo, hi in PARTS:
        m = (upper == up) & (xm >= lo) & (xm < hi)
        out.append((cn[m].sum(), cm[m].sum()))
    return out + [(cn.sum(), cm.sum())]


def surface_mach(path):
    """Position, isentropic surface Mach number and sonic crossings on the upper surface."""
    s = surf(path)
    x, cp, M = s['x'][s['nle'] :], s['cp'][s['nle'] :], s['M']
    ratio = 1 + 0.7 * M * M * cp
    m = np.sqrt(np.maximum(0, ((1 + 0.2 * M * M) / ratio ** (1 / 3.5) - 1) * 5))
    mid = np.where((x > 0.1) & (x < 0.9))[0][:-1]
    sonic = [round(float(x[i]), 3) for i in mid if (m[i] - 1) * (m[i + 1] - 1) < 0]
    return x, m, sonic


if __name__ == '__main__':
    optimality()
    base, opt = loads(f'{a.RUNS}/c2_L2'), loads(a.run_path(last['dir']))
    for (name, *_), b, o in zip(PARTS + [('Total',)], base, opt):
        print(f'{name:26s} Cn {b[0]:7.3f} {o[0]:7.3f}   Cm {b[1]:8.4f} {o[1]:8.4f}')
    for run in (
        'L3_baseline/run1',
        'L3_optimised/run1',
        'sw_opt/mach0.7000',
        'sw_opt/mach0.7200',
        'sw_base/mach0.7000',
    ):
        x, m, sonic = surface_mach(f'{a.RUNS}/{run}')
        print(f'{run:20s} peak Mach {m.max():.3f} at x/c {x[m.argmax()]:.3f}, sonic at {sonic}')
