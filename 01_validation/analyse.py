#!/usr/bin/env python3
"""y+ of the first node, shock position and Cp error against experiment for the Case 6 runs."""

import sys, os, json, numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE + '/../03_optimisation')
import adoptlib as a

t = open(HERE + '/../data/agard_case6_cp_nasa.gen').read().split('103\n')[1].split('\n')[:103]
E = np.array([[float(v) for v in l.split()] for l in t])
ile = np.argmin(E[:, 0])
Eu, El = E[: ile + 1][::-1], E[ile:]


def xshock(x, y, lev=0.85):
    i = np.where((x > 0.4) & (x < 0.7))[0]
    j = [k for k in i[:-1] if (y[k] - lev) * (y[k + 1] - lev) <= 0][0]
    return x[j] + (lev - y[j]) / (y[j + 1] - y[j]) * (x[j + 1] - x[j])


out = dict(exp=dict(xs=float(xshock(Eu[:, 0], Eu[:, 1]))))
print('exp shock', out['exp'])
for L, n1 in (('L1', 1), ('L2', 1), ('L3', 1)):
    p = f'{a.W}/runs/c6_{L}'
    P, cp = a.surface_cp(p)
    n = len(P) // 2
    lo, up = P[: n + 1][::-1], P[n:]
    cl, cu = -cp[: n + 1][::-1], -cp[n:]
    s = np.r_[Eu[(Eu[:, 0] > 0.02) & ((Eu[:, 0] < 0.5) | (Eu[:, 0] > 0.62))],]
    e = np.interp(s[:, 0], up[:, 0], cu) - s[:, 1]
    s2 = El[El[:, 0] > 0.02]
    e2 = np.interp(s2[:, 0], lo[:, 0], cl) - s2[:, 1]
    ml, i0, X = a.read_mesh(p + '/mesh.su2')
    wn = a.wall_nodes(ml)
    Q = a.read_quads(ml)
    names, D = a.read_restart(p + '/restart_flow.dat')
    g = {k: D[:, names.index(k)] for k in ('Density', 'Momentum_x', 'Momentum_y', 'Energy')}
    nb = {}
    ws = set(wn)
    for q in Q[np.isin(Q, wn).sum(1) == 2]:
        for k in range(4):
            u, v = q[k], q[(k + 1) % 4]
            if (u in ws) != (v in ws):
                w, f = (u, v) if u in ws else (v, u)
                nb[w] = f
    w = np.array([z for z in wn if z in nb])
    f = np.array([nb[z] for z in w])
    far = np.argmin(X[:, 0])
    V = np.hypot(g['Momentum_x'], g['Momentum_y']) / g['Density']
    muinf = g['Density'][far] * V[far] / 6.5e6
    T = (
        lambda i: 0.4
        * (g['Energy'][i] - 0.5 * g['Density'][i] * V[i] ** 2)
        / g['Density'][i]
        / 287.058
    )
    Tw = T(w)
    Ti = T(np.array([far]))[0]
    mu = muinf * (Tw / Ti) ** 1.5 * (Ti + 110.4) / (Tw + 110.4)
    d = np.hypot(*(X[f] - X[w]).T)
    yp = np.sqrt(g['Density'][w] * mu * V[f] / d) * d / mu
    out[L] = dict(
        xs=float(xshock(up[:, 0], cu)),
        rms_up=float(np.sqrt((e**2).mean())),
        rms_lo=float(np.sqrt((e2**2).mean())),
        yplus_max=float(yp.max()),
        yplus_mean=float(yp.mean()),
    )
    print(L, out[L])
json.dump(out, open(HERE + '/case6_analysis.json', 'w'), indent=1)
