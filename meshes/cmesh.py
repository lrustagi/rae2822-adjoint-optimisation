#!/usr/bin/env python3
"""Hyperbolic C-mesh generator for a sharp-trailing-edge aerofoil, written to SU2 format.

Marches outward from (lower wake cut -> aerofoil -> upper wake cut) by solving the
linearised orthogonality + cell-area equations (Steger & Chaussee, 1980) implicitly
in the streamwise index, with explicit+implicit smoothing.
A mesh family is obtained by generating the finest level and keeping every 2nd / 4th
line, so levels are exactly nested (refinement ratio 2 in each direction).
"""

import argparse, os, sys
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.linalg import solve_banded

HERE = os.path.dirname(os.path.abspath(__file__))


def load_coords(fn=os.path.join(HERE, '..', 'data', 'rae2822_coords.dat')):
    rows = [l.split() for l in open(fn)]
    pts = np.array([[float(r[0]), float(r[1])] for r in rows if len(r) == 3 and r[0][0] != '#'])
    lo, up = pts[:65], pts[65:]
    if lo[:, 1].mean() > up[:, 1].mean():
        lo, up = up, lo
    return lo, up


def surface_spline():
    lo, up = load_coords()
    P = np.vstack([lo[::-1], up[1:]])
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]
    sle = s[64]
    return CubicSpline(s, P, bc_type='not-a-knot'), s[-1], sle


def tanh2(n, d0, d1):
    """n intervals on [0,1] with first/last spacing d0,d1 (Vinokur two-sided stretching)."""
    A, B = np.sqrt(d1 / d0), 1 / (n * np.sqrt(d0 * d1))
    xi = np.linspace(0, 1, n + 1)
    if B > 1:
        dl = brentq(lambda d: np.sinh(d) / d - B, 1e-8, 60)
        u = 0.5 * (1 + np.tanh(dl * (xi - 0.5)) / np.tanh(dl / 2))
    else:
        dl = brentq(lambda d: np.sin(d) / d - B, 1e-8, np.pi - 1e-6)
        u = 0.5 * (1 + np.tan(dl * (xi - 0.5)) / np.tan(dl / 2))
    return u / (A + (1 - A) * u)


def geom(n, d0, L):
    """n intervals from 0 to L, first spacing d0, constant growth ratio."""
    r = brentq(lambda r: d0 * (r**n - 1) / (r - 1) - L, 1 + 1e-9, 3)
    return d0 * (r ** np.arange(n + 1) - 1) / (r - 1), r


def march(x0, h, nw, eps_e=0.3, theta=2.0):
    """x0: (N,2) start line; h[j,i]: marching step for layer j."""
    N = len(x0)
    X = [x0.copy()]
    r = x0.copy()
    I = np.arange(1, N - 1)
    ds_prev = None
    for j in range(len(h)):
        rx = np.zeros_like(r)
        rx[1:-1] = 0.5 * (r[2:] - r[:-2])
        rx[0] = r[1] - r[0]
        rx[-1] = r[-1] - r[-2]
        L = np.hypot(*rx.T)
        a = L * h[j]
        ns = min(4 + 2 * j, 400)
        for _ in range(ns):
            a[1:-1] += 0.25 * (a[2:] - 2 * a[1:-1] + a[:-2])
            a[0] = a[1]
            a[-1] = a[-2]
        g = L**2
        re = np.stack([-rx[:, 1] * a / g, rx[:, 0] * a / g], 1)
        x_x, y_x = rx.T
        x_e, y_e = re.T
        A = np.array([[x_e, y_e], [y_e, -x_e]]).transpose(2, 0, 1)
        B = np.array([[x_x, y_x], [-y_x, x_x]]).transpose(2, 0, 1)
        Bi = np.linalg.inv(B)
        C = Bi @ A
        lam = np.linalg.norm(C, axis=(1, 2)) / np.sqrt(2)
        ee = eps_e * min(3.0, 0.1 + j / 40.0) * np.maximum(lam, 0.05) * 1.0
        d2 = np.zeros_like(r)
        d2[1:-1] = r[2:] - 2 * r[1:-1] + r[:-2]
        rhs = np.einsum('nij,nj->ni', Bi, np.stack([np.zeros(N), a], 1)) + ee[:, None] * d2
        ei = 2.5 * ee
        ab = np.zeros((7, 2 * N))
        b = rhs.reshape(-1).copy()

        def put(i, k, v):
            ab[3 + i - k, k] += v

        for q in range(2):
            idx = 2 * I + q
            for p in range(2):
                ab[3 + (q - p) + 2, 2 * (I - 1) + p] += -0.5 * theta * C[I, q, p]
                ab[3 + (q - p) - 2, 2 * (I + 1) + p] += 0.5 * theta * C[I, q, p]
            ab[3 + 2, 2 * (I - 1) + q] += -ei[I]
            ab[3 - 2, 2 * (I + 1) + q] += -ei[I]
            ab[3, idx] += 1 + 2 * ei[I]
        for i, n in ((0, 1), (N - 1, N - 2)):
            put(2 * i, 2 * i, 1.0)
            b[2 * i] = 0
            put(2 * i + 1, 2 * i + 1, 1.0)
            put(2 * i + 1, 2 * n + 1, -1.0)
            b[2 * i + 1] = 0
        dr = solve_banded((3, 3), ab, b).reshape(N, 2)
        r = r + dr
        X.append(r.copy())
    return np.array(X)


def build(nle=768, nwake=192, nj=192, y1=2e-6, dle=5e-4, dte=5e-4, far=60.0, dx_out=None, spl=None):
    """nle = number of cells around the aerofoil (even)."""
    sp, S, sle = spl or surface_spline()
    n2 = nle // 2
    sl = sle * (1 - tanh2(n2, dle / sle, dte / sle))[::-1]
    su = sle + (S - sle) * tanh2(n2, dle / (S - sle), dte / (S - sle))
    P = np.vstack([sp(sl), sp(su)[1:]])
    P[0] = P[-1] = [1.0, 0.0]
    xw, rw = geom(nwake, dte, far)
    t = P[1] - P[0]
    t2 = P[-2] - P[-1]
    ang = 0.5 * (np.arctan2(-t[1], -t[0]) + np.arctan2(-t2[1], -t2[0]))
    W = np.stack([1 + xw, np.tan(ang) * 0.5 * (1 - np.exp(-xw / 0.5))], 1)
    x0 = np.vstack([W[:0:-1], P, W[1:]])
    N = len(x0)
    iTE = nwake
    d0 = np.full(N, y1)
    w = np.r_[xw[:0:-1], np.zeros(nle + 1), xw[1:]]
    d0 = np.minimum(y1 * (1 + (w / 1.5) ** 2), 2e-2)
    h = np.zeros((nj, N))
    cache = {}
    for i in range(N):
        k = round(np.log(d0[i]) * 200)
        if k not in cache:
            y, _ = geom(nj, np.exp(k / 200), far)
            cache[k] = np.diff(y)
        h[:, i] = cache[k]
    G = march(x0, h, nwake)
    G[0] = x0
    return G, iTE, nle


def quality(G):
    a = G[1:, :-1] - G[:-1, :-1]
    X = G
    d1 = X[1:, 1:] - X[:-1, :-1]
    d2 = X[1:, :-1] - X[:-1, 1:]
    return 0.5 * (d2[..., 0] * d1[..., 1] - d2[..., 1] * d1[..., 0]) * -1


def write_su2(G, iTE, nle, fn):
    nj, N = G.shape[0] - 1, G.shape[1]
    ids = -np.ones((nj + 1, N), int)
    c = 0
    for i in range(N):
        if i >= N - 1 - iTE:
            ids[0, i] = ids[0, N - 1 - i]
        else:
            ids[0, i] = c
            c += 1
    ids[1:] = np.arange(c, c + nj * N).reshape(nj, N)
    npt = c + nj * N
    xy = np.zeros((npt, 2))
    xy[ids.ravel()] = G.reshape(-1, 2)
    q = np.stack([ids[:-1, :-1], ids[:-1, 1:], ids[1:, 1:], ids[1:, :-1]], -1).reshape(-1, 4)
    p = xy[q]
    area = 0.5 * (
        (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 3, 1] - p[:, 1, 1])
        - (p[:, 2, 1] - p[:, 0, 1]) * (p[:, 3, 0] - p[:, 1, 0])
    )
    if np.median(area) < 0:
        q = q[:, ::-1]
        area = -area
    with open(fn, 'w') as f:
        f.write(f'NDIME= 2\nNELEM= {len(q)}\n')
        np.savetxt(f, np.c_[np.full(len(q), 9), q, np.arange(len(q))], fmt='%d')
        f.write(f'NPOIN= {npt}\n')
        np.savetxt(f, np.c_[xy, np.arange(npt)], fmt='%.16e %.16e %d')
        air = [(ids[0, i], ids[0, i + 1]) for i in range(iTE, iTE + nle)]
        far = [(ids[-1, i], ids[-1, i + 1]) for i in range(N - 1)]
        far += [(ids[j, 0], ids[j + 1, 0]) for j in range(nj)] + [
            (ids[j, -1], ids[j + 1, -1]) for j in range(nj)
        ]
        f.write('NMARK= 2\n')
        for tag, e in (('AIRFOIL', air), ('FARFIELD', far)):
            f.write(f'MARKER_TAG= {tag}\nMARKER_ELEMS= {len(e)}\n')
            np.savetxt(f, np.c_[np.full(len(e), 3), e], fmt='%d')
    return dict(points=npt, cells=len(q), min_area=float(area.min()), neg=int((area <= 0).sum()))


if __name__ == '__main__':
    out = sys.argv[1] if len(sys.argv) > 1 else HERE
    G, iTE, nle = build()
    for name, k in (('L3', 1), ('L2', 2), ('L1', 4)):
        g = G[::k, ::k]
        print(
            name, g.shape, write_su2(g, iTE // k, nle // k, f'{out}/rae2822_{name}.su2'), flush=True
        )
    np.save(f'{out}/grid_L3.npy', G)
