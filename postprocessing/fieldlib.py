"""Flow-field and surface quantities derived from SU2 restart files."""

import sys, os, json, numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = HERE + '/..'
sys.path[:0] = [REPO + '/03_optimisation', REPO + '/01_validation']
import adoptlib as a

R = a.W + '/runs'


def shape(npt):
    for k in (1, 2, 4):
        n, j, w = 1152 // k, 192 // k, 192 // k
        if (n + 1) * (j + 1) - (w + 1) == npt:
            return n + 1, j + 1, w


def ids(npt):
    N, J, w = shape(npt)
    I = -np.ones((J, N), int)
    c = 0
    for i in range(N):
        if i >= N - 1 - w:
            I[0, i] = I[0, N - 1 - i]
        else:
            I[0, i] = c
            c += 1
    I[1:] = np.arange(c, c + (J - 1) * N).reshape(J - 1, N)
    return I


def load(p):
    L, _, X = a.read_mesh(p + '/mesh.su2')
    n, D = a.read_restart(p + '/restart_flow.dat')
    g = {k: D[:, n.index(k)] for k in ('Density', 'Momentum_x', 'Momentum_y', 'Energy', 'Nu_Tilde')}
    rho = g['Density']
    u, v = g['Momentum_x'] / rho, g['Momentum_y'] / rho
    pr = 0.4 * (g['Energy'] - 0.5 * rho * (u * u + v * v))
    M = np.sqrt((u * u + v * v) / (1.4 * pr / rho))
    return dict(X=X, L=L, I=ids(len(X)), rho=rho, u=u, v=v, p=pr, M=M, nut=g['Nu_Tilde'])


def surf(p):
    """x,y,Cp,Cf,y+ around the wall (lower TE -> LE -> upper TE) and the pressure / friction split of Cd."""
    f = load(p)
    I = f['I']
    N, J, w = shape(len(f['X']))
    s = slice(w, N - w)
    w0, w1 = I[0, s], I[1, s]
    P = f['X'][w0]
    far = I[-1, N // 2]
    r = a.result(p)
    q = 0.5 * f['rho'][far] * (f['u'][far] ** 2 + f['v'][far] ** 2)
    rows = open(p + '/history.csv').read().split('\n')
    k = [c.strip().strip('"').strip() for c in rows[0].split(',')]
    q = float([z for z in rows if z.strip()][-1].split(',')[k.index('RefForce')])
    import re

    Mi = float(re.search(r'(?m)^MACH_NUMBER= *(\S+)', open(p + '/run.cfg').read()).group(1))
    pinf = q / (0.7 * Mi * Mi)
    T = f['p'] / f['rho'] / 287.058
    Ti = 288.15
    ri = pinf / 287.058 / Ti
    Vi = Mi * np.sqrt(1.4 * 287.058 * Ti)
    mui = ri * Vi / 6.5e6
    mu = mui * (T[w0] / Ti) ** 1.5 * (Ti + 110.4) / (T[w0] + 110.4)
    t = np.gradient(P, axis=0)
    t /= np.hypot(*t.T)[:, None]
    dn = f['X'][w1] - P
    n = np.stack([-t[:, 1], t[:, 0]], 1)
    h = abs((dn * n).sum(1))
    ut = f['u'][w1] * t[:, 0] + f['v'][w1] * t[:, 1]
    tau = mu * ut / h
    cp = (f['p'][w0] - pinf) / q
    cf = tau / q
    yp = np.sqrt(f['rho'][w0] * abs(tau)) * h / mu
    al = np.radians(r['AOA'])
    dP = np.diff(P, axis=0)
    cm = 0.5 * (cp[1:] + cp[:-1])
    fx = -np.sum(cm * -dP[:, 1]) * -1
    fy = np.sum(cm * dP[:, 0]) * -1
    fx = np.sum(cm * dP[:, 1])
    fy = -np.sum(cm * dP[:, 0])
    cdp = fx * np.cos(al) + fy * np.sin(al)
    clp = -fx * np.sin(al) + fy * np.cos(al)
    cfm = 0.5 * (cf[1:] + cf[:-1])
    cdf = np.sum(cfm * dP[:, 0]) * np.cos(al) + np.sum(cfm * dP[:, 1]) * np.sin(al)
    return dict(
        x=P[:, 0],
        y=P[:, 1],
        cp=cp,
        cf=cf,
        yp=yp,
        cdp=cdp,
        clp=clp,
        cdf=cdf,
        cd=r['CD'],
        cl=r['CL'],
        cmz=r['CMZ'],
        aoa=r['AOA'],
        M=Mi,
        nle=len(P) // 2,
    )
