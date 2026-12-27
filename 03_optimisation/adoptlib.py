"""Tool layer for the RAE 2822 adjoint optimisation (SU2 v8.5 back-end).

Design variables: vertical displacements of interior FFD control points (columns
i=0 and i=n are frozen, which holds LE and TE almost in place).  The FFD displacement is linear in the
variables and the elasticity mesh motion is linear about the undeformed mesh, so
    X(d) = X0 + sum_k d_k * Phi_k
holds exactly with Phi_k = one elasticity solve per variable.  The total mesh gradient is then
    dJ/dd_k = sum_nodes  (dJ/dX) . Phi_k
with dJ/dX the volume mesh sensitivity from SU2_CFD_AD.
"""

import os, re, shutil, subprocess, time, csv
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
W = os.environ.get('W', os.path.join(HERE, '..', 'work'))
RUNS = f'{W}/runs'
NP = int(os.environ.get('NP', '2'))
BOX = (-0.005, 1.005, -0.064, 0.068)


def run_path(p):
    """Absolute path of a run directory stored relative to $W/runs in the result files."""
    return os.path.join(RUNS, p)


def run_name(p):
    return os.path.relpath(p, RUNS)


def sh(cmd, cwd, log):
    with open(os.path.join(cwd, log), 'w') as f:
        return subprocess.run(
            cmd, cwd=cwd, stdout=f, stderr=subprocess.STDOUT, shell=isinstance(cmd, str)
        ).returncode


def cfg_write(src, dst, **kw):
    t = open(src).read()
    for k, v in kw.items():
        line = f'{k}= {v}'
        t, n = re.subn(rf'(?m)^{k}=.*$', lambda m: line, t)
        if n == 0:
            t += line + '\n'
    open(dst, 'w').write(t)


def read_mesh(fn):
    """-> list of text lines, index of the first point line, coordinates"""
    L = open(fn).read().split('\n')
    i = next(k for k, l in enumerate(L) if l.startswith('NPOIN'))
    n = int(L[i].split('=')[1].split()[0])
    return L, i + 1, np.array([[float(v) for v in l.split()[:2]] for l in L[i + 1 : i + 1 + n]])


def write_mesh(L, i0, X, fn):
    n = len(X)
    body = [f'{x:.16e} {y:.16e} {k}' for k, (x, y) in enumerate(X)]
    open(fn, 'w').write('\n'.join(L[:i0] + body + L[i0 + n :]))


def wall_nodes(L):
    i = next(k for k, l in enumerate(L) if l.startswith('MARKER_TAG= AIRFOIL'))
    n = int(L[i + 1].split('=')[1])
    e = np.array([[int(v) for v in l.split()[1:3]] for l in L[i + 2 : i + 2 + n]])
    return np.r_[e[:, 0], e[-1, 1]]


def area(P):
    x, y = P.T
    return abs(0.5 * np.sum(x[:-1] * y[1:] - x[1:] * y[:-1]) + 0.5 * (x[-1] * y[0] - x[0] * y[-1]))


def read_restart(fn):
    f = open(fn, 'rb')
    h = np.frombuffer(f.read(20), '<i4')
    nf, npt = h[1], h[2]
    names = [f.read(33).split(b'\0')[0].decode() for _ in range(nf)]
    return names, np.frombuffer(f.read(8 * nf * npt), '<f8').reshape(npt, nf)


def write_restart_cols(fn, idx, V):
    b = bytearray(open(fn, 'rb').read())
    h = np.frombuffer(b[:20], '<i4')
    nf, npt = int(h[1]), int(h[2])
    o = 20 + 33 * nf
    D = np.frombuffer(b, '<f8', nf * npt, o).reshape(npt, nf).copy()
    D[:, idx] = V
    b[o : o + 8 * nf * npt] = D.astype('<f8').tobytes()
    open(fn, 'wb').write(b)


def dv_list(n):
    return [(i, j) for j in (0, 1) for i in range(1, n)]


def ffd_basis(P, n):
    """Bernstein FFD of degree (n,1) on the rectangular box BOX; vertical influence of each free control point."""
    from math import comb

    x0, x1, y0, y1 = BOX
    u, v = (P[:, 0] - x0) / (x1 - x0), (P[:, 1] - y0) / (y1 - y0)
    assert u.min() > 0 and u.max() < 1 and v.min() > 0 and v.max() < 1
    return np.array(
        [comb(n, i) * u**i * (1 - u) ** (n - i) * (v if j else 1 - v) for i, j in dv_list(n)]
    )


def read_quads(L):
    i = next(k for k, l in enumerate(L) if l.startswith('NELEM'))
    n = int(L[i].split('=')[1])
    return np.array([l.split()[1:5] for l in L[i + 1 : i + 1 + n]], int)


def elastic_modes(X0, Q, fixed, wn, B, nu=0.3):
    """Linear-elasticity mesh motion (bilinear quads, E ~ 1/cell area, direct solve).
    fixed: all boundary nodes, wn: wall nodes, B (ndv,len(wn)): prescribed vertical wall motion."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import splu

    P = X0[Q]
    ne = len(Q)
    K = np.zeros((ne, 8, 8))
    g = 1 / np.sqrt(3)
    ar = 0.5 * abs(
        (P[:, 2, 0] - P[:, 0, 0]) * (P[:, 3, 1] - P[:, 1, 1])
        - (P[:, 2, 1] - P[:, 0, 1]) * (P[:, 3, 0] - P[:, 1, 0])
    )
    D = np.array([[1 - nu, nu, 0], [nu, 1 - nu, 0], [0, 0, 0.5 - nu]]) / ((1 + nu) * (1 - 2 * nu))
    for r in (-g, g):
        for t in (-g, g):
            dN = 0.25 * np.array(
                [[-(1 - t), 1 - t, 1 + t, -(1 + t)], [-(1 - r), -(1 + r), 1 + r, 1 - r]]
            )
            J = np.einsum('ak,ekj->eaj', dN, P)
            det = np.linalg.det(J)
            G = np.einsum('eab,bk->eak', np.linalg.inv(J), dN)
            Bm = np.zeros((ne, 3, 8))
            Bm[:, 0, 0::2] = G[:, 0]
            Bm[:, 1, 1::2] = G[:, 1]
            Bm[:, 2, 0::2] = G[:, 1]
            Bm[:, 2, 1::2] = G[:, 0]
            K += np.einsum('eai,ab,ebj,e->eij', Bm, D, Bm, abs(det) / ar)
    dof = np.stack([2 * Q, 2 * Q + 1], -1).reshape(ne, 8)
    n = 2 * len(X0)
    A = coo_matrix(
        (K.ravel(), (np.repeat(dof, 8, 1).ravel(), np.tile(dof, (1, 8)).ravel())), (n, n)
    ).tocsc()
    fd = np.unique(np.r_[2 * fixed, 2 * fixed + 1])
    fr = np.setdiff1d(np.arange(n), fd)
    lu = splu(
        A[fr][:, fr],
        permc_spec='MMD_AT_PLUS_A',
        diag_pivot_thresh=0.0,
        options=dict(SymmetricMode=True),
    )
    U = np.zeros((len(B), n))
    U[:, 2 * wn + 1] = B
    R = -(A[fr] @ U.T)
    U[:, fr] = lu.solve(np.asarray(R)).T
    return U.reshape(len(B), -1, 2)


def modes(level, deg):
    """Volume-mesh modes Phi (ndv, npoint, 2): FFD on the wall, elasticity in the interior; cached."""
    f = f'{W}/modes/{level}_n{deg}.npy'
    if os.path.exists(f):
        return np.load(f)
    os.makedirs(f'{W}/modes', exist_ok=True)
    L, i0, X0 = read_mesh(f'{W}/mesh/rae2822_{level}.su2')
    wn = np.unique(wall_nodes(L))
    Q = read_quads(L)
    e = np.sort(np.vstack([Q[:, [0, 1]], Q[:, [1, 2]], Q[:, [2, 3]], Q[:, [3, 0]]]), 1)
    u, c = np.unique(e, axis=0, return_counts=True)
    bnd = np.unique(u[c == 1])
    phi = elastic_modes(X0, Q, bnd, wn, ffd_basis(X0[wn], deg))
    np.save(f, phi)
    return phi


class Problem:
    def __init__(s, level, deg, root, cfg=f'{HERE}/case2.cfg', seed=None, aoa=3.0, **over):
        s.level, s.deg, s.root, s.cfg, s.over = level, deg, root, cfg, over
        os.makedirs(root, exist_ok=True)
        s.L, s.i0, s.X0 = read_mesh(f'{W}/mesh/rae2822_{level}.su2')
        s.wn = wall_nodes(s.L)
        s.phi = modes(level, deg) if deg else np.zeros((0,) + s.X0.shape)
        s.ndv = len(s.phi)
        s.A0 = area(s.X0[s.wn])
        s.last = seed
        s.last_adj = {}
        s.aoa = aoa
        s.n = 0
        eps = 1e-3
        s.dA = np.array(
            [(area((s.X0 + eps * p)[s.wn]) - area((s.X0 - eps * p)[s.wn])) / 2 / eps for p in s.phi]
        )

    def mesh(s, d):
        return s.X0 + np.tensordot(np.asarray(d, float), s.phi, 1) if s.ndv else s.X0

    def primal(s, d, tag=None, **kw):
        tag = tag or f'e{s.n:03d}'
        s.n += 1
        p = f'{s.root}/{tag}'
        os.makedirs(p, exist_ok=True)
        X = s.mesh(d)
        write_mesh(s.L, s.i0, X, f'{p}/mesh.su2')
        o = dict(AOA=repr(float(s.aoa)), **s.over)
        o.update(kw)
        if s.last:
            shutil.copy(s.last, f'{p}/solution_flow.dat')
        else:
            o['RESTART_SOL'] = 'NO'
        t = time.time()
        cfg_write(s.cfg, f'{p}/run.cfg', **o)
        sh(['mpirun', '-n', str(NP), 'SU2_CFD', 'run.cfg'], p, 'log')
        r = result(p)
        r.update(dir=p, area=area(X[s.wn]), t=time.time() - t, d=np.array(d, float))
        r['ok'] = np.isfinite(r['CD']) and r['res'] < -6.5
        if r['ok']:
            s.last = f'{p}/restart_flow.dat'
            s.aoa = r['AOA']
        return r

    def adjoint(s, r, fun, expr=None, **kw):
        """fun: DRAG | LIFT | MOMENT_Z, or a label together with expr=(custom objective string, c, base) for J = base - c*CL."""
        p = r['dir']
        o = dict(
            MATH_PROBLEM='DISCRETE_ADJOINT',
            OBJECTIVE_FUNCTION='CUSTOM_OBJFUNC' if expr else fun,
            FIXED_CL_MODE='NO',
            AOA=repr(r['AOA']),
            SOLUTION_FILENAME='restart_flow',
            RESTART_SOL='NO',
            CONV_FILENAME=f'hist_adj_{fun}',
            ITER=1500,
            CONV_FIELD='RMS_ADJ_DENSITY',
            CONV_RESIDUAL_MINVAL=-6.0,
            SCREEN_OUTPUT='(INNER_ITER, WALL_TIME, RMS_ADJ_DENSITY, RMS_ADJ_NU_TILDE, SENS_GEO, SENS_AOA)',
            HISTORY_OUTPUT='(ITER, RMS_RES, SENSITIVITY)',
            OUTPUT_FILES='(RESTART)',
            CFL_NUMBER=100,
            CFL_ADAPT='NO',
            LINEAR_SOLVER_ITER=30,
            LINEAR_SOLVER_ERROR='1E-3',
            RESTART_ADJ_FILENAME=f'adj_{fun}',
            SOLUTION_ADJ_FILENAME=f'sadj_{fun}',
        )
        o.update(
            {k: v for k, v in s.over.items() if k not in ('FIXED_CL_MODE', 'CONV_RESIDUAL_MINVAL')}
        )
        o.update(kw)
        if expr:
            o['CUSTOM_OBJFUNC'] = f"'{expr[0]}'"
        sfx = 'custom' if expr else dict(DRAG='cd', LIFT='cl', MOMENT_Z='cmz')[fun]
        if fun in s.last_adj:
            shutil.copy(s.last_adj[fun], f'{p}/sadj_{fun}_{sfx}.dat')
            o['RESTART_SOL'] = 'YES'
        t = time.time()
        f = f'{p}/adj_{fun}_{sfx}.dat'
        sf = f'{p}/sadj_{fun}_{sfx}.dat'
        log = []
        tot = 0
        target = o['CONV_RESIDUAL_MINVAL']

        def last():
            h = list(csv.DictReader(open(f'{p}/hist_adj_{fun}.csv'), skipinitialspace=True))
            return [{k.strip().strip('"').strip(): float(v) for k, v in q.items() if k} for q in h]

        x = None
        Xs, Fs = [], []
        m = 80
        for cyc in range(30):
            o['ITER'] = 250 if cyc == 0 else m
            cfg_write(s.cfg, f'{p}/adj_{fun}.cfg', **o)
            sh(['mpirun', '-n', str(NP), 'SU2_CFD_AD', f'adj_{fun}.cfg'], p, f'log_adj_{fun}')
            H = last()
            h = H[-1]
            tot += len(H)
            log.append((tot, h['rms[A_Rho]'], h['Sens_AoA']))
            if os.environ.get('ADJ_VERBOSE'):
                print('     ', fun, log[-1], flush=True)
            if h['rms[A_Rho]'] < target:
                break
            names, D = read_restart(f)
            idx = [i for i, n in enumerate(names) if n.lower().startswith('adjoint')]
            F = D[:, idx].copy()
            shutil.copy(f, sf)
            o['RESTART_SOL'] = 'YES'
            if x is not None:
                Xs.append(x)
                Fs.append(F)
                Xs, Fs = Xs[-8:], Fs[-8:]
                w = 1 / np.sqrt((F**2).mean(0) + 1e-300)
                R = np.array([((f1 - x1) * w).ravel() for x1, f1 in zip(Xs, Fs)])
                if len(R) > 1:
                    dR = R[1:] - R[:-1]
                    g = np.linalg.lstsq(dR.T, R[-1], rcond=1e-8)[0]
                    F = F - sum(gi * (f2 - f1) for gi, f1, f2 in zip(g, Fs[:-1], Fs[1:]))
                    write_restart_cols(sf, idx, F)
            x = F
        names, D = read_restart(f)
        S = D[:, [names.index('Sensitivity_x'), names.index('Sensitivity_y')]]
        X = dict(DRAG=r['CL'], LIFT=-r['CD'], MOMENT_Z=0.0)
        ex = np.pi / 180 * (X[expr[2]] - expr[1] * X['LIFT'] if expr else X[fun])
        if h['rms[A_Rho]'] > -5.5 or tot < 20:
            raise RuntimeError(f'adjoint {fun} not trustworthy in {p}: {log}')
        s.last_adj[fun] = f
        return (
            np.einsum('knj,nj->k', s.phi, S),
            h['Sens_AoA'] + ex,
            dict(h=h, t=time.time() - t, S=S, sens_aoa_raw=h['Sens_AoA'], log=log),
        )

    def gradients3(s, r):
        """Fixed-lift total derivatives from three adjoints (Cd, Cl, Cm) and elimination of alpha."""
        gd, ad, i1 = s.adjoint(r, 'DRAG')
        gl, al, i2 = s.adjoint(r, 'LIFT')
        gm, am, i3 = s.adjoint(r, 'MOMENT_Z')
        return dict(
            cd=gd - ad / al * gl,
            cm=gm - am / al * gl,
            al=-gl / al,
            raw=dict(cd=gd, cl=gl, cm=gm, cda=ad, cla=al, cma=am),
            info=[i1, i2, i3],
        )

    def gradients(s, r, h=0.001):
        """Fixed-lift total derivatives from two adjoints of J = J0 - c Cl, c = dJ0/dCl along alpha.
        dJ/dalpha = 0 by construction, so (dJ0/dx)|_Cl = (dJ/dx)|_alpha and the weakly unstable
        fixed-alpha lift mode is not excited.  c comes from two fixed-lift solves at Cl +- h."""
        keep = s.last, s.aoa, s.n
        q = []
        for sg in (1, -1):
            s.last, s.aoa = r['dir'] + '/restart_flow.dat', r['AOA']
            q.append(
                s.primal(
                    r['d'],
                    tag=os.path.basename(r['dir']) + '_cl',
                    TARGET_CL=0.824 + sg * h,
                    CONV_RESIDUAL_MINVAL=-7.5,
                )
            )
        s.last, s.aoa, s.n = keep
        dl = q[0]['CL'] - q[1]['CL']
        c1, c2 = (q[0]['CD'] - q[1]['CD']) / dl, (q[0]['CMZ'] - q[1]['CMZ']) / dl
        gd, ad, i1 = s.adjoint(r, 'JD', expr=(f'DRAG - ({c1:.12f}) * LIFT', c1, 'DRAG'))
        gm, am, i2 = s.adjoint(r, 'JM', expr=(f'MOMENT_Z - ({c2:.12f}) * LIFT', c2, 'MOMENT_Z'))
        return dict(cd=gd, cm=gm, info=[i1, i2], c=(c1, c2), dJda=(ad, am))


def result(p):
    rows = list(csv.reader(open(f'{p}/history.csv'), skipinitialspace=True))
    k = [c.strip().strip('"').strip() for c in rows[0]]
    v = dict(zip(k, [float(x) for x in rows[-1] if x.strip()]))
    first = dict(zip(k, [float(x) for x in rows[1] if x.strip()]))
    aoa = [l.split('|')[-2] for l in open(f'{p}/log') if re.match(r'^\| +\d+\|', l)]
    cfg = open(f'{p}/run.cfg').read()
    a = float(re.search(r'(?m)^AOA= *(\S+)', cfg).group(1))
    if 'FIXED_CL_MODE= YES' in cfg:
        m = [float(l.split('=')[1]) for l in open(f'{p}/flow.meta') if l.startswith('AOA=')]
        a = m[0]
    return dict(
        CD=v['CD'],
        CL=v['CL'],
        CMZ=v['CMz'],
        AOA=a,
        res=v['rms[Rho]'],
        res_nu=v['rms[nu]'],
        res0=first['rms[Rho]'],
        it=int(v['Inner_Iter']),
    )


def surface_cp(p, mach=None):
    """(x,y) of the wall and Cp from a run directory (wall pressure from the conservative restart, no-slip wall)."""
    L, _, X = read_mesh(f'{p}/mesh.su2')
    wn = wall_nodes(L)
    names, D = read_restart(f'{p}/restart_flow.dat')
    rows = list(csv.reader(open(f'{p}/history.csv'), skipinitialspace=True))
    k = [c.strip().strip('"').strip() for c in rows[0]]
    q = float(rows[-1][k.index('RefForce')])
    M = mach or float(re.search(r'(?m)^MACH_NUMBER= *(\S+)', open(f'{p}/run.cfg').read()).group(1))
    c = {n: D[wn, names.index(n)] for n in ('Density', 'Momentum_x', 'Momentum_y', 'Energy')}
    pr = 0.4 * (c['Energy'] - 0.5 * (c['Momentum_x'] ** 2 + c['Momentum_y'] ** 2) / c['Density'])
    return X[wn], (pr - q / (0.7 * M * M)) / q
