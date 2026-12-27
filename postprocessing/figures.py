#!/usr/bin/env python3
"""All figures of the TU Delft style report (report/figures)."""

from fieldlib import *
import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt, csv
from matplotlib.colors import LinearSegmentedColormap

OUT = REPO + '/report/figures'
BLUE, ORANGE, AQUA, VIOLET, INK, GREY = (
    '#2a78d6',
    '#d9561f',
    '#14966b',
    '#7a4fc4',
    '#1a1a19',
    '#85847f',
)
plt.rcParams.update(
    {
        'font.family': 'sans-serif',
        'font.sans-serif': ['Liberation Sans', 'Arial'],
        'mathtext.fontset': 'stixsans',
        'font.size': 8.5,
        'axes.spines.top': False,
        'axes.spines.right': False,
        'axes.edgecolor': GREY,
        'axes.grid': True,
        'grid.color': '#e6e5e0',
        'grid.linewidth': 0.6,
        'lines.linewidth': 1.4,
        'legend.frameon': False,
        'legend.fontsize': 8,
        'savefig.bbox': 'tight',
        'axes.axisbelow': True,
        'axes.titlesize': 9,
        'axes.labelsize': 8.5,
        'pdf.fonttype': 42,
    }
)
J = lambda f: json.load(open(f'{REPO}/{f}'))
res = lambda n: J(f'03_optimisation/results/{n}.json')
final = lambda H: H['evals'][H['iters'][-1]['i']]


def save(f, n, **k):
    f.savefig(f'{OUT}/{n}.pdf', **k)
    plt.close(f)
    print(n, flush=True)


def hist(fn):
    h = list(csv.reader(open(fn), skipinitialspace=True))
    k = [c.strip().strip('"').strip() for c in h[0]]
    return {n: np.array([float(r[i]) for r in h[1:]]) for i, n in enumerate(k) if n}


H2 = res('L2_n16')
O2 = a.run_path(final(H2)['dir'])
B2, B3, O3 = R + '/c2_L2', R + '/L3_baseline/run1', R + '/L3_optimised/run1'


def up(s):
    n = s['nle']
    return s['x'][n:], n


def field(ax, p, lim, lev=np.linspace(0, 1.4, 57), key='M', lines=True):
    f = load(p)
    I = f['I']
    X, Y, Z = f['X'][I, 0], f['X'][I, 1], f[key][I]
    c = ax.contourf(X, Y, Z, lev, cmap='turbo' if key == 'M' else 'viridis', extend='both')
    for q in getattr(c, 'collections', []):
        q.set_rasterized(True)
    c.set_rasterized(True)
    if lines:
        ax.contour(X, Y, Z, np.arange(0.1, 1.4, 0.05), colors='k', linewidths=0.18, alpha=0.6)
        ax.contour(X, Y, Z, [1.0], colors='w', linewidths=1.3)
    N, J_, w = shape(len(f['X']))
    s = I[0, w : N - w]
    ax.fill(f['X'][s, 0], f['X'][s, 1], fc='white', ec='k', lw=0.6, zorder=5)
    ax.set_xlim(lim[:2])
    ax.set_ylim(lim[2:])
    ax.set_aspect('equal')
    ax.grid(False)
    return c


def f_cover():
    f = load(O3)
    I = f['I']
    fig = plt.figure(figsize=(8.27, 11.69))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.axis('off')
    cm = LinearSegmentedColormap.from_list(
        'c',
        [
            '#050b1e',
            '#0a1f4d',
            '#0f4c8f',
            '#1697c4',
            '#5fd3c6',
            '#f3e37c',
            '#f4943b',
            '#d63a26',
            '#7e0f1f',
        ],
    )
    th = np.radians(24)
    c_, s_ = np.cos(th), np.sin(th)
    X, Y = f['X'][I, 0], f['X'][I, 1]
    Xr, Yr = c_ * X + s_ * Y, -s_ * X + c_ * Y
    q = ax.contourf(Xr, Yr, f['M'][I], np.linspace(0.2, 1.35, 90), cmap=cm, extend='both')
    q.set_rasterized(True)
    ax.contour(
        Xr, Yr, f['M'][I], np.arange(0.3, 1.4, 0.04), colors='white', linewidths=0.35, alpha=0.35
    )
    N, J_, w = shape(len(f['X']))
    s = I[0, w : N - w]
    ax.fill(
        c_ * f['X'][s, 0] + s_ * f['X'][s, 1],
        -s_ * f['X'][s, 0] + c_ * f['X'][s, 1],
        fc='#0b0f1a',
        ec='white',
        lw=1.1,
        zorder=5,
    )
    H = 1.62
    W_ = H * 8.27 / 11.69
    ax.set_xlim(-0.12, -0.12 + W_)
    ax.set_ylim(-0.72, -0.72 + H)
    fig.savefig(
        OUT + '/titlepic.jpg', dpi=170, bbox_inches=None, pad_inches=0, pil_kwargs=dict(quality=88)
    )
    plt.close(fig)
    print('cover')


def f_transonic():
    f, ax = plt.subplots(figsize=(5.2, 3.1))
    c = field(ax, B3, (-0.25, 1.25, -0.4, 0.75))
    cb = f.colorbar(c, ax=ax, ticks=np.arange(0, 1.41, 0.2), shrink=0.85)
    cb.set_label('Local Mach number')
    kw = dict(
        fontsize=8,
        color='k',
        bbox=dict(fc='white', ec='none', alpha=0.85, pad=1.5),
        arrowprops=dict(arrowstyle='-', lw=0.8),
        zorder=9,
    )
    ax.annotate('Sonic line', (0.27, 0.425), (-0.17, 0.62), **kw)
    ax.annotate('Shock', (0.575, 0.25), (0.8, 0.5), **kw)
    ax.annotate('Thickened\nboundary layer', (0.8, 0.055), (0.72, 0.24), **kw)
    ax.text(0.33, 0.2, 'Supersonic pocket', fontsize=8, ha='center', color='w', zorder=9)
    ax.set_xlabel('$x/c$')
    ax.set_ylabel('$y/c$')
    save(f, 'transonic-flow', dpi=300)


def f_mesh():
    G = np.load(a.W + '/mesh/grid_L3.npy')[::4, ::4]
    f, ax = plt.subplots(1, 3, figsize=(7.2, 2.5))
    for x, l, t in zip(
        ax,
        [(-65, 65, -65, 65), (-0.3, 1.4, -0.8, 0.8), (0.96, 1.04, -0.035, 0.035)],
        ['Complete domain', 'Aerofoil', 'Trailing edge'],
    ):
        x.plot(G[..., 0], G[..., 1], color=INK, lw=0.2)
        x.plot(G[..., 0].T, G[..., 1].T, color=INK, lw=0.2)
        x.set_xlim(l[:2])
        x.set_ylim(l[2:])
        x.set_title(t)
        x.grid(False)
        x.set_xlabel('$x/c$')
    ax[0].set_ylabel('$y/c$')
    f.tight_layout()
    save(f, 'mesh')


def f_yplus():
    f, ax = plt.subplots(1, 2, figsize=(7, 2.4))
    for L, c in (('L1', AQUA), ('L2', BLUE), ('L3', ORANGE)):
        s = surf(f'{R}/c6_{L}')
        n = s['nle']
        ax[0].plot(s['x'][n:], abs(s['yp'][n:]), color=c, label=L)
        ax[1].plot(s['x'][n:], 1e3 * s['cf'][n:], color=c, label=L)
    ax[0].axhline(1, color=GREY, lw=0.8, ls='--')
    ax[0].set_ylabel('$y^+$ of the first node')
    ax[1].set_ylabel(r'$C_f\times10^3$')
    ax[0].legend()
    [x.set_xlabel('$x/c$') for x in ax]
    ax[1].set_ylim(-1, 9)
    f.tight_layout()
    save(f, 'yplus')


def f_ffd():
    d = np.array(final(H2)['d'])
    x0, x1, y0, y1 = a.BOX
    L, _, X = a.read_mesh(a.W + '/mesh/rae2822_L2.su2')
    P = X[a.wall_nodes(L)]
    Q = P.copy()
    Q[:, 1] += d @ a.ffd_basis(P, 9)
    f, ax = plt.subplots(figsize=(6.6, 2.7))
    cx = np.linspace(x0, x1, 10)
    lo = np.r_[0, d[:8], 0] + y0
    hi = np.r_[0, d[8:], 0] + y1
    for z in (y0, y1):
        ax.plot(cx, np.full(10, z), 'o--', color=GREY, mfc='white', ms=4.5, lw=0.8)
    ax.plot(cx, lo, 's-', color=ORANGE, ms=4, lw=0.9)
    ax.plot(cx, hi, 's-', color=ORANGE, ms=4, lw=0.9)
    [ax.plot([u, u], [p, q], color=ORANGE, lw=0.6, alpha=0.6) for u, p, q in zip(cx, lo, hi)]
    ax.plot(P[:, 0], P[:, 1], '--', color=INK, label='RAE 2822')
    ax.plot(Q[:, 0], Q[:, 1], color=ORANGE, label='Optimised')
    for i in range(1, 9):
        ax.text(cx[i], y0 - 0.034, f'$d_{{{i-1}}}$', ha='center', fontsize=7.5, color=INK)
        ax.text(cx[i], y1 + 0.022, f'$d_{{{i+7}}}$', ha='center', fontsize=7.5, color=INK)
    ax.set_ylim(-0.108, 0.105)
    ax.set_xlabel('$x/c$')
    ax.set_ylabel('$y/c$')
    ax.legend(loc='center', ncol=2)
    save(f, 'ffd-box')


def f_residuals():
    f, ax = plt.subplots(1, 3, figsize=(7.2, 2.4))
    for L, c in (('L1', AQUA), ('L2', BLUE), ('L3', ORANGE)):
        h = hist(f'{R}/c6_{L}/history.csv')
        ax[0].plot(h['Inner_Iter'], h['rms[Rho]'], color=c, label=L)
        ax[1].plot(h['Inner_Iter'], h['rms[nu]'], color=c)
        ax[2].plot(h['Inner_Iter'], 1e4 * h['CD'], color=c)
    ax[0].set_title(r'Density residual, $\log_{10}$')
    ax[1].set_title(r'Turbulence residual, $\log_{10}$')
    ax[2].set_title('$C_d$ (counts)')
    ax[2].set_ylim(115, 160)
    [x.set_xlabel('Iteration') for x in ax]
    ax[0].legend()
    f.tight_layout()
    save(f, 'residuals')


def f_gci():
    from gci import gci

    f, ax = plt.subplots(1, 2, figsize=(7, 2.5))
    q = [a.result(f'{R}/c6_{L}') for L in ('L1', 'L2', 'L3')]
    b = [a.result(R + '/c2_L1')['CD'], a.result(R + '/c2_L2')['CD'], res('L3_baseline')['CD']]
    for x, v, t in (
        (ax[0], [z['CD'] for z in q], 'Case 6, fixed incidence'),
        (ax[1], b, 'Case 2 baseline, fixed lift'),
    ):
        G = gci(v[2], v[1], v[0])
        h = np.array([4, 2, 1.0])
        hh = np.linspace(0, 4, 100)
        x.plot(
            hh,
            1e4 * (G['ext'] + (v[2] - G['ext']) * hh ** G['p']),
            '--',
            color=GREY,
            label=f"Fit, $p={G['p']:.2f}$",
        )
        x.plot(h, 1e4 * np.array(v), 'o', color=BLUE, label='SU2')
        x.plot(0, 1e4 * G['ext'], 'D', color=ORANGE, label='Extrapolated', clip_on=False)
        x.set_title(t)
        x.set_xlabel('Relative cell size $h/h_\\mathrm{L3}$')
        x.set_ylabel('$C_d$ (counts)')
        x.legend()
        x.set_xlim(left=-0.1)
    f.tight_layout()
    save(f, 'grid-convergence')


def exp6():
    t = open(REPO + '/data/agard_case6_cp_nasa.gen').read().split('103\n')[1].split('\n')[:103]
    return np.array([[float(v) for v in l.split()] for l in t]).T


def f_cp6():
    f, ax = plt.subplots(1, 2, figsize=(7.2, 3.1), gridspec_kw=dict(width_ratios=[1.7, 1]))
    x, y = exp6()
    for k in (0, 1):
        ax[k].plot(x, y, 'o', mfc='none', mec=INK, ms=4, mew=0.8, label='Experiment')
        for L, c, s in (('L1', AQUA, ':'), ('L2', BLUE, '--'), ('L3', ORANGE, '-')):
            P, cp = a.surface_cp(f'{R}/c6_{L}')
            ax[k].plot(P[:, 0], -cp, s, color=c, label=f'SU2, {L}')
        ax[k].set_xlabel('$x/c$')
    ax[0].set_ylabel('$-C_p$')
    ax[0].legend(loc='lower center')
    ax[1].set_xlim(0.42, 0.68)
    ax[1].set_ylim(0.35, 1.32)
    ax[1].set_title('Shock region')
    f.tight_layout()
    save(f, 'cp-case6')


def f_gradients():
    d = J('02_gradient_check/gradcheck_L1.json')
    f, ax = plt.subplots(1, 3, figsize=(7.2, 2.5))
    F = [q for q in d['fd'] if q['h'] == 5e-4]
    for x, k, t, s in ((ax[0], 'cd', r'd$C_d$/d$d_k$', 1), (ax[1], 'cm', r'd$C_m$/d$d_k$', -1)):
        x.bar(range(16), s * np.array(d['adj'][k]), color=BLUE, width=0.65, label='Adjoint')
        x.plot(
            [q['dv'] for q in F],
            [s * q[k] for q in F],
            'o',
            mfc='none',
            mec=INK,
            ms=5,
            label='Central difference',
        )
        x.set_title(t + ' at fixed lift')
        x.set_xlabel('Design variable $k$')
    ax[1].set_ylim(-1.75, 0.4)
    ax[1].legend(fontsize=7.5, loc='lower left')
    for v, c in ((2, BLUE), (10, ORANGE), (13, AQUA)):
        q = [z for z in d['fd'] if z['dv'] == v]
        ax[2].loglog(
            [z['h'] for z in q],
            [100 * abs(z['cd'] / d['adj']['cd'][v] - 1) for z in q],
            'o-',
            color=c,
            label=f'$k={v}$',
            ms=4,
        )
    ax[2].set_title(r'Mismatch in d$C_d$ (%)')
    ax[2].set_xlabel('Step $h/c$')
    ax[2].legend(fontsize=7.5)
    ax[2].set_ylim(0.04, 1)
    ax[2].set_xticks([2e-4, 5e-4, 1e-3], ['0.0002', '0.0005', '0.001'])
    ax[2].set_xticks([], minor=True)
    ax[2].set_yticks([0.1, 1], ['0.1', '1'])
    ax[2].set_yticks([], minor=True)
    f.tight_layout()
    save(f, 'gradients')


def f_contours():
    f, ax = plt.subplots(1, 2, figsize=(7.3, 2.9), sharey=True, layout='constrained')
    for x, p, t in ((ax[0], B3, 'RAE 2822'), (ax[1], O3, 'Optimised')):
        c = field(x, p, (-0.2, 1.2, -0.35, 0.75))
        x.set_title(t)
        x.set_xlabel('$x/c$')
    ax[0].set_ylabel('$y/c$')
    cb = f.colorbar(c, ax=ax, ticks=np.arange(0, 1.41, 0.2), shrink=0.9)
    cb.set_label('Local Mach number')
    save(f, 'mach-contours', dpi=300)


def f_history():
    A, B = res('L1_n16'), H2
    f, ax = plt.subplots(1, 2, figsize=(7.2, 2.6))
    n = len(A['iters'])
    ca, cb = [A['evals'][0]] + A['iters'], [B['evals'][0]] + B['iters']
    for x, k, s in ((ax[0], 'CD', 1e4), (ax[1], 'CMZ', -1)):
        x.plot(
            range(n + 1), [s * q[k] for q in ca], 'o-', ms=3, color=BLUE, label='Stage 1, mesh L1'
        )
        x.plot(
            [n + i for i in range(len(cb))],
            [s * q[k] for q in cb],
            's-',
            ms=3,
            color=ORANGE,
            label='Stage 2, mesh L2',
        )
        x.set_xlabel('SLSQP iteration')
    b2 = 1e4 * a.result(B2)['CD']
    ax[0].axhline(b2, color=GREY, ls='--', lw=1)
    ax[0].text(n + len(cb) - 1, b2 + 2, 'Baseline on L2', ha='right', fontsize=8, color=GREY)
    ax[0].set_ylabel('$C_d$ (counts)')
    ax[0].legend(loc='center right')
    ax[1].axhline(-0.092, color=INK, lw=1)
    ax[1].text(n + len(cb) - 1, -0.09195, 'limit', fontsize=8, va='bottom', ha='right')
    ax[1].set_ylabel('$C_m$')
    f.tight_layout()
    save(f, 'history')


def f_evolution():
    A = res('L1_n16')
    f, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
    cm = plt.get_cmap('viridis')
    seq = [('Baseline', a.run_path(A['evals'][0]['dir']), INK, '--')] + [
        (f'Iteration {k}', a.run_path(A['evals'][A['iters'][k - 1]['i']]['dir']), c, '-')
        for k, c in ((1, '#7fb2ee'), (2, BLUE), (10, AQUA), (19, ORANGE))
    ]
    for l, p, c, s in seq:
        P, cp = a.surface_cp(p)
        n = len(P) // 2
        ax[0].plot(P[n:, 0], -cp[n:], s, color=c, label=l)
        ax[1].plot(P[:, 0], P[:, 1], s, color=c, lw=1.1)
    ax[0].set_ylabel('$-C_p$, upper surface')
    ax[1].set_ylabel('$y/c$')
    ax[0].legend(fontsize=7.5)
    [x.set_xlabel('$x/c$') for x in ax]
    f.tight_layout()
    save(f, 'evolution')


def f_instability():
    f, ax = plt.subplots(1, 3, figsize=(7.2, 2.5))
    h = J('03_optimisation/results/instability_flow.json')
    g = np.array(J('03_optimisation/results/adjoint_plain_log.json'))
    L = J('03_optimisation/results/adjoint_anderson_log.json')
    for p, c, l in (
        (a.run_path(H2['evals'][0]['dir']), BLUE, 'Start of stage 2'),
        (O2, ORANGE, 'Optimised'),
    ):
        P, cp = a.surface_cp(p)
        n = len(P) // 2
        ax[0].plot(P[n:, 0], -cp[n:], color=c, label=l)
    ax[0].set_xlim(0.3, 0.8)
    ax[0].set_ylim(0.2, 1.45)
    ax[0].legend(fontsize=7.5)
    ax[0].set_title('(a) $-C_p$, upper surface')
    ax[0].set_xlabel('$x/c$')
    ax[1].plot(h['Inner_Iter'], h['rms[Rho]'], color=BLUE)
    ax[1].set_title(r'(b) Flow residual at fixed $\alpha$')
    ax[1].set_xlabel('Iteration')
    ax[2].plot(g[:, 0], g[:, 1], 's-', ms=3, color=GREY, label='$C_d$ adjoint, plain')
    ax[2].plot(
        [q[0] for q in L],
        [q[1] for q in L],
        'o-',
        ms=3,
        color=ORANGE,
        label='Fixed lift + Anderson',
    )
    ax[2].set_ylim(-6.4, -2.4)
    ax[2].legend(fontsize=7.5)
    ax[2].set_title('(c) Adjoint residual')
    ax[2].set_xlabel('Iteration')
    f.tight_layout()
    save(f, 'instability')


def f_liftcurve():
    f, ax = plt.subplots(1, 2, figsize=(7, 2.7))
    for n, c, l, m in (
        ('base', INK, 'RAE 2822', 'o--'),
        ('start', BLUE, 'Start of stage 2', 's-'),
        ('opt', ORANGE, 'Optimised', '^-'),
    ):
        d = [q for q in J(f'04_offdesign/{n}_cl.json') if q['res'] < -6]
        ax[0].plot([q['AOA'] for q in d], [q['v'] for q in d], m, ms=3.5, color=c, label=l)
        ax[1].plot([1e4 * q['CD'] for q in d], [q['v'] for q in d], m, ms=3.5, color=c)
    ax[0].set_xlabel(r'$\alpha$ ($^\circ$)')
    ax[1].set_xlabel('$C_d$ (counts)')
    [x.set_ylabel('$C_l$') for x in ax]
    [x.axhline(0.824, color=GREY, lw=0.8, ls=':') for x in ax]
    ax[0].legend()
    f.tight_layout()
    save(f, 'lift-curves')


def f_shape():
    f, ax = plt.subplots(
        2, 1, figsize=(5.6, 5), gridspec_kw=dict(height_ratios=[2, 1]), sharex=True
    )
    for p, c, l, s in ((B2, INK, 'RAE 2822', '--'), (O2, ORANGE, 'Optimised', '-')):
        P, cp = a.surface_cp(p)
        ax[0].plot(P[:, 0], -cp, s, color=c, label=l)
        ax[1].plot(P[:, 0], P[:, 1], s, color=c)
    M = 0.734
    cs = 2 / (1.4 * M * M) * (((2 + 0.4 * M * M) / 2.4) ** 3.5 - 1)
    ax[0].axhline(-cs, color=GREY, lw=0.8)
    ax[0].text(1, -cs + 0.03, '$C_p^*$ (sonic)', fontsize=8, color=GREY, ha='right')
    ax[0].set_ylabel('$-C_p$')
    ax[0].legend()
    ax[1].set_ylabel('$y/c$')
    ax[1].set_xlabel('$x/c$')
    f.tight_layout()
    save(f, 'shape-cp')


def tc(p):
    s = surf(p)
    n = s['nle']
    x = np.linspace(0, 1, 400) ** 1.0
    lo = np.interp(x, s['x'][: n + 1][::-1], s['y'][: n + 1][::-1])
    u = np.interp(x, s['x'][n:], s['y'][n:])
    return x, u - lo, 0.5 * (u + lo)


def f_geometry():
    f, ax = plt.subplots(1, 3, figsize=(7.2, 2.4))
    for p, c, l, s in ((B2, INK, 'RAE 2822', '--'), (O2, ORANGE, 'Optimised', '-')):
        x, t, m = tc(p)
        ax[0].plot(x, 100 * t, s, color=c, label=l)
        ax[1].plot(x, 100 * m, s, color=c)
    S, T = surf(B2), surf(O2)
    n = S['nle']
    ax[2].plot(S['x'][n:], 1e3 * (T['y'] - S['y'])[n:], color=BLUE, label='Upper')
    ax[2].plot(S['x'][: n + 1], 1e3 * (T['y'] - S['y'])[: n + 1], color=AQUA, label='Lower')
    ax[0].set_title('Thickness (% chord)')
    ax[1].set_title('Camber line (% chord)')
    ax[2].set_title(r'Vertical change ($10^{-3}c$)')
    ax[0].legend(loc='lower center', fontsize=7)
    ax[2].set_ylim(-6.5, 6.8)
    ax[2].legend(loc='upper center', ncol=2, fontsize=7)
    [x.set_xlabel('$x/c$') for x in ax]
    f.tight_layout()
    save(f, 'geometry')


def f_cf():
    f, ax = plt.subplots(1, 2, figsize=(7.2, 2.5), gridspec_kw=dict(width_ratios=[1.5, 1]))
    for p, c, l, s in ((B3, INK, 'RAE 2822', '--'), (O3, ORANGE, 'Optimised', '-')):
        q = surf(p)
        n = q['nle']
        ax[0].plot(q['x'][n:], 1e3 * q['cf'][n:], s, color=c, label=l)
    ax[0].axhline(0, color=GREY, lw=0.8)
    ax[0].set_ylim(-1, 8)
    ax[0].set_ylabel(r'$C_f\times10^3$, upper surface')
    ax[0].set_xlabel('$x/c$')
    ax[0].legend()
    y = 0
    lab = []
    for l, p in (
        ('L2 RAE 2822', B2),
        ('L2 optimised', O2),
        ('L3 RAE 2822', B3),
        ('L3 optimised', O3),
    ):
        q = surf(p)
        ax[1].barh(y, 1e4 * q['cdp'], color=BLUE, height=0.62, label='Pressure' if y == 0 else None)
        ax[1].barh(
            y,
            1e4 * (q['cd'] - q['cdp']),
            left=1e4 * q['cdp'] + 1,
            color='#9fc5f3',
            height=0.62,
            label='Friction' if y == 0 else None,
        )
        ax[1].text(5, y, f"{1e4*q['cdp']:.0f}", va='center', color='white', fontsize=8)
        ax[1].text(
            1e4 * q['cdp'] + 6,
            y,
            f"{1e4*(q['cd']-q['cdp']):.0f}",
            va='center',
            fontsize=8,
            color=INK,
        )
        lab.append(l)
        y += 1
    ax[1].set_yticks(range(4), lab)
    ax[1].invert_yaxis()
    ax[1].grid(axis='y', visible=False)
    ax[1].set_xlabel('$C_d$ (counts)')
    ax[1].legend(loc='upper center', bbox_to_anchor=(0.5, 1.2), ncol=2)
    f.tight_layout()
    save(f, 'friction-breakdown')


def f_cpl3():
    f, ax = plt.subplots(figsize=(4.6, 2.8))
    for p, c, s, l in ((O2, BLUE, '--', 'L2'), (O3, ORANGE, '-', 'L3')):
        P, cp = a.surface_cp(p)
        ax.plot(P[:, 0], -cp, s, color=c, label=f'Optimised, {l}')
    ax.set_xlabel('$x/c$')
    ax.set_ylabel('$-C_p$')
    ax.legend()
    save(f, 'cp-fine')


def f_dvs():
    f, ax = plt.subplots(1, 2, figsize=(7.2, 2.6))
    for n, c, k in (('L1_n8', AQUA, 8), ('L1_n16', BLUE, 16), ('L1_n24', ORANGE, 24)):
        H = res(n)
        q = [H['evals'][0]] + H['iters']
        ax[0].plot(
            range(len(q)), [1e4 * z['CD'] for z in q], 'o-', ms=3, color=c, label=f'{k} variables'
        )
        P, cp = a.surface_cp(a.run_path(final(H)['dir']))
        ax[1].plot(P[:, 0], -cp, color=c)
    ax[0].set_ylim(136, 160)
    ax[0].set_xlabel('SLSQP iteration')
    ax[0].set_ylabel('$C_d$ (counts), mesh L1')
    ax[0].legend()
    ax[1].set_xlabel('$x/c$')
    ax[1].set_ylabel('$-C_p$')
    f.tight_layout()
    save(f, 'dv-study')


def f_sweep():
    f, ax = plt.subplots(1, 2, figsize=(7.2, 2.7))
    for n, c, l, s in (
        ('base', INK, 'RAE 2822', 'o--'),
        ('opt', ORANGE, 'Single-point design', 's-'),
        ('multi', BLUE, 'Three-point design', '^-'),
    ):
        d = [q for q in J(f'04_offdesign/{n}_mach.json') if q['res'] < -6.5]
        ax[0].plot([q['v'] for q in d], [1e4 * q['CD'] for q in d], s, ms=4, color=c, label=l)
        ax[1].plot([q['v'] for q in d], [-q['CMZ'] for q in d], s, ms=4, color=c)
    [x.axvline(0.734, color=GREY, lw=0.8, ls=':') for x in ax]
    [x.set_xlabel('Mach number') for x in ax]
    ax[0].set_ylabel('$C_d$ (counts)')
    ax[1].set_ylabel('$C_m$')
    ax[0].legend()
    f.tight_layout()
    save(f, 'mach-sweep')


def f_offcontours():
    f, ax = plt.subplots(1, 3, figsize=(7.4, 2.35), sharey=True, layout='constrained')
    for x, m in zip(ax, ('0.7000', '0.7200', '0.7400')):
        c = field(x, f'{R}/sw_opt/mach{m}', (-0.2, 1.2, -0.3, 0.75))
        x.set_title(f'$M={float(m):.2f}$')
        x.set_xlabel('$x/c$')
    ax[0].set_ylabel('$y/c$')
    cb = f.colorbar(c, ax=ax, ticks=np.arange(0, 1.41, 0.2), shrink=0.9)
    cb.set_label('Local Mach number')
    save(f, 'offdesign-contours', dpi=300)


def f_offcp():
    f, ax = plt.subplots(1, 2, figsize=(7.2, 2.7), sharey=True)
    for x, n, t in (
        (ax[0], 'sw_opt', 'Single-point design'),
        (ax[1], 'sw_multi', 'Three-point design'),
    ):
        for m, c, l in (
            ('0.7000', AQUA, '-.'),
            ('0.7200', BLUE, '--'),
            ('0.7340', ORANGE, '-'),
            ('0.7400', GREY, ':'),
        ):
            P, cp = a.surface_cp(f'{R}/{n}/mach{m}')
            k = len(P) // 2
            x.plot(P[k:, 0], -cp[k:], l, color=c, label=f'$M={float(m):.3f}$')
        x.set_title(t)
        x.set_xlabel('$x/c$')
    ax[0].set_ylabel('$-C_p$, upper surface')
    ax[0].set_ylim(-0.3, 1.8)
    ax[0].legend()
    f.tight_layout()
    save(f, 'offdesign-cp')


def f_adjoint():
    p = R + '/opt_L1_n24/e000'
    f = load(p)
    I = f['I']
    X, Y = f['X'][I, 0], f['X'][I, 1]
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.1), sharey=True)
    near = (abs(f['X'][:, 0] - 0.5) < 1) & (abs(f['X'][:, 1]) < 1)
    N, J_, w = shape(len(f['X']))
    s = I[0, w : N - w]
    for x, n, t in zip(ax, ('JD', 'JM'), ('Drag', 'Pitching moment')):
        k, D = a.read_restart(f'{p}/adj_{n}_custom.dat')
        Z = D[:, k.index('Adjoint_Density')]
        Z = Z / np.percentile(abs(Z[near]), 97) * (1 if n == 'JD' else -1)
        c = x.contourf(X, Y, Z[I], np.linspace(-1, 1, 41), cmap='RdBu_r', extend='both')
        c.set_rasterized(True)
        x.contour(X, Y, f['M'][I], [1.0], colors='k', linewidths=1)
        x.fill(f['X'][s, 0], f['X'][s, 1], fc='white', ec='k', lw=0.6, zorder=5)
        x.set_xlim(-0.5, 1.4)
        x.set_ylim(-0.6, 0.9)
        x.set_aspect('equal')
        x.grid(False)
        x.set_title(t)
        x.set_xlabel('$x/c$')
    ax[0].set_ylabel('$y/c$')
    cb = fig.colorbar(c, ax=ax, ticks=[-1, -0.5, 0, 0.5, 1], shrink=0.85)
    cb.set_label('Normalised adjoint variable')
    save(fig, 'adjoint-field', dpi=300)


if __name__ == '__main__':
    for n in sys.argv[1:] or [k[2:] for k in list(globals()) if k.startswith('f_')]:
        globals()['f_' + n]()
