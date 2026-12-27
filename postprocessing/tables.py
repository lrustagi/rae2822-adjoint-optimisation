#!/usr/bin/env python3
"""Generated tables of the TU Delft style report (report/tables)."""

from fieldlib import *
from gci import gci

T = REPO + '/report/tables'
pct = lambda x: f'{x:+.2f}'.replace('+0.00', '0.00').replace('-0.00', '0.00')
J = lambda f: json.load(open(f'{REPO}/{f}'))
w = lambda n, s: open(f'{T}/{n}.tex', 'w').write(s)
c = lambda x, n=1: f'{1e4*x:.{n}f}'
H = J('03_optimisation/results/L2_n16.json')
A = J('03_optimisation/results/L1_n16.json')
o2 = H['evals'][H['iters'][-1]['i']]
b1, b2 = a.result(R + '/c2_L1'), a.result(R + '/c2_L2')
b3, o3 = J('03_optimisation/results/L3_baseline.json'), J(
    '03_optimisation/results/L3_optimised.json'
)
g = J('02_gradient_check/gradcheck_L1.json')
s = ''
for q in sorted([q for q in g['fd'] if q['h'] == 5e-4], key=lambda q: q['dv']):
    k = q['dv']
    ad, am = g['adj']['cd'][k], g['adj']['cm'][k]
    s += f"$d_{{{k}}}$ & ${ad:.5f}$ & ${q['cd']:.5f}$ & ${pct(100 * (q['cd'] / ad - 1))}$ & ${-am:.5f}$ & ${-q['cm']:.5f}$ & ${pct(100 * (q['cm'] / am - 1))}$ \\\\\n"
w('gradients', s)
s = f"0 & L1 & {c(b1['CD'],2)} & ${-b1['CMZ']:.4f}$ & {b1['AOA']:.3f} & 1.0000 \\\\\n"
for i, q in enumerate(A['iters']):
    s += f"{i+1} & L1 & {c(q['CD'],2)} & ${-q['CMZ']:.4f}$ & {q['AOA']:.3f} & {q['area']/A['A0']:.4f} \\\\\n"
q = H['evals'][0]
s += f"\\hline\n19 & L2 & {c(q['CD'],2)} & ${-q['CMZ']:.4f}$ & {q['AOA']:.3f} & {q['area']/H['A0']:.4f} \\\\\n"
for i, q in enumerate(H['iters']):
    s += f"{20+i} & L2 & {c(q['CD'],2)} & ${-q['CMZ']:.4f}$ & {q['AOA']:.3f} & {q['area']/H['A0']:.4f} \\\\\n"
w('history', s)
S = {n: {r['v']: r for r in J(f'04_offdesign/{n}_mach.json')} for n in ('base', 'opt', 'multi')}
f = lambda r: (
    f"{c(r['CD'])} & ${-r['CMZ']:.4f}$ & {r['AOA']:.2f}" if r['res'] < -6.5 else '-- & -- & --'
)
w(
    'sweep-full',
    ''.join(
        f"{v:.3f} & " + ' & '.join(f(S[n][v]) for n in S) + ' \\\\\n' for v in sorted(S['base'])
    ),
)
d = lambda n, v: c(S[n][v]['CD']) if S[n][v]['res'] < -6.5 else '--'
w(
    'sweep',
    ''.join(f"{v:.3f} & " + ' & '.join(d(n, v) for n in S) + ' \\\\\n' for v in sorted(S['base'])),
)
s = ''
for l, m, p in (
    ('L2', 'RAE 2822', R + '/c2_L2'),
    ('L2', 'Optimised', a.run_path(o2['dir'])),
    ('L3', 'RAE 2822', R + '/L3_baseline/run1'),
    ('L3', 'Optimised', R + '/L3_optimised/run1'),
):
    q = surf(p)
    s += f"{l} & {m} & {q['cl']:.4f} & {c(q['cdp'])} & {c(q['cd']-q['cdp'])} & {c(q['cd'])} \\\\\n"
w('breakdown', s)
v = np.array(o2['d']) * 1e3
w(
    'design',
    'Lower row, $d_0$ to $d_7$ & '
    + ' & '.join(f'${x:.2f}$' for x in v[:8])
    + ' \\\\\nUpper row, $d_8$ to $d_{15}$ & '
    + ' & '.join(f'${x:.2f}$' for x in v[8:])
    + ' \\\\\n',
)
B, Q = (
    {q['v']: q for q in json.load(open(f'{REPO}/04_offdesign/{n}_cl.json'))}
    for n in ('base', 'opt')
)
w(
    'lift-sweep',
    ''.join(
        f"{v:.3f} & {1e4*B[v]['CD']:.1f} & {B[v]['AOA']:.3f}$^\\circ$ & {1e4*Q[v]['CD']:.1f} & {Q[v]['AOA']:.3f}$^\\circ$ & {1e4*(B[v]['CD']-Q[v]['CD']):.1f} \\\\\n"
        for v in sorted(B)
    ),
)
P = np.loadtxt(REPO + '/data/optimised_single_point.dat')
n = len(P) // 2
lo, up = P[: n + 1][::-1], P[n:]
x = np.r_[
    0,
    0.0025,
    0.005,
    0.01,
    0.015,
    0.02,
    0.03,
    0.04,
    0.05,
    0.075,
    0.1,
    0.125,
    0.15,
    0.175,
    np.arange(0.2, 0.951, 0.025),
    0.975,
    1,
]
R_ = [(t, np.interp(t, up[:, 0], up[:, 1]), np.interp(t, lo[:, 0], lo[:, 1])) for t in x]
h = (len(R_) + 1) // 2
s = ''
for i in range(h):
    s += (
        ' & '.join(
            f'{z[0]:.4f} & ${z[1]:.5f}$ & ${z[2]:.5f}$'
            for z in ([R_[i]] + ([R_[i + h]] if i + h < len(R_) else []))
        )
        + (' & & &' if i + h >= len(R_) else '')
        + ' \\\\\n'
    )
w('coordinates', s)
print(
    open(T + '/breakdown.tex').read(),
    open(T + '/gradients.tex').read(),
    open(T + '/history.tex').read()[-420:],
    len(R_),
)
