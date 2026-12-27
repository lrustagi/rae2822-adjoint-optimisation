#!/usr/bin/env python3
"""Builds runs.csv from every flow run directory under $W/runs."""

import os, sys, csv, glob, re, time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE + '/../03_optimisation')
import adoptlib as a

rows = []
for h in glob.glob(a.W + '/runs/**/history.csv', recursive=True):
    p = os.path.dirname(h)
    try:
        r = a.result(p)
    except Exception:
        continue
    c = open(p + '/run.cfg').read()
    g = lambda k: (re.search(rf'(?m)^{k}= *(.*)$', c) or [None, ''])[1].strip()
    rows.append(
        [
            time.strftime('%Y-%m-%d %H:%M', time.localtime(os.path.getmtime(h))),
            os.path.relpath(p, a.W + '/runs'),
            g('MACH_NUMBER'),
            'Cl ' + g('TARGET_CL') if g('FIXED_CL_MODE') == 'YES' else 'alpha ' + g('AOA'),
            r['it'],
            round(r['res'], 2),
            f"{r['CL']:.5f}",
            f"{1e4*r['CD']:.3f}",
            f"{-r['CMZ']:.5f}",
            f"{r['AOA']:.4f}",
            'converged' if r['res'] < -6.5 else 'NOT converged',
        ]
    )
rows.sort()
w = csv.writer(open(HERE + '/../runs.csv', 'w'))
w.writerow(
    'finished,run,mach,condition,iterations,log10_res,cl,cd_counts,cm,alpha_deg,status'.split(',')
)
w.writerows(rows)
print(len(rows))
