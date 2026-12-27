#!/usr/bin/env python3
"""Grid convergence index on three nested meshes (r=2), after Celik et al. (2008)."""

import sys, os, json
import numpy as np

sys.path.insert(
    0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '03_optimisation')
)
import adoptlib as a


def gci(f1, f2, f3, r=2.0, Fs=1.25):
    e21, e32 = f2 - f1, f3 - f2
    if e21 == 0 or e32 / e21 <= 0:
        return dict(p=float('nan'), ext=float('nan'), gci=float('nan'), note='oscillatory')
    p = abs(np.log(abs(e32 / e21))) / np.log(r)
    ext = (r**p * f1 - f2) / (r**p - 1)
    return dict(p=p, ext=ext, gci=100 * Fs * abs(e21 / f1) / (r**p - 1), R=e21 / e32)


if __name__ == '__main__':
    out = {}
    for case in sys.argv[1:]:
        R = {L: a.result(f'{a.W}/runs/{case}_{L}') for L in ('L1', 'L2', 'L3')}
        out[case] = dict(
            runs=R,
            gci={k: gci(R['L3'][k], R['L2'][k], R['L1'][k]) for k in ('CD', 'CL', 'CMZ', 'AOA')},
        )
        print(case)
        [print(' ', L, {k: round(v, 7) for k, v in R[L].items()}) for L in R]
        [print('  ', k, v) for k, v in out[case]['gci'].items()]
    json.dump(
        out,
        open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'gci.json'), 'w'),
        indent=1,
    )
