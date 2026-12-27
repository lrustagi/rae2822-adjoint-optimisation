#!/usr/bin/env python3
"""Stability of the stage-2 starting shape at fixed incidence (evaluation 0 of L2_n16).
Restarts the converged fixed-lift flow at constant alpha, and runs the standard drag adjoint without acceleration.
"""

import csv
import json
import os
import shutil

import numpy as np

import adoptlib as a

H = json.load(open(f'{a.HERE}/results/L2_n16.json'))
e = H['evals'][0]
src = a.run_path(e['dir'])

p = f'{a.RUNS}/stab'
os.makedirs(p, exist_ok=True)
shutil.copy(f'{src}/mesh.su2', p)
shutil.copy(f'{src}/restart_flow.dat', f'{p}/solution_flow.dat')
fixed = dict(FIXED_CL_MODE='NO', AOA=repr(e['AOA']), CFL_NUMBER=100, CFL_ADAPT='NO')
a.cfg_write(f'{a.HERE}/case2.cfg', f'{p}/run.cfg', ITER=1500, CONV_RESIDUAL_MINVAL=-13, **fixed)
a.sh(['mpirun', '-n', str(a.NP), 'SU2_CFD', 'run.cfg'], p, 'log')
rows = list(csv.reader(open(f'{p}/history.csv'), skipinitialspace=True))
names = [c.strip().strip('"').strip() for c in rows[0]]
keep = ['Inner_Iter', 'rms[Rho]', 'CL', 'CD']
data = {k: [float(r[names.index(k)]) for r in rows[1:]] for k in keep}
json.dump(data, open(f'{a.HERE}/results/instability_flow.json', 'w'))
n, res = np.array(data['Inner_Iter']), np.array(data['rms[Rho]'])
print('flow growth rate, decades per iteration:', np.polyfit(n[n > 600], res[n > 600], 1)[0])

q = f'{a.RUNS}/stab_adjoint'
os.makedirs(q, exist_ok=True)
for f in ('mesh.su2', 'restart_flow.dat'):
    shutil.copy(f'{src}/{f}', q)
a.cfg_write(
    f'{a.HERE}/case2.cfg',
    f'{q}/run.cfg',
    MATH_PROBLEM='DISCRETE_ADJOINT',
    SOLUTION_FILENAME='restart_flow',
    RESTART_SOL='NO',
    CONV_FILENAME='history',
    ITER=1500,
    CONV_FIELD='RMS_ADJ_DENSITY',
    CONV_RESIDUAL_MINVAL=-6,
    HISTORY_OUTPUT='(ITER, RMS_RES, SENSITIVITY)',
    SCREEN_OUTPUT='(INNER_ITER, RMS_ADJ_DENSITY, RMS_ADJ_NU_TILDE)',
    OUTPUT_FILES='(RESTART)',
    LINEAR_SOLVER_ITER=30,
    LINEAR_SOLVER_ERROR='1E-3',
    **fixed,
)
a.sh(['mpirun', '-n', str(a.NP), 'SU2_CFD_AD', 'run.cfg'], q, 'log')
rows = list(csv.reader(open(f'{q}/history.csv'), skipinitialspace=True))
names = [c.strip().strip('"').strip() for c in rows[0]]
i, j = names.index('Inner_Iter'), names.index('rms[A_Rho]')
log = [[int(float(r[i])), float(r[j])] for r in rows[1:]][::150]
json.dump(log, open(f'{a.HERE}/results/adjoint_plain_log.json', 'w'))
print('adjoint residual, first and last:', log[0], log[-1])
