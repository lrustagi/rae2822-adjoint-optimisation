# Decision log

| # | Decision | Why | Alternatives rejected |
|---|---|---|---|
| 1 | Case 6 at M 0.729, alpha 2.31 deg | Wall-corrected free-air values used by NASA/NPARC | 0.725 / 2.92 deg are tunnel settings |
| 2 | Own hyperbolic C-mesh generator | Exactly nested levels give a clean GCI | Tutorial mesh (single level); Gmsh transfinite blocks |
| 3 | Wake wall spacing grows as 1+(x/1.5)^2 | Constant spacing gave aspect ratios ~1e6 and the SA equation diverged on L2 | Linear growth from the TE swept the TE line cluster across the shock |
| 4 | CFL cap 1000 with 20 linear iterations (100 on L3) | 5300 -> 778 iterations on L2; L3's SA residual is only stable at 100 | CFL 100 everywhere |
| 5 | Own Bernstein FFD | SU2_DEF's point inversion did not converge for the rectangular box | More FFD iterations (did not help) |
| 6 | Finite-element mesh motion with a direct solver | Linear, exact, about 1 s; gives mesh modes for exact projection | SU2_DEF iterative elasticity (needs >1000 Krylov vectors) |
| 7 | Add the explicit force-projection term to Sens_AoA | SU2 uses the untracked config angle; sign of dCd/dalpha was wrong without it | None: confirmed by finite differences |
| 8 | Adjoint at CFL 100, 30 linear iterations | At CFL 400 the linear solver stalled and returned near-zero lift adjoints without an error | CFL 200/60 its (floors at -5.25) |
| 9 | Reject any adjoint with residual above -5.5 | A stalled or diverging adjoint must stop the run | Trusting the exit code |
| 10 | Fixed-lift adjoint of J - c Cl, plus Anderson acceleration | Flow is unstable at fixed alpha near the stage-2 start | Lower/higher CFL, quasi-Newton option, one-mode extrapolation |
| 11 | Freeze first and last FFD columns | Removes the redundancy with alpha; holds LE and TE to within 0.0002 c | Free LE/TE |
| 12 | Stop L2 optimisation after 6 iterations | < 0.2 counts gained in the last three | Running to SLSQP tolerance |
| 13 | L3 check at fixed alpha, interpolated to Cl 0.824 | The lift controller limit-cycled on L3 | Slower controller |
| 14 | Drop M 0.76 (both) and M 0.75 (baseline) from the sweep | No steady solution at this lift | Reporting averaged values |
