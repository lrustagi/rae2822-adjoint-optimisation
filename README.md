# RAE 2822 adjoint shape optimisation

Drag minimisation of the RAE 2822 transonic aerofoil (AIAA ADODG benchmark Case 2) with RANS and the discrete adjoint method in SU2 8.5.

Mach 0.734, Re 6.5 million, lift coefficient fixed at 0.824, pitching moment coefficient not below -0.092, cross-sectional area not smaller than the baseline.

![RAE 2822 and optimised aerofoil](docs/shape-cp.png)

| Mesh | RAE 2822 | Optimised | Reduction |
|---|---|---|---|
| L2, 55 296 cells (used for the optimisation) | 203.4 counts | 118.6 counts | 84.8 counts, 41.7 % |
| L3, 221 184 cells (check) | 195.5 counts | 113.1 counts | 82.4 counts, 42.1 % |

The full report is [report/RAE2822-Optimisation-Report.pdf](report/RAE2822-Optimisation-Report.pdf).

## Limitations

- The drag still changes by 3.5 counts between the two finest meshes in the validation case.
- On the fine mesh the moment coefficient is -0.0925, just beyond the limit.
- The design is specific to its design point. Below about Mach 0.713 it has more drag than the RAE 2822.
- Between lift coefficients of 0.810 and 0.818 its lift curve turns back, so the flow is not unique at a fixed angle of attack.

## Structure

| Folder | Content |
|---|---|
| `data/` | Aerofoil coordinates and measured pressures of AGARD Case 6, coordinates of the optimised aerofoil |
| `meshes/` | Hyperbolic C-mesh generator |
| `01_validation/` | Comparison with experiment and mesh convergence |
| `02_gradient_check/` | Adjoint gradients against finite differences |
| `03_optimisation/` | Adjoint and mesh deformation layer, optimisation drivers, results |
| `04_offdesign/` | Mach and lift sweeps |
| `postprocessing/` | Figures, tables and analysis of the report |
| `tools/` | Restart interpolation and SU2 run script |
| `docs/` | Decision log |
| `report/` | LaTeX source and PDF of the report |

## Running it

Linux or WSL2 is required.

```bash
micromamba create -f environment.yml
micromamba activate su2
bash run_all.sh
```

`run_all.sh` contains the complete sequence of computations and takes about 16 hours on two cores. The steps were run one by one during the project; the script has not been run in one piece from an empty directory. Flow fields are written to `work/`, or to the directory given by the environment variable `W`. They are not part of the repository, and the scripts in `postprocessing/` need them.

## Authorship

Project idea, plan and direction: Likhit Rustagi. The code, the computations and the draft of the report were produced by Claude (Anthropic). Details are given in Appendix D of the report.

## Data sources

The experimental pressures are from the [NASA/NPARC validation archive](https://www.grc.nasa.gov/www/wind/valid/raetaf/raetaf.html) (originally AGARD AR-138). They and the aerofoil coordinates were taken from the public repositories JasonTLe/rae2822 and skilkis/RAE2822. The TU Delft logo and report template belong to Delft University of Technology.
