#!/usr/bin/env bash
# Complete sequence of computations. Work directory: $W (default ./work). About 16 h on two cores.
set -e
cd "$(dirname "$0")"
export W=${W:-$PWD/work}
R=$W/runs
C6=$PWD/01_validation/case6.cfg
C2=$PWD/03_optimisation/case2.cfg
SU2=tools/run_su2.sh
mkdir -p "$W/mesh" "$R"

python meshes/cmesh.py "$W/mesh"

bash $SU2 c6_L1 L1 "$C6"
bash $SU2 c6_L2 L2 "$C6" "$R/c6_L1/restart_flow.dat"
bash $SU2 c6_L3 L3 "$C6" "$R/c6_L2/restart_flow.dat" \
  's/MINVAL=.*/MINVAL= -8/;s/1000.0, 1e-3/100.0, 1e-3/;s/^OUTPUT_WRT_FREQ.*/OUTPUT_WRT_FREQ= 250/'
bash $SU2 c6cl_L2 L2 "$C6" "$R/c6_L1/restart_flow.dat" \
  's/^AOA=.*/AOA= 2.42\nFIXED_CL_MODE= YES\nTARGET_CL= 0.744\nDCL_DALPHA= 0.2\nUPDATE_AOA_ITER_LIMIT= 20\nITER_DCL_DALPHA= 0\nEVAL_DOF_DCX= NO\nOBJECTIVE_FUNCTION= DRAG/;s/MINVAL=.*/MINVAL= -8/'
python 01_validation/gci.py c6
python 01_validation/analyse.py

bash $SU2 c2_L1 L1 "$C2" '' 's/RESTART_SOL= YES/RESTART_SOL= NO/'
bash $SU2 c2_L2 L2 "$C2" "$R/c2_L1/restart_flow.dat"
python 02_gradient_check/check_baseline.py L1 9 2e-4,5e-4,1e-3 2,10,13,0,1,3,4,5,6,7,8,9,11,12,14,15

RES=03_optimisation/results
python 03_optimisation/optimise.py L1 9 L1_n16 - 19
python 03_optimisation/optimise.py L2 9 L2_n16 $RES/L1_n16.json 6
python 03_optimisation/recheck.py optimised
python 03_optimisation/recheck.py baseline
python 03_optimisation/optimise.py L1 5 L1_n8 - 18
python 03_optimisation/optimise.py L1 13 L1_n24 - 18
python 03_optimisation/multipoint.py L1 MP3 $RES/L2_n16.json 0.724,0.734,0.744 10
python 03_optimisation/instability.py
python 02_gradient_check/check_optimum.py
python 02_gradient_check/check_optimum_tight.py

M=0.70,0.71,0.72,0.728,0.734,0.74,0.75,0.76
CL=0.79,0.80,0.81,0.818,0.824,0.830,0.838,0.846
python 04_offdesign/sweep.py L2 base baseline mach $M
python 04_offdesign/sweep.py L2 opt $RES/L2_n16.json mach $M
python 04_offdesign/sweep.py L2 multi $RES/MP3.json mach $M
python 04_offdesign/sweep.py L2 base baseline cl $CL
python 04_offdesign/sweep.py L2 opt $RES/L2_n16.json cl $CL
python 04_offdesign/sweep.py L2 start $RES/L2_n16.json cl $CL 0

python postprocessing/runlog.py
python postprocessing/figures.py
python postprocessing/tables.py
python postprocessing/analysis.py
