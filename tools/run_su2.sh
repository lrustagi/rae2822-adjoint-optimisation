#!/usr/bin/env bash
# usage: run_su2.sh RUN LEVEL CONFIG [coarse restart] [sed expression for the config]
set -e
here=$(cd "$(dirname "$0")" && pwd)
dir=$W/runs/$1
mkdir -p "$dir"
cd "$dir"
ln -sf "$W/mesh/rae2822_$2.su2" mesh.su2
cp "$3" run.cfg
if [ -n "$4" ]; then
  python3 "$here/interp.py" "$4" solution_flow.dat
  sed -i 's/RESTART_SOL= NO/RESTART_SOL= YES/' run.cfg
fi
if [ -n "$5" ]; then sed -i "$5" run.cfg; fi
mpirun -n "${NP:-2}" SU2_CFD run.cfg > log 2>&1
grep -aE '^\| +[0-9]+\|' log | tail -1 | cut -c1-125
