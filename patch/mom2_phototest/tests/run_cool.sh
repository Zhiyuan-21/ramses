#!/bin/bash
# T7 (informational): same uniform set-up with radiative cooling on, production-like steps of 500 yr
module load openmpi
cd "$(dirname "$0")"
for n in 30 100 300 1000; do
  c=t7_n${n}_cool
  $HOME/venv/yt/bin/python -I gen.py $c nH=$n cooling=1 dtout_yr=500 nout=40 > /dev/null
  (cd $c && rm -rf output_* && timeout 300 mpirun -np 1 $HOME/ramses_pr/bin_phototest/ramses_phototest3d test.nml > run.log 2>&1; echo "$c exit $? outputs $(ls -d output_* 2>/dev/null | wc -l)"; grep -a -i "error\|nan" run.log | head -3)
done
