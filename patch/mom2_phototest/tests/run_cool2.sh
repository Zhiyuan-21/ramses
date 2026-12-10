#!/bin/bash
# T7 (informational): cooling on, 500 yr steps; new model at 1e4, and the legacy model (t_photo=300 yr, and per step) for comparison
module load openmpi
cd "$(dirname "$0")"
go(){ c=$1; shift; $HOME/venv/yt/bin/python -I gen.py $c cooling=1 dtout_yr=500 nout=40 "$@" > /dev/null
  (cd $c && rm -rf output_* && timeout 300 mpirun -np 1 $HOME/ramses_pr/bin_phototest/ramses_phototest3d test.nml > run.log 2>&1; echo "$c exit $? outputs $(ls -d output_* 2>/dev/null | wc -l)"); }
go t7_n10000_cool nH=10000
for n in 30 100 300 1000 10000; do
  go t7_n${n}_cool_tp300 nH=$n photo_model=0 t_photo=300
  go t7_n${n}_cool_tp0 nH=$n photo_model=0 t_photo=0
done
