#!/bin/bash
# T8: refined sphere (one extra level, 2 sub-steps), random zero-age stars, cold gas, 5 yr steps: photon/energy conservation
module load openmpi
cd "$(dirname "$0")"
for np in 1 2; do
  c=t8_amr_np$np
  $HOME/venv/yt/bin/python -I gen.py $c layout=random lmin=4 lmax=5 nH=100 T2=1.0 nrand=200 zeroage=1 dtout_yr=5 nout=6 > /dev/null
  (cd $c && rm -rf output_* && timeout 300 mpirun --oversubscribe -np $np $HOME/ramses_pr/bin_phototest/ramses_phototest3d test.nml > run.log 2>&1; echo "$c exit $? outputs $(ls -d output_* 2>/dev/null | wc -l)"; grep -a "Level  [45] has" run.log | tail -2; grep -a "Fine step" run.log | head -4 | cut -c1-80)
done
