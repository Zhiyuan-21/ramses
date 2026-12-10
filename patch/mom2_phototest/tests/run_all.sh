#!/bin/bash
# Run the photo-heating unit tests (single rank unless stated). NEW = this branch, BASE = branch point (HEAD f1e45073)
module load openmpi
cd "$(dirname "$0")"
NEW=$HOME/ramses_pr/bin_phototest/ramses_phototest3d
# BASE = the same test build made from the branch point (commit f1e45073), for the legacy regression T6; skipped if unset
BASE=${BASE:-}
PY="$HOME/venv/yt/bin/python -I gen.py"
run(){ # case binary nproc
  (cd $1 && rm -rf output_* && timeout 600 mpirun --oversubscribe -np $3 $2 test.nml > run.log 2>&1; echo "$1 exit $? outputs $(ls -d output_* 2>/dev/null | wc -l)")
}
# T1 heating curve vs density
for n in 10 100 1000 10000; do $PY t1_n$n nH=$n >/dev/null; run t1_n$n $NEW 1; done
# T2 same stellar mass in 8 particles per cell
for n in 100 1000; do $PY t2_n${n}_8p nH=$n nper=8 >/dev/null; run t2_n${n}_8p $NEW 1; done
# T3 time step x0.5 and x2
for n in 100 1000; do
  $PY t3_n${n}_dt25 nH=$n dtout_yr=25 nout=60 >/dev/null; run t3_n${n}_dt25 $NEW 1
  $PY t3_n${n}_dt100 nH=$n dtout_yr=100 nout=15 >/dev/null; run t3_n${n}_dt100 $NEW 1
done
# T4 age dependence (6 Myr old stars: rate / 16)
$PY t4_age6 nH=100 age=6.0 >/dev/null; run t4_age6 $NEW 1
# T5 CIC deposit: particles off-centre in every cell (same total per cell), and random stars with 1 and 2 ranks
$PY t5_off nH=100 offset=0.3 >/dev/null; run t5_off $NEW 1
$PY t5_rand_np1 layout=random lmin=4 nH=100 nrand=40 nout=10 >/dev/null; run t5_rand_np1 $NEW 1
$PY t5_rand_np2 layout=random lmin=4 nH=100 nrand=40 nout=10 >/dev/null; run t5_rand_np2 $NEW 2
# T6 legacy model unchanged: new binary with photo_model=0 vs baseline binary
for tp in 0 300; do
  $PY t6_new_tp$tp layout=random lmin=4 nH=100 nrand=40 nout=10 photo_model=0 t_photo=$tp >/dev/null; run t6_new_tp$tp $NEW 1
  if [ -n "$BASE" ]; then $PY t6_base_tp$tp layout=random lmin=4 nH=100 nrand=40 nout=10 photo_model=-1 t_photo=$tp >/dev/null; run t6_base_tp$tp $BASE 1; fi
done
