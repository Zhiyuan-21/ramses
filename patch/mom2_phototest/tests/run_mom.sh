#!/bin/bash
# Unit tests of the early momentum feedback (eta_early, patch/mom2). NEW = this branch, BASE = the test build of
# commit ef37a890 (before eta_early) for the regression M6, BASE2 = the test build of commit f16e2a17 (before
# ncol_early) for the regression M9; both skipped if unset.
module load openmpi
cd "$(dirname "$0")"
NEW=$HOME/ramses_pr/bin_phototest/ramses_phototest3d
BASE=${BASE:-}
BASE2=${BASE2:-}
PY="$HOME/venv/yt/bin/python -I gen.py"
run(){ # case binary nproc [time limit in s]
  (cd $1 && rm -rf output_* && timeout ${4:-600} mpirun --oversubscribe -np $3 $2 test.nml > run.log 2>&1; echo "$1 exit $? outputs $(ls -d output_* 2>/dev/null | wc -l)")
}
# No heating in M1-M4 and M7-M10 (photo_model=1 with q_photo=0; photo_model=0 would switch the legacy heating on),
# and no column-density limit in M1-M4 and M7 (ncol_early=0: every deposit cell takes up its full share)
C="layout=single nH=100 photo_model=1"
H0="q_photo=0."
H="$H0
ncol_early=0."
B="sn_block_deposit=.true.
$H"
# M1 momentum delivered by one zero-age 7074 Msun star: block deposit, and one cell (exact for one deposit only,
# because the cell is picked at random at every step)
$PY m1_block $C "extra=eta_early=1.0
$B" >/dev/null; run m1_block $NEW 1
$PY m1_cell $C nout=2 "extra=eta_early=1.0
$H" >/dev/null; run m1_cell $NEW 1
# M2 same stellar mass as 8 particles
$PY m2_8p $C nper=8 "extra=eta_early=1.0
$B" >/dev/null; run m2_8p $NEW 1
# M3 time step x0.5 and x2
$PY m3_dt25 $C dtout_yr=25 nout=60 "extra=eta_early=1.0
$B" >/dev/null; run m3_dt25 $NEW 1
$PY m3_dt100 $C dtout_yr=100 nout=15 "extra=eta_early=1.0
$B" >/dev/null; run m3_dt100 $NEW 1
# M4 age law (6 Myr old star: rate x 2**-1.55), efficiency (eta_early=3) and non-default light-to-mass ratio
$PY m4_age6 $C age=6.0 "extra=eta_early=1.0
$B" >/dev/null; run m4_age6 $NEW 1
$PY m4_eta3 $C "extra=eta_early=3.0
$B" >/dev/null; run m4_eta3 $NEW 1
$PY m4_lm $C age=8.0 "extra=eta_early=2.0
lm_early=1000.
t_early=4.0
beta_early=1.3
$B" >/dev/null; run m4_lm $NEW 1
# M5 random stars of random ages with the Stromgren heating on, block deposit, 1 and 2 ranks
# (the one-cell deposit picks its cell with a rank-dependent random number, so it cannot be compared this way)
for np in 1 2; do
  $PY m5_block_np$np layout=random lmin=4 nH=100 nrand=40 nout=10 photo_model=1 "extra=eta_early=1.0
sn_block_deposit=.true." >/dev/null; run m5_block_np$np $NEW $np
done
# M6 eta_early=0 leaves the code unchanged: new binary against the binary of the previous commit
for pm in 0 1; do
  $PY m6_new_pm$pm layout=random lmin=4 nH=100 nrand=40 nout=10 photo_model=$pm "extra=sn_block_deposit=.true." >/dev/null; run m6_new_pm$pm $NEW 1
  if [ -n "$BASE" ]; then $PY m6_base_pm$pm layout=random lmin=4 nH=100 nrand=40 nout=10 photo_model=$pm "extra=sn_block_deposit=.true." >/dev/null; run m6_base_pm$pm $BASE 1; fi
done
# M7 AMR with two sub-steps on the fine level: one star on each level, both far from the level boundary (the sphere
# around the box centre is refined; the box corner is not)
for np in 1 2; do
  $PY m7_amr_np$np layout=pair lmin=4 lmax=5 nH=100 dtout_yr=100 nout=10 xa=0.0 xb=-0.5 photo_model=1 "extra=eta_early=1.0
$B" >/dev/null; run m7_amr_np$np $NEW $np
done
# M8 column-density limit: a deposit cell takes up 1-exp(-N_H/ncol_early) of its share. N_H = 100 cm-3 x 12 pc =
# 3.703e19 cm-2 here: N_H/ncol_early = 0.5, 3 and (default ncol_early=1e21) 3.703
$PY m8_col05 $C "extra=eta_early=1.0
ncol_early=7.40568d21
sn_block_deposit=.true.
$H0" >/dev/null; run m8_col05 $NEW 1
$PY m8_col3 $C "extra=eta_early=1.0
ncol_early=1.23428d21
sn_block_deposit=.true.
$H0" >/dev/null; run m8_col3 $NEW 1
$PY m8_default $C "extra=eta_early=1.0
sn_block_deposit=.true.
$H0" >/dev/null; run m8_default $NEW 1
# M9 ncol_early=0 leaves the code unchanged: new binary against the binary of commit f16e2a17
$PY m9_new layout=random lmin=4 nH=100 nrand=40 nout=10 photo_model=1 "extra=eta_early=1.0
ncol_early=0.
sn_block_deposit=.true." >/dev/null; run m9_new $NEW 1
if [ -n "$BASE2" ]; then $PY m9_base layout=random lmin=4 nH=100 nrand=40 nout=10 photo_model=1 "extra=eta_early=1.0
sn_block_deposit=.true." >/dev/null; run m9_base $BASE2 1; fi
# M10 star in an evacuated region (nH = 1e-8 cm-3, as in a supernova cavity): with the limit the momentum taken up
# is N_H/ncol_early = 3.7e-10 of the nominal one and the run takes one step per output; without it the velocity
# kick pstar/density is unphysical (gas reaches 2e5 km/s in 500 yr) and the Courant time step drops by a factor 50
$PY m10_vac_lim $C nH=1e-8 nout=10 "extra=eta_early=1.0
sn_block_deposit=.true.
$H0" >/dev/null; run m10_vac_lim $NEW 1
$PY m10_vac_nolim $C nH=1e-8 nout=10 "extra=eta_early=1.0
sn_block_deposit=.true.
$H" >/dev/null; run m10_vac_nolim $NEW 1
