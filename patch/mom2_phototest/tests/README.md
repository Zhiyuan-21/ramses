# Unit tests of the photoionization heating in patch/mom2 (photo_model=1, "Stromgren model")

Test-only code, not part of the patch: `../init_part.f90` is pm/init_part.f90 with `load_ascii` changed to read an
8th column (birth time, code units) and to load the particles as STAR particles.

Build (login node is enough, about 5 min): `~/ramses_pr/bin_phototest/build.sh`
(`make NDIM=3 MPI=1 NPSCAL=3 PATCH=../patch/mom2_phototest:../patch/mom2`).

Run: copy this directory to a scratch location first (each case writes 10-60 small outputs), then
`./run_all.sh; ./run_amr.sh; ./run_cool.sh; ./run_cool2.sh` and
`python check.py; python check2.py; python check4.py; python check3.py` (python with numpy and yt).
All runs are single rank except the two 2-rank cases; each takes about a second.

Set-up: periodic uniform box, static gas, no gravity, 12 pc cells, units pc / Myr / (code density = nH).
The time step is forced by closely spaced outputs (`exact_output_time=.true.`), 50 yr unless stated.

| test | what | expected |
|---|---|---|
| T1 | one zero-age 7074 Msun star in every cell, nH = 10, 100, 1e3, 1e4, cooling off | thermal energy follows the analytic recursion (check.py) |
| T2 | same stellar mass as 8 particles per cell | identical to T1 |
| T3 | time step 25 and 100 yr | identical to T1 at common times |
| T4 | 6 Myr old stars | photon rate / 16 |
| T5 | stars off-centre; 40 random stars, 1 and 2 MPI ranks | per-cell deposit = CIC prediction; 1 rank = 2 ranks |
| T6 | photo_model=0 against the binary built from the branch point | output files bit-identical |
| T7 | cooling on, 500 yr steps, new and legacy models | informational: equilibrium temperatures |
| T8 | dense sphere refined at its surface (one extra level, 2 sub-steps), 200 random stars, 1 and 2 ranks | energy added = photons x eps_photo; 1 rank = 2 ranks |

Pitfalls met while writing the tests: `nsubcycle` is indexed from levelmin; without `poisson` the particle
`levelp` is never updated (the photon count therefore uses `dtnew(ilevel)`, not `dtnew(levelp)`); the stellar age
is evaluated after the time update, i.e. at the end of the step.

## Early momentum feedback (`eta_early`)

`./run_mom.sh` (set `BASE=` and `BASE2=` to test builds of commits ef37a890 and f16e2a17 for M6 and M9), then `python check_mom.py` and
`python check_mom_amr.py` (the latter needs yt). One 7074 Msun star at a cell vertex in nH = 100 gas at 100 K, no
heating (`photo_model=1`, `q_photo=0`), 50 yr steps, no column-density limit (`ncol_early=0`) except in M5, M8, M10. The delivered momentum is the sum over cells of
(|px|+|py|+|pz|) x volume, valid while the gas has not reacted (times far below the sound crossing time of a cell).
The momentum deposited during one step is applied to the gas during the next step of that level.

| test | what | expected |
|---|---|---|
| M1 | block deposit (`sn_block_deposit`); one-cell deposit | block: eta x L/c x m x t; one cell: 2/3 of it (see below) |
| M2 | same stellar mass as 8 particles | identical to M1 |
| M3 | time step 25 and 100 yr | same rate |
| M4 | 6 Myr old star; `eta_early=3`; non-default `lm_early`, `t_early`, `beta_early` | age law and linearity |
| M5 | 40 random stars of random ages, Stromgren heating on, 1 and 2 MPI ranks | identical |
| M6 | `eta_early=0` against the previous commit, `photo_model` 0 and 1 | output files bit-identical |
| M7 | AMR, two fine sub-steps per coarse step, one star on each level, 1 and 2 ranks | each star delivers its rate; identical |
| M8 | column-density limit, N_H/`ncol_early` = 0.5, 3 and 3.7 (default `ncol_early`) | nominal x (1 - exp(-N_H/ncol_early)) |
| M9 | `ncol_early=0` against commit f16e2a17 | output files bit-identical |
| M10 | star in evacuated gas (nH = 1e-8), with and without the limit | with: nominal x N_H/ncol_early, one step per output; without: see below |

Properties of the existing momentum deposit that the tests exposed (they apply to the supernova momentum too):
the one-cell deposit delivers only 1/2 to 2/3 of the nominal momentum (the HLLC star pressure at a face with the
stellar pressure on one side only is the mean of the two sides, plus an advection term when the push exceeds the
thermal pressure), whereas the 2x2x2 block delivers all of it; and a star whose block or its neighbours straddle a
refinement boundary delivered 0.89 to 1.10 of the nominal value in an earlier version of M7.

Why the column-density limit (`ncol_early`) exists: without it a young star in an evacuated cell (a supernova
cavity) keeps depositing its full momentum per unit volume. The velocity kick pstar/density, which enters the
Courant condition, then diverges. A MAGE10 restart with `eta_early=1` stalled this way after 0.3 Myr: in a
star-forming clump 12 kpc from the main galaxy, cells at nH = 1e-8 to 1e-12 next to young stars reached 5e12 K, and the time step fell from
850 to 0.1 yr and kept falling as 1/(number of steps). In M10 without the limit the gas reaches 2e5 km/s in
500 yr and the time step drops from 50 to 0.05 yr. With the limit a deposit cell takes up the fraction
1 - exp(-N_H/ncol_early) of its share, so the kick stays finite when the density goes to zero. The default
1e21 cm-2 is the column above which Ceverino et al. (2014) add their radiation pressure; FIRE-2 uses the same
1 - exp(-tau) form with a dust opacity.
