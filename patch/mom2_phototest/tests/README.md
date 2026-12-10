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
