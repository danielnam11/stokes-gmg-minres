# Block preconditioners with geometric multigrid for discrete Stokes flow

CPSC 542G (Numerical Linear Algebra) final project, Yixian Huang and Daniel Nam.

MINRES for the Q2–Q1 lid-driven cavity (steady Stokes), preconditioned by

    P = diag(Ahat, Ahat, Q_L)

where Ahat^{-1} is one geometric-multigrid cycle on each velocity component and
Q_L is the lumped pressure mass matrix. The matrices and MINRES come from
[IFISS 3.7](https://github.com/mcbssds/IFISS); the cycle, smoothers, lumped
pressure block and all measurements are ours.

## Requirements

- MATLAB (tested R2023+) or GNU Octave
- IFISS 3.7, installed (`install_ifiss`, edit `gohome.m`, then `setpath`; on Windows also `install_pc`)

## Running

1. Start MATLAB, `cd` to the `ifiss3.7` folder and run `setpath`.
2. Add this folder to the path and `cd` into it.
3. Edit the settings at the top of `run_overnight.m` (defaults for a 16 GB laptop:
   `levelsA = 4:10; direct_N = 2e5; sigma_lev = 6; levelB = 9; levelC = 6`).
4. Run `run_overnight` (about 30–60 min), then `plot_results`.
5. Optional: `run_extras` adds sigma0/sigma1 on finer grids (sparse eigensolver) and a larger direct solve.

Outputs: `results_A.mat` (scaling and constants vs h), `results_B.mat` (multigrid options),
`results3.pdf`, `flow_cavity.pdf`, `overnight_log.txt`.

## Files

| File | Role |
| --- | --- |
| `cavity_system.m` | Assemble the regularised cavity at level nc with IFISS (batch mode) |
| `gmg_setup.m` | Grid hierarchy (IFISS `mg_prolong`, `mg_diff_setup`) and symmetric smoothers |
| `gmg_cycle.m` | One V- or W-cycle |
| `gmg_apply.m` | Ahat^{-1} r (1 or 2 cycles) |
| `m_gmg_vel.m`, `m_lumped.m` | Velocity and pressure blocks of P^{-1} for `est_minres` |
| `solve_gmg_minres.m` | Setup, MINRES solve, timings, Ritz values a, b, c, d |
| `est_minres_T.m` | IFISS `est_minres`, modified to also return the Lanczos matrix T_k |
| `mg_constants.m` | alpha0, alpha1, rho (extreme eigenvalues of Ahat^{-1}A) |
| `sigma_constants.m` | sigma0, sigma1, gamma^2, Gamma^2 (dense, small grids) |
| `sigma_eigs.m` | sigma0, sigma1 without forming S (large grids) |
| `run_overnight.m` | Main driver: scaling, multigrid options, flow picture |
| `run_extras.m` | Extra sigma and direct-solve runs |
| `plot_results.m` | Result tables and `results3.pdf` |
| `flow_figure.m` | Streamlines and pressure via IFISS `flowplot` |

## Licence note

`est_minres_T.m` is derived from IFISS (Copyright (c) 2010 D. J. Silvester, V. Simoncini;
IFISS Copyright (c) 2023 H. C. Elman, A. Ramage and D. J. Silvester), redistributed under
the IFISS BSD-style licence in `LICENSE-IFISS.txt`.
