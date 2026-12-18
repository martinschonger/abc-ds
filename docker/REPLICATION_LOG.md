---
venue: ICRA
year: 2024
repo: martinschonger__abc-ds
url: https://github.com/martinschonger/abc-ds
commit: 07d8829
paper: Learning Barrier-Certified Polynomial Dynamical Systems for Obstacle Avoidance with Robots
languages: MATLAB (YALMIP SOS programming)
ros: none
upstream_docker: none
replication_files: Dockerfile, .dockerignore, docker/abcds_demo.m, docker/octave_shims/append.m, docker/octave_shims/replace.m, docker/octave_shims/ismembc.m, docker/octave_shims/mvfun2str.m
base_image: ubuntu:24.04
gpu_required: "no"
data: bundled (Franka Panda demonstrations in datasets/robot_recordings, authors' results in output/)
demo: "GNU Octave port of the robot two_obstacle experiment (main2.m default): 14 bundled demonstrations preprocessed as in run_experiment.m; default mode checks the authors' released PENBMI certificate (B, V, f) on a grid and with ode45 roll-outs; solve mode reruns upstream fvb.m with SeDuMi (convex pre-stage) and PENLAB in place of the commercial PENBMI (BMI stage)"
run_command: docker build -t osrr/martinschonger__abc-ds:demo . && docker run --rm --cpus=3 -e NVIDIA_VISIBLE_DEVICES=void osrr/martinschonger__abc-ds:demo (solve mode -e ABCDS_MODE=solve -e ABCDS_MAX_OUTER=10)
result: partial
result_detail: "Default check mode PASS: Octave port of the data pipeline reproduces the paper inputs (state scale 0.591958 vs 0.591958, released f gives MSE 0.005848 vs logged 0.005844); released PENBMI certificate: B>0 on all 3810 obstacle grid points (min 0.0014), B<=0 on the initial set and on all 1400 demo samples, V>0 and dV/dt<0 on the grid, 15/15 ode45 roll-outs converge without entering the obstacle. Solve mode (free solvers): convex pre-stage with SeDuMi matches the log (total error 0.14), but PENLAB in place of PENBMI stops after 4 outer iterations (unconstrained minimization failed, feasibility 9e-2, 31 min); its f/V/B fail the checks (MSE 0.031, 0/15 roll-outs converge)"
fixes: "Octave port of the robot preprocessing (readtable/lowpass/arguments/datetime are MATLAB-only; lowpass -> zero-phase Butterworth); shims append, replace, ismembc, mvfun2str (Symbolic Toolbox); PENBMI (commercial) -> PENLAB via options.sdpoptions.solver; PENLAB classdef patched (allopts default self-references penlab.defopts, Octave recursion); YALMIP sdisplay patched to skip ans; YALMIP recovermonoms takes first of duplicate matches; SeDuMi needs libopenblas-dev (f77blas.h); octave-dev instead of liboctave-dev on 24.04"
image_size: 1.97 GB
build_minutes: 3
work_minutes: 135
date: "2026-12-18"
---

## Summary

Partial. ABC-DS fits a polynomial dynamical system `f` to demonstrations. At the same time it finds a
polynomial Lyapunov function `V` and a barrier certificate `B`, both as SOS constraints. This makes a
bilinear (BMI) problem, which the authors solve with the commercial PENBMI in MATLAB. The image uses
only free software: GNU Octave 8.4, YALMIP, SeDuMi and PENLAB, the GPLv3 BMI solver by the PENBMI
authors. MATLAB-only built-ins are covered by small shims and by an Octave port of the robot data
loader. No upstream file is changed.

- **What works:** the default demo rebuilds the paper's training data for the robot `two_obstacle`
  scenario from the bundled Franka recordings. The released PENBMI `f` gives MSE 0.005848 on these
  data, against 0.005844 in the authors' log. All certificate checks pass on the authors' released
  solution: `B > 0` on the obstacle, `B <= 0` on the initial set and on the demonstrations, `V > 0`,
  `dV/dt < 0`, and ode45 roll-outs converge without entering the obstacle.
- **What does not work:** re-solving with free solvers runs the upstream `fvb.m` end to end. The convex
  pre-stage matches the log, but PENLAB does not converge on the BMI. It stops after 4 outer
  iterations with "unconstrained minimization failed". Its `f`, `V`, `B` fail the checks. PENBMI
  itself needed 100 outer iterations (2299 s).

The paper's learning result therefore could not be reproduced without PENBMI.

## Repository

- MATLAB, 2-D only. `main2.m` lists the experiments: robot `two_obstacle` by default, plus `box` and
  several LASA shapes. `run_experiment.m` loads the data, builds the initial and unsafe sets, runs the
  pre-stages and `fvb.m`, and writes `output/<timestamp>_*`. `fvb.m` is the core SOS/BMI program in
  YALMIP.
- Data:
  - The Franka recordings are bundled in `datasets/robot_recordings/{two_obstacle,box}`.
  - LASA comes from the `datasets/lasahandwritingdataset` submodule on Bitbucket. It was not fetched,
    because the robot scenario is the default.
  - `output/` has the authors' results and logs, including `2023-09-28_025714_*` (`two_obstacle`).
- Upstream requirements: MATLAB R2023a and six toolboxes, YALMIP, PENLAB+PENBMI, MOSEK and Gurobi.
  PENBMI, MOSEK and Gurobi are commercial. The authors' log shows a PENBMI licence that expired 34 days
  after the run. No licence was obtained here.

## Steps

1. Read the README, `main2.m`, `run_experiment.m`, `fvb.m` and the bundled output logs. Only the main
   stage (`restrict_to_convex = 1`) needs PENBMI, and `fvb.m` hard-codes `'solver','penbmi'`. That
   setting is later overridden by `options.sdpoptions`, so passing `struct('solver','penlab',...)`
   switches the solver without editing upstream code.
2. Free BMI solver: YALMIP has a PENLAB interface (`callpenlabbmi`). The PENLAB home page (bham.ac.uk)
   timed out, but the author's own GitHub repo `kocvara/penlab` (GPLv3) is pinned in the image.
3. Dockerfile (`ubuntu:24.04` + apt Octave):
   - `liboctave-dev` does not exist on 24.04; `octave-dev` replaces it.
   - SeDuMi MEX failed with `f77blas.h: No such file`; adding `libopenblas-dev` fixed it.
   - PENLAB MEX files were rebuilt with `mkoctfile --mex`.
   - `MAKEFLAGS=-j3` and `OPENBLAS_NUM_THREADS=3`; every container ran with `--cpus=3` and
     `NVIDIA_VISIBLE_DEVICES=void`.
4. Data loading: `run_experiment.m`, `recorded_trajectories_to_refdata.m`,
   `process_recorded_trajectory.m` and `RefData.m` use `readtable`, `detectImportOptions`, `lowpass`,
   `arguments` blocks, `datetime`/`string` and `+` on strings. None of these runs in Octave.
   `docker/abcds_demo.m` ports the robot branch line by line. The only change is
   `lowpass(vels,100,1e3)`, replaced by a zero-phase 6th-order Butterworth (`filtfilt`). The result
   matches the paper's scaling: `state_maxnorm` 0.591958 vs 0.591958 in the bundled scaled strings,
   `vel_maxnorm` 0.327773 vs 0.327653.
5. Octave problems in `fvb.m` and YALMIP, and their fixes:
   - `append` and `replace` (on char) are missing in Octave; shims added.
   - `mvfun2str` needs `sym`/`vpa` (`strlength` undefined); a shim prints the function handle instead.
     The demo `cd`s to its output directory so that the shims shadow the upstream file.
   - YALMIP `sdisplay` failed with `structure has no member 'extra'`. The cause is an sdpvar left in
     `ans` by `eval` in `file2poly.m`. Patched to skip `ans`.
   - `ismembc` (an internal MATLAB function used by YALMIP `sedumi2pen`) is missing; shim added.
6. PENLAB under Octave:
   - `penlab(...)` failed with `max_stack_depth exceeded` / `no such file .../@penlab/penlab.m`.
     Bisecting found the property default `allopts = penlab.defopts(1)`, which refers to the class's
     own Constant property. Octave recurses on it. The value is now set in the constructor.
   - After the solve, `replace()` failed in `recovermonoms` with `horizontal dimensions mismatch
     (1x10 vs 5x1)` because there were duplicate monomial-table matches. Patched to take the first.
   - Smaller problem: the PENLAB example `ex1a` with equality constraints needs `ldl`, which Octave
     lacks. The ABC-DS BMI has no equalities, so it is not affected.
7. Runs:
   - **Check mode** (default): PASS in a few seconds.
   - **Solve mode, 2 outer iterations:** pipeline completes. The first outer iteration takes about
     14 min on one core (dense Cholesky + Hessian assembly in interpreted code). PENBMI took about
     23 s per iteration.
   - **Solve mode, `ABCDS_MAX_OUTER=10`:** PENLAB stopped by itself at outer iteration 4. Problem size
     was 1696 variables, 2805 linear inequalities and 6+6 matrix constraints (PENBMI: 1795 vars).
     Iteration 0 reproduces PENBMI's starting objective (-2.123e-2 vs -2.1254e-2). Later iterates do
     not follow PENBMI's path: feasibility stays at 7e-2 to 9e-2, against 1e-2 to 5e-3 for PENBMI at
     iterations 4 to 6. The run ends with "unconstrained minimization failed" after 908 Newton steps
     and 2468 s.
8. Since the paper's 100 iterations are out of reach with PENLAB/Octave (and the solver diverges
   anyway), the default container mode is the check of the released certificate. Solve mode is
   opt-in. The image runs as non-root user `abcds`.

## Result

Default (`docker run --rm --cpus=3 -e NVIDIA_VISIBLE_DEVICES=void osrr/martinschonger__abc-ds:demo`):

```
[demo] ABC-DS robot scenario "two_obstacle"; output dir /tmp/oct-nxZPSs
[demo] 14 demonstrations, 1400 samples; state_maxnorm=0.591958 vel_maxnorm=0.327773 shift=[0.6426 -0.2615]
[demo] bundled PENBMI result 2023-09-28_025714: mse=0.00584402, solver time 2299 s
[demo] bundled result: MSE on our preprocessed data 0.00584806 (paper 0.00584402)
[demo] bundled PENBMI: B>0 on all 3810 unsafe grid pts: 1 (min B=0.001423); B<=0 on initial set: 1 (max B=-0.006848)
[demo] bundled PENBMI: B<=0 at reference samples: 100.0% (max B=-0.04425); V>0: 1 (min 0.000178); Vdot<0 on grid: 1 (max -0.000335)
[demo] bundled PENBMI: roll-outs 15: converged 15, never entered unsafe set 15, stayed in {B<=0} 15 (max final |x|=1.09e-08)
[demo] RESULT: PASS (bundled PENBMI)
```

Solve mode (`-e ABCDS_MODE=solve -e ABCDS_MAX_OUTER=10`, about 32 min):

```
[demo] stage 1 done in 5.8 s, mse=0.143599          (authors' log: Total error: 0.14)
| it |     obj      | (U,G(x)) |  ||dF||  |   feas   |   pmin   |  Nwt | InIt |
|   0| -2.12319e-02 |  0.0e+00 |  1.7e+03 |  6.7e-04 |  1.1e-01 |    0 |    0 |
|   1| -1.38736e-01 |  2.5e-01 |  6.3e-03 |  1.1e-01 |  1.1e-01 |  158 |  459 |
|   2| -1.64635e-03 |  3.8e-02 |  8.5e-01 |  7.5e-02 |  1.1e-01 |  250 |  748!|
|   3| -6.72393e-02 |  5.6e-03 |  1.7e+00 |  6.7e-02 |  7.9e-02 |  250 |  749!|
|   4| -1.33773e-01 |  1.0e-02 |  5.5e-01 |  9.3e-02 |  6.7e-02 |  250 |  746!|
PenLab didn't converge: unconstrained minimization failed
[demo] stage 2 done in 1863.1 s (solver 1801.2 s), mse=0.0310574 (paper PENBMI: 0.00584, 2299 s)
[demo] PENLAB: B>0 on all 3810 unsafe grid pts: 0 (min B=-0.04912); B<=0 on initial set: 1 (max B=-0.008319)
[demo] PENLAB: B<=0 at reference samples: 36.3% (max B=0.09455); V>0: 0 (min -0.0341); Vdot<0 on grid: 0 (max 0.0969)
[demo] PENLAB: roll-outs 15: converged 0, never entered unsafe set 14, stayed in {B<=0} 14 (max final |x|=1.96e+03)
[demo] RESULT: FAIL (PENLAB)
```

## How to reproduce

```bash
git clone -b osrr-replication https://github.com/OpenSourceRoboticsRepos/martinschonger__abc-ds.git
cd martinschonger__abc-ds
docker build --progress=plain -t osrr/martinschonger__abc-ds:demo .
# check the released certificate (seconds)
docker run --rm --cpus=3 -e NVIDIA_VISIBLE_DEVICES=void --name osrr_abcds osrr/martinschonger__abc-ds:demo
# re-solve with free solvers (SeDuMi + PENLAB instead of PENBMI; ~30 min, does not converge)
docker run --rm --cpus=3 -e NVIDIA_VISIBLE_DEVICES=void --name osrr_abcds \
  -e ABCDS_MODE=solve -e ABCDS_MAX_OUTER=10 osrr/martinschonger__abc-ds:demo
```

## Limitations / notes

- The paper's main computation, the BMI solve, needs PENBMI (commercial, licensed). The free PENLAB
  run under Octave does not converge on this problem, and it is about 40 to 60 times slower per
  iteration. A MATLAB + PENBMI run might succeed; that was not tried because no licence was obtained.
- The default demo therefore verifies the authors' released certificate on independently rebuilt
  data. It does not re-learn it.
- MOSEK and Gurobi are not needed by the default `main2.m` path. YALMIP picks SeDuMi for the convex
  pre-stage.
- Not run:
  - the LASA experiments (Bitbucket submodule not fetched);
  - the `box` scenario (supported via `ABCDS_SCENARIO=box`, with yz plane and `epsilon=1e-4` as in
    `main2.m`, but untested);
  - plotting (`exportgraphics`, crameri colormaps);
  - the Franka controller and PFV export scripts.
- The `lowpass` substitute (Butterworth instead of MATLAB's FIR design) changes `vel_maxnorm` by 0.04 %
  and the MSE of the released `f` by 0.07 %.
- CPU only; no GPU used. All containers ran with `--cpus=3`; builds use at most 3 jobs.


## Reviewer note (2026-12-18)

Checked:
- **Repo:** only untracked files were added. The Dockerfile uses PENLAB, the GPLv3 solver from kocvara/penlab, together with SeDuMi. No PENBMI, MOSEK or Gurobi licence was obtained.
- **Default check mode:** I re-ran it myself (CPU only, --cpus=3) and it gave `RESULT: PASS (bundled PENBMI)`.
  - MSE was 0.00584806 against the authors' 0.00584402.
  - B>0 on all 3810 unsafe grid points (min 0.001423), and B<=0 on all reference samples.
  - V>0 and Vdot<0 on the grid.
  - All 15 of 15 roll-outs converged without entering the unsafe set.
- **PENLAB re-solve:** the 10-outer-iteration solve run (`ABCDS_MAX_OUTER=10`) ends in `RESULT: FAIL (PENLAB)`, after 0 of 15 roll-outs converged.

The result stays partial. The check validates the authors' released certificate on our Octave rebuild of their data. The solve itself, which needs PENBMI (commercial), was not reproduced with the free solver, and the LASA experiments were not run.
