#### CPU-only, headless GNU Octave image for ABC-DS
#### (Learning Barrier-Certified Polynomial Dynamical Systems for Obstacle Avoidance with Robots, ICRA 2024).
####
#### Upstream targets MATLAB R2023a + YALMIP + PENBMI (commercial) + MOSEK/Gurobi (commercial).
#### This image replaces them with free software only:
####   GNU Octave 8.4 (Ubuntu 24.04) + octave-signal, YALMIP (pinned), SeDuMi (pinned, convex SOS
####   pre-stage) and PENLAB (pinned, GPLv3 BMI solver by the PENBMI authors) for the bilinear
####   main problem (f, V, B jointly). MATLAB-only built-ins (append, replace, datetime, readtable,
####   lowpass, sym/vpa) are bypassed by small Octave shims in docker/octave_shims and by the demo
####   driver docker/abcds_demo.m; no upstream file is modified.
####
#### Build (from the repository root; at most 3 parallel jobs):
####   docker build --progress=plain -t osrr/martinschonger__abc-ds:demo .
####
#### Run the default demo (seconds): loads the 14 bundled Franka recordings of the robot `two_obstacle`
#### scenario (main2.m default) with an Octave port of the MATLAB preprocessing, then verifies the
#### authors' PENBMI result in output/2023-09-28_025714_result.json: B > 0 on the obstacle, B <= 0 on the
#### initial set and demonstrations, V > 0 and dV/dt < 0 on a grid, ode45 roll-outs from all
#### demonstration starts converge and never enter the obstacle; prints "[demo] RESULT: PASS|FAIL":
####   docker run --rm --cpus=3 -e NVIDIA_VISIBLE_DEVICES=void --name osrr_abcds \
####     osrr/martinschonger__abc-ds:demo
#### Re-solve with free solvers (upstream fvb.m: convex pre-stage deg_f=1 with SeDuMi, then the BMI
#### deg_f=5, deg_V=2, deg_B=4 with PENLAB instead of PENBMI; ~10-15 min per PENLAB outer iteration):
####   docker run --rm --cpus=3 -e NVIDIA_VISIBLE_DEVICES=void --name osrr_abcds \
####     -e ABCDS_MODE=solve -e ABCDS_MAX_OUTER=10 osrr/martinschonger__abc-ds:demo
#### Options (environment variables):
####   -e ABCDS_MODE=check|solve            default check
####   -e ABCDS_SCENARIO=two_obstacle|box   robot scenario for solve (default two_obstacle)
####   -e ABCDS_MAX_OUTER=100               PENLAB outer iterations (paper PENBMI: PBM_MAX_ITER=100)
####   -e ABCDS_MAX_INNER=250               PENLAB inner iterations (paper PENBMI: UM_MAX_ITER=250)
####   -e ABCDS_OUTPUT=/path                where abcds_report.json goes (default: a fresh temp dir)

FROM ubuntu:24.04

ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
        octave octave-signal octave-dev libopenblas-dev git ca-certificates build-essential \
    && rm -rf /var/lib/apt/lists/*

ARG YALMIP_COMMIT=4a9a99747cf850bc3234e1d7e4a98670d91ad5a8
ARG SEDUMI_COMMIT=daef0b7ee87c727a6d97bc1ca892f48b599166d7
ARG PENLAB_COMMIT=dc4ab6e4278a1f5c565b013077ca7d84d4757dec
ENV MAKEFLAGS=-j3 OPENBLAS_NUM_THREADS=3

WORKDIR /opt/solvers
RUN git clone https://github.com/yalmip/YALMIP.git yalmip && git -C yalmip checkout -q ${YALMIP_COMMIT} \
    && git clone https://github.com/sqlp/sedumi.git sedumi && git -C sedumi checkout -q ${SEDUMI_COMMIT} \
    && git clone https://github.com/kocvara/penlab.git penlab && git -C penlab checkout -q ${PENLAB_COMMIT} \
    && rm -rf yalmip/.git sedumi/.git penlab/.git

# SeDuMi and PENLAB MEX files built for Octave (the shipped .mexa64 are MATLAB binaries).
RUN cd /opt/solvers/sedumi && octave-cli --no-gui --eval "install_sedumi('-nopath')" \
    && cd /opt/solvers/penlab/source \
    && for f in mexsumsparse mextrcolumn mextrdsdsmat; do mkoctfile --mex -O2 -o ${f}.mex ${f}.c; done \
    && rm -f /opt/solvers/penlab/source/*.mexa64

# After the PENLAB solve the YALMIP monomial table can hold the same monomial more than once, so
# recovermonoms (used by replace() in fvb.m) gets several matches; any of them is the same monomial.
# YALMIP's sdisplay looks up every sdpvar in the caller workspace via struct(<name>); under
# Octave an sdpvar held in `ans` (left by eval() in file2poly.m) breaks that lookup. Skip `ans`.
RUN sed -i "s/if strcmp(W(i).class,'sdpvar') || strcmp(W(i).class,'ncvar')/if (strcmp(W(i).class,'sdpvar') || strcmp(W(i).class,'ncvar')) \&\& ~strcmp(W(i).name,'ans')/" \
        /opt/solvers/yalmip/extras/sdisplay.m \
    && grep -q "~strcmp(W(i).name,'ans')" /opt/solvers/yalmip/extras/sdisplay.m \
    && sed -i 's/monom.lmi_variables = \[monom.lmi_variables previous_variable\];/monom.lmi_variables = [monom.lmi_variables previous_variable(1)];/' \
        /opt/solvers/yalmip/@sdpvar/recovermonoms.m \
    && grep -q "previous_variable(1)\];" /opt/solvers/yalmip/@sdpvar/recovermonoms.m

# PENLAB's classdef initialises the property `allopts` from its own Constant `penlab.defopts`;
# Octave recurses on that self-reference while loading the class (max_stack_depth / "no such
# file"). Initialise it in the constructor instead.
RUN f=/opt/solvers/penlab/source/@penlab/penlab.m \
    && sed -i 's/^    allopts = penlab.defopts(1);/    allopts = [];/' $f \
    && sed -i 's/^    function obj = penlab(penm)$/    function obj = penlab(penm)\n      obj.allopts = penlab.defopts(1);/' $f \
    && grep -q "^      obj.allopts = penlab.defopts(1);" $f

WORKDIR /opt/abc-ds
COPY . /opt/abc-ds

RUN useradd -m -s /bin/bash abcds
USER abcds
ENV ABCDS_ROOT=/opt/abc-ds
CMD ["octave-cli", "--no-gui", "--no-window-system", "/opt/abc-ds/docker/abcds_demo.m"]
