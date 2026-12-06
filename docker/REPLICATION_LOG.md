---
venue: RAL
year: 2026
repo: MarbleSolver__Marble
url: https://github.com/MarbleSolver/Marble
commit: 85c5cfa
paper: "Complementarity by Construction: A Lie-Group Approach to Solving Quadratic Programs With Linear Complementarity Constraints"
languages: C++ (core), Python (pybind11), Julia (CxxWrap)
ros: none
upstream_docker: Dockerfile works (julia:1.11, now Debian trixie / Python 3.13; builds Python + Julia bindings; omits scipy needed by the Python tests)
replication_files: CLAUDE.md, docker/Dockerfile.demo, docker/run_demo.sh, docker/bench/macmpec_bench.jl, docker/bench/lcqpow_bench.py
base_image: julia:1.11 (upstream Dockerfile) -> osrr/marblesolver__marble:upstream
gpu_required: "no"
data: "downloaded at build: MacMPEC.jl (JuMP translations of MacMPEC, git 6e1375a, ~5 MB) and LCQPow (git 951ce37) for the baseline"
demo: "Python + Julia unit tests, python simple_test example, and the paper's MacMPEC LCQP benchmark (Sec. V-A, 39-problem LCQPTest list) with Marble (Julia + Python, Table I parameters) vs LCQPow/qpOASES vs IPOPT+Scholtes relaxation, z0 = 0"
run_command: docker build --progress=plain -t osrr/marblesolver__marble:upstream . && docker build --progress=plain -f docker/Dockerfile.demo -t osrr/marblesolver__marble:demo . && docker run --rm --cpus=3 --name osrr_marble -v $PWD/out:/results osrr/marblesolver__marble:demo
result: partial
result_detail: "[demo] RESULT: PASS; unit tests Python 16/16 OK, Julia 16/16 pass; MacMPEC: only 23/39 paper problems loadable (MacMPEC.jl translation broken for 16). On the 23, Marble 21 feasible / 19 at best-known optimum (paper: 39/39, 38/39), LCQPow 19/16, IPOPT-Scholtes 20/19; Marble fastest on 12/23 (LCQPow 10, IPOPT 0), median 0.08 ms vs LCQPow 0.07 ms vs IPOPT 29 ms (load ~5-10); robotics Table II not reproducible (code unreleased, Gurobi commercial)"
fixes: "added scipy for the Python tests; LCQPow with pybind11 submodule bumped v2.8 -> v2.13.6 (Python 3.13) and CMAKE_POLICY_VERSION_MINIMUM=3.5 (pip CMake 4.x vs old osqp/gtest ExternalProjects); worked around the LCQPow Python binding passing column-major Eigen buffers as row-major (non-square L/R/A transposed); rewrote MacMPEC.jl complementarity lines (the translation drops the 0<=A / B>=0 bounds and some don't parse) and the `x >= 0 <= u` variable bounds; Python tests run outside python/ so the built marble package (not the source dir) is imported"
image_size: 2.69 GB (demo), 1.92 GB (upstream)
build_minutes: 6
work_minutes: 75
date: "2026-12-06"
---

## Summary

Marble is a C++ solver for QPs with linear complementarity constraints (LCQPs), with Python and Julia bindings. The upstream Dockerfile builds unchanged. Both unit-test suites pass (Python 16/16, Julia 16/16), and the example returns the known optimum.

The repo contains none of the paper's benchmark code. The docs site says the paper examples are "not up yet", and TODO.md lists hopper, rocket and quadrotor as to-do. So I rebuilt the paper's MacMPEC experiment (Sec. V-A) from public sources:

- **Problem set:** the 39-problem list, taken from LCQPow's benchmark repo hallfjonas/LCQPTest. The JuMP models come from blegat/MacMPEC.jl.
- **Solvers:**
  - Marble (Julia and Python bindings, Table I parameters)
  - LCQPow with qpOASES dense, the open-source baseline of the paper
  - IPOPT with Scholtes relaxation, as an extra open-source NLP baseline

Only 23 of the 39 problems could be loaded, because MacMPEC.jl's translations are broken or missing data for 16 of them (details below). On those 23:

| solver | feasible | at MacMPEC best-known | total time | median |
|---|---|---|---|---|
| Marble (Julia) | 21/23 | 19/23 | 2.6 ms | 0.08 ms |
| Marble (Python) | 21/23 | 19/23 | 2.5 ms | 0.07 ms |
| LCQPow / qpOASES | 19/23 | 16/23 | 2.8 ms | 0.07 ms |
| IPOPT + Scholtes | 20/23 | 19/23 | 915.7 ms | 29 ms |

- **Speed:** Marble is the fastest feasible solver on 12/23 problems, LCQPow on 10, IPOPT on 0.
- **Objective:** Marble matches or beats LCQPow's objective on 20/23.
- **Paper claims:** the paper reports Marble feasible on 39/39 and global on 38/39, fastest on 69-72%, and matching or beating LCQPow on every problem. My subset reproduces the overall picture: Marble is more robust than LCQPow and at least as fast. It does not reproduce "feasible everywhere":
  - On ex9.2.2 and ex9.2.6 Marble stops with a complementarity violation of about 8e-5 while reporting `converged`. IPOPT also fails on both.
  - On sl1 Marble converges to a stationary point with objective 2500, while LCQPow and the known optimum give 1e-4.
  - On ex9.2.5 every solver finds 9, not the listed 6.

The paper's robotics problems (Table II: hopper, quadrotor gates, rocket catch) are not released, so they could not be run. Gurobi, the paper's global reference and baseline, is commercial and was not used; the MacMPEC best-known objective values serve as the "global" reference instead. Everything ran CPU-only.

## Repository

- **Core library** (`src/`, `include/`): the solver (Lie-group retraction for complementarity pairs, augmented Lagrangian, filter line search, QDLDL), plus problem, workspace and filter classes.
- **Bindings:**
  - `bindings/python_bindings.cpp` with `python/marble` (high-level `Solver.setup`)
  - `bindings/julia_bindings.cpp` with `julia/src` (`Marble.setup!`, which also accepts a JuMP model plus complementarity indices; there are also SOS1 and Lie reformulation helpers)
- **Tests:** `python/tests/test_marble.py` and `julia/test/runtests.jl`, the same 16 cases in each.
- **Examples:** only `simple_test` (Python and Julia).
- **Upstream Dockerfile:** FROM julia:1.11, installs CxxWrap.jl and pip cmake/pybind11/numpy, then runs `cmake --preset all`.

## Steps

1. **Upstream image.** `docker build .` first failed: IPv6 to registry-1.docker.io was unreachable. A plain `docker pull julia:1.11` fixed it. The rebuild succeeded in about 2 min; the `julia:1.11` image is now Debian trixie with Python 3.13 and CxxWrap 0.17.5.
   - `simple_test.py` converges: z = [1, 1, 6e-6, 1], obj = 3.00002.
   - `python -m unittest tests.test_marble` fails with `No module named scipy`. scipy is a declared dependency in pyproject.toml but is not installed in the Dockerfile.
2. **Paper benchmarks.** The repo has none, and the website points only to the paper. The paper (arXiv HTML) uses 39 MacMPEC LCQPs versus LCQPow and Gurobi, plus three robotics problems. That list is exactly the 39 `.m` files in hallfjonas/LCQPTest `MacMPEC/MacMPECMatlab`. Those MATLAB scripts need MATLAB and AMPL data parsing, so I used blegat/MacMPEC.jl's JuMP translations instead.
3. **`docker/Dockerfile.demo`** builds on the upstream image and adds:
   - scipy
   - LCQPow, compiled with its Python interface (MATLAB interface, tests, examples and docs off)
   - MacMPEC.jl
   - a Julia environment `/opt/bench` with Marble.jl (dev path), MacMPEC.jl, JuMP, Ipopt, JuMPConverter, JSON, CSV, DataFrames and Test

   Two build fixes were needed for LCQPow:
   - CMake 4.x (from pip) gave `CMake Error at CMakeLists.txt:2 (cmake_minimum_required)` in the osqp and gtest ExternalProjects. Fixed with `export CMAKE_POLICY_VERSION_MINIMUM=3.5`.
   - The pinned pybind11 (v2.8) is too old for Python 3.13, so the submodule was checked out at v2.13.6.
4. **First runs.**
   - The Python tests then failed with `cannot import name '_core'`, because running from `python/` imports the source package. They now run from /tmp with PYTHONPATH pointing at build/python.
   - JuMP raised `OptimizeNotCalled` in my IPOPT loop: I was querying values after modifying the model. Fixed in my script.
   - Marble threw `RuntimeError: Linesearch failed for all regularization values!` on bard1. Solver exceptions are now caught and counted as failures.
5. **MacMPEC.jl translation problems.**
   - **Complementarity bounds lost.** AMPL `0 <= A complements B >= 0` becomes `@constraint(model, A ⟂ B)` with both bounds dropped; bard1's multipliers come out free, so the problem was wrong and had no complementarity pairs.
   - **Some lines don't parse.** Examples are `0 <= A ⟂ y` (flp2, flp4) and the variable bound `x[..] >= 0 <= u[..]` (bard2).

   My loader therefore rewrites every `⟂` line into a call that records `0 <= A ⟂ B >= 0`. Two cases need special handling:
   - liswet's `X >= z ⟂ l` becomes A = X - z.
   - bilevel2m's AMPL `0 <= y <= U complements l` is a box (MCP) pair. It is split into l = lp - lm, 0 <= y ⟂ lp >= 0 and 0 <= U - y ⟂ lm >= 0.

   After this bard1 gives 17, matching the MacMPEC value. Still not loadable (16 problems):
   - liswet1-* and portfl-i-*: the data directories lack the scalar parameters (`K`, `NS`, ...)
   - qpec1 and qpec2: parameters `n`, `m`, `rr`, `ss` are not defined
   - bard2 and hs044-i: indexed params come out as 1-tuples (`*(::Tuple{Int64}, ::VariableRef)`)
   - flp4-*: the CSV files are malformed (`Cannot convert Int64 to String`)

   Fixing these would mean re-translating the AMPL data by hand, which is out of scope.
6. **Conversion to Marble form.** A JuMP-to-matrices converter (`to_qpcc`) builds Q, q, c0 (sign flipped for Max), equality rows, inequality rows (including variable bounds; a `>= 0` bound of a variable that is itself one side of a pair is dropped), and the L/l and R/r pairs. The matrices are exported as JSON for the Python side.
7. **Two bugs in the Python side, found because its first results disagreed with Julia.**
   - JSON.jl writes a Matrix column-major, so the matrices were read transposed. Fixed by writing rows explicitly.
   - LCQPow's pybind wrapper passes `Eigen::MatrixXd::data()` (column-major) to the C++ `loadLCQP(const double* Q, ..., L, R, A)`, which expects row-major arrays. Any non-square L, R or A is therefore silently transposed; the upstream examples only use 1-row L/R, which hides this. LCQPow first returned infeasible points on 18 of 23 problems, e.g. bard1 with R z + r = -4. `rowmajor_for_eigen()` passes a matrix whose column-major buffer equals the row-major data. After this, LCQPow solves the bilevel, ex9.2.4, ex9.2.6, sl1 and nash problems.
8. **Final build and run.** Rebuilt the demo image and ran the default CMD with `--cpus=3`. The run takes about 45 s.

## Result

Final run: host load 5.4-5.6 (1-min uptime) during the run. Times are the minimum of 3 solves, single thread. Marble uses the paper's Table I parameters: tolerances 1e-6 and 1e-8, rho up to 1e7, kappa down to 1e-9.

```
[demo] === 1/4 Python unit tests ===   Ran 16 tests in 0.003s  OK
[demo] === 2/4 Julia unit tests ===    Marble | 16 16 (Pass Total)
[demo] === 3/4 simple_test.py ===      [1. 1.000003 6.1e-06 1.000006] obj 3.000018
problem        nz  ncc |  f* MacMPEC |              Marble.jl |              Marble.py |                 LCQPow |         IPOPT-Scholtes
bard1           5    3 |          17 | G          17    0.07ms | G          17    0.07ms | x           2    0.04ms | G          17   38.66ms
bard1m          6    3 |          17 | G          17    0.12ms | G          17    0.11ms | x           2    0.05ms | G          17   62.12ms
bilevel2       20   12 |       -6600 | G       -6600    0.29ms | G       -6600    0.28ms | G       -6600    0.53ms | G       -6600   85.44ms
bilevel2m      24   12 |       -6600 | G       -6600    0.44ms | G       -6600    0.43ms | G       -6600    0.82ms | G       -6600   74.23ms
ex9.2.1        10    4 |          17 | G          17    0.09ms | G          17    0.09ms | F          25    0.09ms | G          17   54.74ms
ex9.2.2        10    4 |         100 | x         100    0.19ms | x         100    0.20ms | x      99.975    0.22ms | x      99.999   40.85ms
ex9.2.4         8    2 |         0.5 | G         0.5    0.07ms | G         0.5    0.07ms | G         0.5    0.08ms | G         0.5   28.34ms
ex9.2.5         8    3 |           6 | F           9    0.08ms | F           9    0.08ms | F           9    0.13ms | F           9   29.01ms
ex9.2.6        16    6 |          -1 | x    -0.99999    0.26ms | x    -0.99999    0.21ms | G          -1    0.13ms | x          -1   54.88ms
ex9.2.7        10    4 |          17 | G          17    0.09ms | G          17    0.09ms | F          25    0.08ms | G          17   54.42ms
flp2            4    2 |           0 | G -2.8422e-14    0.05ms | G -2.8422e-14    0.05ms | G           0    0.03ms | G  6.2528e-12   52.00ms
gauvin          3    2 |          20 | G          20    0.05ms | G          20    0.05ms | x     0.55052    0.04ms | G          20   28.77ms
jr1             2    1 |         0.5 | G         0.5    0.03ms | G         0.5    0.04ms | G         0.5    0.03ms | G         0.5   23.02ms
jr2             2    1 |         0.5 | G         0.5    0.04ms | G         0.5    0.04ms | G         0.5    0.05ms | G         0.5   22.96ms
kth2            2    1 |           0 | G       1e-09    0.03ms | G       1e-09    0.03ms | G  2.2204e-16    0.02ms | G -9.9732e-09   21.22ms
kth3            2    1 |         0.5 | G         0.5    0.03ms | G         0.5    0.04ms | G         0.5    0.05ms | G         0.5   22.30ms
nash1a..e       6    2 |  7.8886e-30 | G  3.9508e-19    0.06ms | G  3.9508e-19    0.06ms | G  1.5777e-30    0.07ms | G  1.3492e-17   ~25ms   (x5, identical from z0=0)
scholtes3       2    1 |         0.5 | G         0.5    0.09ms | G         0.5    0.07ms | G         0.5    0.07ms | G         0.5   32.98ms
sl1             8    3 |      0.0001 | F        2500    0.22ms | F        2500    0.22ms | G  0.00010404    0.04ms | x  0.00010001   63.67ms
(bard2, flp4-1..4, hs044-i, liswet1-050/100/200, portfl-i-1..6, qpec1, qpec2: not loadable from MacMPEC.jl - skipped)
(G = feasible (viol <= 1e-5) and within 1e-3 rel. of MacMPEC best-known, F = feasible only, x = infeasible)
[bench] Marble (Julia)   feasible 21/23  best-known 19/23  total       2.6 ms  median    0.08 ms
[bench] Marble (Python)  feasible 21/23  best-known 19/23  total       2.5 ms  median    0.07 ms
[bench] LCQPow/qpOASES   feasible 19/23  best-known 16/23  total       2.8 ms  median    0.07 ms
[bench] IPOPT-Scholtes   feasible 20/23  best-known 19/23  total     915.7 ms  median   29.01 ms
[bench] fastest feasible solver count (Marble.jl / LCQPow / IPOPT): 12 / 10 / 0 of 23
[bench] Marble.jl objective matches or beats LCQPow on 20/23
[demo] MacMPEC subset: 23/39 problems; Marble feasible 21/23, best-known 19/23 (paper on all 39: 39 feasible, 38 global)
[demo] RESULT: PASS
```

Marble's Julia and Python bindings give identical solutions. Marble's `converged` flag is true on all 23 problems, including the two where my independent check finds a complementarity violation of about 8e-5 (ex9.2.2, ex9.2.6). With the library's default options (relaxation_min 1e-7, tolerances 1e-4) those two end at about 2.5e-3. Outputs written to /results:

- `macmpec_julia.csv`
- `macmpec_all.csv`
- `summary.json`
- the per-problem JSON matrices under `problems/`
- logs

The PASS criterion is: both test suites pass, at least 20 problems are loaded, and Marble is feasible on at least 90% of them.

## How to reproduce

```
git clone -b osrr-replication https://github.com/OpenSourceRoboticsRepos/MarbleSolver__Marble.git
cd MarbleSolver__Marble
docker build --progress=plain -t osrr/marblesolver__marble:upstream .
docker build --progress=plain -f docker/Dockerfile.demo -t osrr/marblesolver__marble:demo .
docker run --rm --cpus=3 --name osrr_marble -v $PWD/out:/results osrr/marblesolver__marble:demo
```

Build logs, run logs and results are in /data/ecervera/replication_scratch/MarbleSolver__Marble (`build_upstream.log`, `build_demo*.log`, `run_final.log`, `out/`).

## Limitations / notes

- **Comparisons not run:**
  - Gurobi, commercial: no global-optimality certificate. MacMPEC best-known values are used as the reference instead.
  - Table II robotics problems: the code for the hopper, quadrotor gates and rocket catch is not released, so it could not be run.
  - PATH: it is an MCP/LCP solver, not an LCQP optimizer, so it does not apply here.
  - KNITRO and SNOPT were not needed; the paper doesn't use them.
- **MacMPEC coverage:** 23/39. The 16 missing problems include the largest ones (liswet1-200 with 602 vars, flp4-4, qpec), so this subset says little about scaling. Loading them would need a correct AMPL-to-JuMP translation of the data; AMPL itself is commercial.
- **Non-trivial translation layer.** My loader's rewrite of MacMPEC.jl complementarity lines assumes the AMPL `0 <= A complements B >= 0` semantics. I checked this against the AMPL sources for all 23 problems; bilevel2m's box pairs are handled as an MCP split.
- **nash1a-e** differ only in the AMPL start point. With z0 = 0, as in the paper, they are the same problem, which matches what the paper's setup implies.
- **LCQPow:**
  - Its Python wrapper has a row/column-major bug, worked around in my script. I did not modify LCQPow itself.
  - It still returns points on bard1, bard1m and gauvin that violate the sign constraints of L z + l / R z + r.
  - The LCQPow options are defaults (qpOASES dense), not tuned. The paper does not give LCQPow settings.
- **Timings** are single-threaded, `--cpus=3`, with the host shared (load 5-12). Sub-millisecond times are noisy, so the fastest-solver counts (12 vs 10) are not robust. IPOPT times include JuMP/MOI overhead and the 10-step Scholtes homotopy.
- No GPU is used or needed.
