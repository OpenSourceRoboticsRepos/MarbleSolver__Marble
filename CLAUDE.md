# CLAUDE.md

## What this is

Marble is a C++17 solver for quadratic programs with linear complementarity constraints (LCQP/QPCC), with Python (pybind11) and Julia (CxxWrap) bindings. It is the code for Bishop, Reich, Manchester, "Complementarity by Construction: A Lie-Group Approach to Solving Quadratic Programs With Linear Complementarity Constraints", RA-L 2026 (arXiv 2604.11991). It solves

    min 1/2 z'Qz + q'z + c0   s.t.  J_eq z + b_eq = 0,  J_ineq z + b_ineq >= 0,
                                    0 <= L z + l  ⟂  R z + r >= 0

by keeping each complementarity pair on a smooth manifold (a Lie-group retraction `1/2 (x + sqrt(x^2 + 4))` scaled by `sqrt(kappa)`), so complementarity holds "by construction". On top of that it runs an augmented-Lagrangian outer loop with a filter line search and drives the relaxation `kappa -> kappa_min`. Linear systems use QDLDL with AMD ordering and Ruiz equilibration.

## Build

The CMake presets `python`, `julia` and `all` build into `build/`. They need Eigen3, nlohmann-json, CMake >= 3.28, and pybind11 or Julia with CxxWrap.jl. QDLDL is fetched by FetchContent.

    cmake --preset all && cmake --build --preset all -- -j3
    # -> build/python/marble/_core*.so (+ staged pure-python package), build/lib/libmarble_julia.so

## Run

- Python: `PYTHONPATH=build/python python python/examples/simple_test.py`. Run the tests with `cd python && python -m unittest tests.test_marble` (they need scipy).
- Julia: `Marble.jl` lives in `julia/`. It loads `build/lib/libmarble_julia.so` through a Preferences default path. The tests are in `julia/test/runtests.jl`. `julia/examples/simple_test.jl` uses JuMP plus Revise.

## Architecture

- `include/`, `src/`:
  - `problem.*` holds the problem data in dense or sparse form, plus the residuals.
  - `workspace.*` holds the iterates, the KKT system and the scaling.
  - `filter.*` is the filter line search.
  - `solver.*` holds the main algorithm, `Solver::Options` and `SolveResult` (converged, iterations, z, multipliers, times).
- `bindings/python_bindings.cpp` and `python/marble/__init__.py` provide the high-level `marble.Solver().setup(Q, q, c0, J_eq=..., L=..., ...)`.
- `bindings/julia_bindings.cpp` and `julia/src/Marble.jl` provide `Marble.setup!(solver, Q, q, c0; ...)`. `setup!` also accepts a JuMP model plus complementarity index pairs (`jump_mpcc.jl`, `conversion.jl`). The same files hold `reformulate_sos1` (an MIP reference with SOS1) and `reformulate_lie` (an NLP form).
- The paper's benchmarks are not in the repo. Its robotics examples (hopper, quadrotor gates, rocket catch) are listed as TODO and the website says they are not released yet.

## Docker (OSRR replication)

- The upstream `Dockerfile` (FROM julia:1.11, now Debian trixie with Python 3.13) is kept untouched and builds as is. Tag it `osrr/marblesolver__marble:upstream`.
- `docker/Dockerfile.demo` is layered on top of it and adds:
  - scipy
  - LCQPow (the open-source baseline of the paper), with its pybind11 submodule moved to v2.13.6 so it builds for Python 3.13
  - MacMPEC.jl, JuMP, Ipopt and JuMPConverter
- `docker/run_demo.sh` is the default CMD. It runs the Python and Julia unit tests, the Python example, and the MacMPEC benchmark, then prints `[demo] RESULT: PASS|FAIL`.
- `docker/bench/macmpec_bench.jl` loads the paper's 39 MacMPEC LCQPs (the LCQPTest list) from the MacMPEC.jl JuMP translations and converts them to Marble form. It then solves each problem with Marble.jl (Table I parameters) and with IPOPT plus Scholtes relaxation, and exports the matrices as JSON.
- `docker/bench/lcqpow_bench.py` runs LCQPow (qpOASES dense) and Marble's Python binding on the same matrices and prints the merged table and summary.

Build and run:

    docker build --progress=plain -t osrr/marblesolver__marble:upstream .
    docker build --progress=plain -f docker/Dockerfile.demo -t osrr/marblesolver__marble:demo .
    docker run --rm --cpus=3 --name osrr_marble -v $PWD/out:/results osrr/marblesolver__marble:demo
