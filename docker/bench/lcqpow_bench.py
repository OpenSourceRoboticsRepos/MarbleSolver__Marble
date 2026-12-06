"""Run LCQPow (qpOASES dense) and Marble's Python binding on the MacMPEC LCQPs
exported by macmpec_bench.jl, then merge with the Julia results (Marble.jl and
IPOPT-Scholtes) into one comparison table.

usage: python lcqpow_bench.py <outdir>
"""
import csv
import glob
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, "/opt/LCQPow/build/interfaces/python")
import lcqpow  # noqa: E402
import marble  # noqa: E402

OUT = sys.argv[1] if len(sys.argv) > 1 else "/results"
FEAS_TOL = 1e-5
INF = 1e20

MARBLE_OPTS = dict(convergence_kkt_norm=1e-6, convergence_eq_violation=1e-8,
                   convergence_ineq_violation=1e-8, convergence_comp_violation=1e-8,
                   penalty_initial=10.0, penalty_scaling=10.0, penalty_max=1e7,
                   relaxation_initial=0.1, relaxation_scaling=0.5, relaxation_min=1e-9,
                   verbosity=0)


def mat(d, k, n):
    a = np.asarray(d[k], dtype=float)
    return a.reshape(-1, n) if a.size else np.zeros((0, n))


def load(f):
    d = json.load(open(f))
    n = d["n"]
    P = dict(name=d["name"], fstar=d["fstar"], sense=d["sense"], n=n,
             Q=mat(d, "Q", n), q=np.asarray(d["q"], float), c0=d["c0"],
             Je=mat(d, "Je", n), be=np.asarray(d["be"], float),
             Ji=mat(d, "Ji", n), bi=np.asarray(d["bi"], float),
             L=mat(d, "L", n), l=np.asarray(d["l"], float),
             R=mat(d, "R", n), r=np.asarray(d["r"], float))
    return P


def objval(P, z):
    return P["sense"] * (0.5 * z @ P["Q"] @ z + P["q"] @ z + P["c0"])


def viol(P, z):
    ve = np.max(np.abs(P["Je"] @ z + P["be"])) if P["be"].size else 0.0
    vi = max(0.0, -np.min(P["Ji"] @ z + P["bi"])) if P["bi"].size else 0.0
    if P["l"].size:
        a = P["L"] @ z + P["l"]
        b = P["R"] @ z + P["r"]
        vc = np.max(np.maximum.reduce([-a, -b, np.minimum(np.abs(a), np.abs(b))]))
    else:
        vc = 0.0
    return max(ve, vi, vc)


def is_global(f, fstar, feas):
    return feas and fstar is not None and abs(f - fstar) <= 1e-3 * max(1.0, abs(fstar))


def rowmajor_for_eigen(M):
    """LCQPow's pybind wrapper passes Eigen::MatrixXd::data() (column-major) to a
    C++ API expecting row-major dense arrays, so any non-square L/R/A would be read
    transposed (the upstream examples only use 1-row L/R). Return a matrix whose
    column-major buffer equals M's row-major buffer."""
    M = np.ascontiguousarray(M, dtype=float)
    return np.reshape(M.ravel(order="C"), M.shape, order="F")


def run_lcqpow(P, reps=3):
    n = P["n"]
    A = np.vstack([P["Je"], P["Ji"]])
    lbA = np.concatenate([-P["be"], -P["bi"]])
    ubA = np.concatenate([-P["be"], np.full(P["bi"].size, INF)])
    nC = A.shape[0]
    nComp = P["L"].shape[0]
    best, out = np.inf, None
    for _ in range(reps):
        lcqp = lcqpow.LCQProblem(nV=n, nC=nC, nComp=nComp)
        opts = lcqpow.Options()
        opts.setPrintLevel(0)
        opts.setQPSolver(lcqpow.QPSolver.QPOASES_DENSE)
        lcqp.setOptions(opts)
        kw = dict(Q=rowmajor_for_eigen(P["Q"]), g=P["q"], L=rowmajor_for_eigen(P["L"]), R=rowmajor_for_eigen(P["R"]),
                  lbL=-P["l"], ubL=np.full(nComp, INF), lbR=-P["r"], ubR=np.full(nComp, INF),
                  x0=np.zeros(n))
        if nC:
            kw.update(A=rowmajor_for_eigen(A), lbA=lbA, ubA=ubA)
        rv = lcqp.loadLCQP(**kw)
        if rv != lcqpow.ReturnValue.SUCCESSFUL_RETURN:
            return None, False, np.nan, f"load:{rv}"
        t0 = time.perf_counter()
        rv = lcqp.runSolver()
        t = time.perf_counter() - t0
        if t < best:
            best = t
            out = (np.asarray(lcqp.getPrimalSolution()), rv == lcqpow.ReturnValue.SUCCESSFUL_RETURN, str(rv))
    return out[0], out[1], best, out[2]


def run_marble_py(P, reps=3):
    best, z = np.inf, None
    for _ in range(reps):
        s = marble.Solver()
        s.setup(P["Q"], P["q"], P["c0"], J_eq=P["Je"], b_eq=P["be"], J_ineq=P["Ji"], b_ineq=P["bi"],
                L=P["L"], l=P["l"], R=P["R"], r=P["r"], **MARBLE_OPTS)
        t0 = time.perf_counter()
        try:
            res = s.solve()
        except RuntimeError as e:  # e.g. "Linesearch failed for all regularization values!"
            return np.zeros(P["n"]), np.nan
        t = time.perf_counter() - t0
        if t < best:
            best, z = t, np.asarray(res.z)
    return z, best


def main():
    jl = {r["problem"]: r for r in csv.DictReader(open(os.path.join(OUT, "macmpec_julia.csv")))}
    order = list(jl.keys())
    probs = {os.path.basename(f)[:-5]: f for f in glob.glob(os.path.join(OUT, "problems", "*.json"))}
    rows = []
    hdr = f"{'problem':12s} {'nz':>4s} {'ncc':>4s} | {'f* MacMPEC':>11s} | {'Marble.jl':>22s} | {'Marble.py':>22s} | {'LCQPow':>22s} | {'IPOPT-Scholtes':>22s}"
    print(hdr)
    print("-" * len(hdr))
    for name in order:
        if name not in probs:
            print(f"{name:12s} (not loadable from MacMPEC.jl translation - skipped)")
            continue
        P = load(probs[name])
        fstar = P["fstar"]
        zl, okl, tl, stl = run_lcqpow(P)
        if zl is None:
            fl, feasl = np.nan, False
        else:
            fl, feasl = objval(P, zl), viol(P, zl) <= FEAS_TOL
        zm, tm = run_marble_py(P)
        fm, feasm = objval(P, zm), viol(P, zm) <= FEAS_TOL
        j = jl[name]
        r = dict(problem=name, nz=P["n"], ncc=P["L"].shape[0], fstar=fstar,
                 marble_jl_obj=float(j["marble_obj"]), marble_jl_feas=j["marble_feas"] == "true",
                 marble_jl_global=j["marble_global"] == "true", marble_jl_ms=1e3 * float(j["marble_time"]),
                 marble_py_obj=fm, marble_py_feas=feasm, marble_py_global=is_global(fm, fstar, feasm), marble_py_ms=1e3 * tm,
                 lcqpow_obj=fl, lcqpow_feas=feasl, lcqpow_global=is_global(fl, fstar, feasl), lcqpow_ms=1e3 * tl, lcqpow_status=stl,
                 ipopt_obj=float(j["ipopt_obj"]), ipopt_feas=j["ipopt_feas"] == "true",
                 ipopt_global=j["ipopt_global"] == "true", ipopt_ms=1e3 * float(j["ipopt_time"]))
        rows.append(r)

        def cell(p):
            flag = ("G" if r[p + "_global"] else "F") if r[p + "_feas"] else "x"
            return f"{flag} {r[p + '_obj']:11.5g} {r[p + '_ms']:7.2f}ms"
        fs = f"{fstar:11.5g}" if fstar is not None else f"{'?':>11s}"
        print(f"{name:12s} {P['n']:4d} {r['ncc']:4d} | {fs} | {cell('marble_jl')} | {cell('marble_py')} | {cell('lcqpow')} | {cell('ipopt')}")
    with open(os.path.join(OUT, "macmpec_all.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    N = len(rows)
    print(f"\n[bench] {N}/{len(order)} of the paper's MacMPEC LCQPs could be loaded and were solved by all solvers")
    print("\n(G = feasible and within 1e-3 rel. of the MacMPEC best-known objective, F = feasible only, x = infeasible; time = min of 3 solves)")
    summary = {}
    for p, lab in [("marble_jl", "Marble (Julia)"), ("marble_py", "Marble (Python)"), ("lcqpow", "LCQPow/qpOASES"), ("ipopt", "IPOPT-Scholtes")]:
        nf = sum(r[p + "_feas"] for r in rows)
        ng = sum(r[p + "_global"] for r in rows)
        times = [r[p + "_ms"] for r in rows if np.isfinite(r[p + "_ms"])]
        summary[p] = (int(nf), int(ng))
        print(f"[bench] {lab:16s} feasible {nf:2d}/{N}  best-known {ng:2d}/{N}  total {sum(times):9.1f} ms  median {np.median(times):7.2f} ms")
    # Dolan-More style: fraction of problems where each solver is fastest among feasible solvers
    fastest = {p: 0 for p in ["marble_jl", "lcqpow", "ipopt"]}
    for r in rows:
        cand = {p: r[p + "_ms"] for p in fastest if r[p + "_feas"] and np.isfinite(r[p + "_ms"])}
        if cand:
            fastest[min(cand, key=cand.get)] += 1
    print("[bench] fastest feasible solver count (Marble.jl / LCQPow / IPOPT): "
          f"{fastest['marble_jl']} / {fastest['lcqpow']} / {fastest['ipopt']} of {N}")
    no_worse = sum(1 for r in rows if r["marble_jl_feas"] and (not r["lcqpow_feas"] or r["marble_jl_obj"] <= r["lcqpow_obj"] + 1e-3 * max(1.0, abs(r["lcqpow_obj"]))))
    print(f"[bench] Marble.jl objective matches or beats LCQPow on {no_worse}/{N}")
    json.dump({"N": N, "N_paper": len(order), "summary": summary, "fastest": fastest, "marble_no_worse_than_lcqpow": int(no_worse)},
              open(os.path.join(OUT, "summary.json"), "w"))


if __name__ == "__main__":
    main()
