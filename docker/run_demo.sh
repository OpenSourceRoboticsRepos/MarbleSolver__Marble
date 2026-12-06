#!/bin/bash
# OSRR demo for Marble (RAL 2026): unit tests + examples + MacMPEC LCQP benchmark.
set -u
OUT=${OUT:-/results}
mkdir -p "$OUT"
fail=0
echo "[demo] host load: $(cat /proc/loadavg)"
echo "[demo] === 1/4 Python unit tests (python/tests/test_marble.py) ==="
(cd /tmp && python /marble/python/tests/test_marble.py -v 2>&1 | tail -22) | tee "$OUT/python_tests.log"
grep -q "^OK" "$OUT/python_tests.log" || { echo "[demo] python tests FAILED"; fail=1; }

echo "[demo] === 2/4 Julia unit tests (julia/test/runtests.jl) ==="
julia /marble/julia/test/runtests.jl 2>&1 | tail -8 | tee "$OUT/julia_tests.log"
grep -Eq "Marble +\| +[0-9]+ +[0-9]+ " "$OUT/julia_tests.log" && ! grep -Eq "Fail|Error" "$OUT/julia_tests.log" \
  || { echo "[demo] julia tests FAILED"; fail=1; }

echo "[demo] === 3/4 Example python/examples/simple_test.py (expect z=[1,1,0,1], obj=3) ==="
python /marble/python/examples/simple_test.py 2>&1 | tail -8

echo "[demo] === 4/4 MacMPEC LCQP benchmark (39 problems, paper Sec. V-A) ==="
echo "[demo] host load: $(cat /proc/loadavg)"
julia /opt/osrr_bench/macmpec_bench.jl "$OUT" 2>&1 | tee "$OUT/bench_julia.log" | grep -v "^\s*$" | tail -50
python /opt/osrr_bench/lcqpow_bench.py "$OUT" 2>&1 | tee "$OUT/bench_all.log"
echo "[demo] host load: $(cat /proc/loadavg)"

if [ -f "$OUT/summary.json" ]; then
  python - "$OUT/summary.json" <<'PY' || fail=1
import json, sys
s = json.load(open(sys.argv[1]))
nf, ng = s["summary"]["marble_jl"]
N = s["N"]
print(f"[demo] MacMPEC subset: {N}/{s['N_paper']} problems; Marble feasible {nf}/{N}, best-known {ng}/{N} (paper on all 39: 39 feasible, 38 global)")
sys.exit(0 if N >= 20 and nf >= 0.9 * N else 1)
PY
else
  echo "[demo] benchmark did not produce summary.json"; fail=1
fi
[ $fail -eq 0 ] && echo "[demo] RESULT: PASS" || echo "[demo] RESULT: FAIL"
