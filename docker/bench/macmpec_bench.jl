# MacMPEC LCQP benchmark (OSRR replication of Marble, RAL 2026, Sec. V-A).
#
# The 39 LCQPs are the ones used by LCQPow's benchmark (hallfjonas/LCQPTest,
# MacMPEC/MacMPECMatlab) which the Marble paper compares against. The JuMP
# translations come from blegat/MacMPEC.jl. Each model is converted to Marble's
# matrix form
#     min 1/2 z'Qz + q'z + c0  s.t.  J_eq z + b_eq = 0,  J_ineq z + b_ineq >= 0,
#                                    0 <= L z + l  ⟂  R z + r >= 0
# then solved from z0 = 0 by
#   * Marble (Julia binding), Table I parameters of the paper
#   * IPOPT with Scholtes relaxation  a_i b_i <= t,  t = 1 ... 1e-9 (warm-started)
# The matrix data is also exported (JSON) so that lcqpow_bench.py can run
# LCQPow and Marble's Python binding on exactly the same problems.
#
# usage: julia macmpec_bench.jl <outdir>

using JuMP, Ipopt, JuMPConverter, MacMPEC, Marble
using SparseArrays, LinearAlgebra, Printf, JSON, CSV, DataFrames
const MOI = JuMP.MOI

const OUT = length(ARGS) >= 1 ? ARGS[1] : "/results"
mkpath(OUT); mkpath(joinpath(OUT, "problems"))

const JUMP_DIR = joinpath(dirname(dirname(pathof(MacMPEC))), "data", "jump")

const PROBLEMS = ["bard1", "bard1m", "bard2", "bilevel2", "bilevel2m",
    "ex9.2.1", "ex9.2.2", "ex9.2.4", "ex9.2.5", "ex9.2.6", "ex9.2.7",
    "flp2", "flp4-1", "flp4-2", "flp4-3", "flp4-4", "gauvin", "hs044-i",
    "jr1", "jr2", "kth2", "kth3", "liswet1-050", "liswet1-100", "liswet1-200",
    "nash1a", "nash1b", "nash1c", "nash1d", "nash1e",
    "portfl-i-1", "portfl-i-2", "portfl-i-3", "portfl-i-4", "portfl-i-6",
    "qpec1", "qpec2", "scholtes3", "sl1"]

# ---------------------------------------------------------------- loading
# The MacMPEC.jl JuMP translation of AMPL `complements` is lossy: AMPL's
#   name: 0 <= A  complements  B >= 0
# becomes `@constraint(model, name, A ⟂ B)` with the `0 <=`/`>= 0` bounds of A
# and B dropped (e.g. bard1's multipliers l are free) and some lines
# (`0 <= A ⟂ y`, flp2/flp4) do not even parse in current JuMP. For the 39 LCQPs
# every AMPL complementarity is `0 <= A complements B >= 0` except bilevel2m's
# `0 <= y <= U complements l` (mixed/box pairs) and liswet's `0 <= l complements
# X >= z` (i.e. B = X - z). We therefore rewrite every `⟂` line into a call that
# records the pair (A, B) with that semantics; the box pairs are split as
#   l = lp - lm,  0 <= y ⟂ lp >= 0,  0 <= U - y ⟂ lm >= 0.
const CC_RE = r"^(\s*)@constraint\(model, ([A-Za-z_][A-Za-z_0-9]*(?:\[[^\]]*\])?), (.*)\)\s*$"

function rewrite_cc(src::AbstractString)
    out = String[]
    for line in split(src, '\n')
        # translation bug 2: `@variable(model, x[..] >= 0 <= u[..])` (AMPL `>= 0, <= u`)
        mv = match(r"^(\s*)@variable\(model, (.+?) >= ([^<>=]+?) <= ([^<>=]+)\)\s*$", line)
        if mv !== nothing
            line = "$(mv[1])@variable(model, $(mv[3]) <= $(mv[2]) <= $(mv[4]))"
        end
        if occursin("⟂", line)
            mt = match(CC_RE, line)
            mt === nothing && error("cannot parse complementarity line: $line")
            ind, name, body = mt.captures
            lhs, rhs = strip.(split(body, " ⟂ "))
            lhs = replace(lhs, r"^0 <= " => "")
            if occursin(" <= ", lhs)            # 0 <= y <= U complements l  (box / MCP)
                y, U = strip.(split(lhs, " <= "))
                push!(out, "$(ind)@expression(model, $name, _ccbox!(model, $y, $U, $rhs))")
            elseif occursin(" >= ", lhs)        # 0 <= X >= z  ->  A = X - z
                X, Z = strip.(split(lhs, " >= "))
                push!(out, "$(ind)@expression(model, $name, _cc!(($X) - ($Z), $rhs))")
            else
                push!(out, "$(ind)@expression(model, $name, _cc!($lhs, $rhs))")
            end
        else
            push!(out, line)
        end
    end
    return join(out, '\n')
end

const CC_PRELUDE = quote
    const _CCS = Tuple{AffExpr,AffExpr}[]
    _aff(x) = AffExpr(0.0) + x
    _cc!(a, b) = (push!(_CCS, (_aff(a), _aff(b))); 0.0)
    function _ccbox!(model, y, U, l)
        lp = @variable(model, lower_bound = 0.0); lm = @variable(model, lower_bound = 0.0)
        @constraint(model, l == lp - lm)
        push!(_CCS, (_aff(y), _aff(lp))); push!(_CCS, (_aff(U - y), _aff(lm)))
        return 0.0
    end
end

function load_model(name)
    p = MacMPEC.problem(name)
    modfile = joinpath(JUMP_DIR, replace(p.mod_file, ".mod" => ".jl"))
    m = Module()
    Core.eval(m, :(using JuMP, JuMPConverter))   # separately: macros below need JuMP loaded
    Core.eval(m, CC_PRELUDE)
    Base.include_string(m, rewrite_cc(read(modfile, String)), modfile)
    datdir = p.dat_file === nothing ? "" : joinpath(JUMP_DIR, replace(p.dat_file, ".dat" => ""))
    model = if p.dat_file !== nothing && isdir(datdir)
        Base.invokelatest(m.build_model, datdir)
    elseif startswith(name, "nash1")
        # nash1a..e differ only in the AMPL start point (iptx*), which is unused
        # by the model and irrelevant here since every solver starts from z = 0
        Base.invokelatest(m.build_model; InitPoints = 1:1, iptx1 = [0.0], iptx2 = [0.0])
    else
        Base.invokelatest(m.build_model)
    end
    return model, p, copy(m._CCS)
end

# ---------------------------------------------------------------- conversion
struct QPCC
    Q::SparseMatrixCSC{Float64,Int}; q::Vector{Float64}; c0::Float64; sense::Float64
    Je::SparseMatrixCSC{Float64,Int}; be::Vector{Float64}
    Ji::SparseMatrixCSC{Float64,Int}; bi::Vector{Float64}
    L::SparseMatrixCSC{Float64,Int}; l::Vector{Float64}
    R::SparseMatrixCSC{Float64,Int}; r::Vector{Float64}
end

function to_qpcc(model, ccs)
    vars = all_variables(model)
    n = length(vars)
    idx = Dict(v => i for (i, v) in enumerate(vars))
    s = objective_sense(model) == MAX_SENSE ? -1.0 : 1.0
    f = objective_function(model)
    Q = zeros(n, n); q = zeros(n)
    aff = f
    if f isa QuadExpr
        for (pr, c) in f.terms
            i, j = idx[pr.a], idx[pr.b]
            if i == j
                Q[i, i] += 2c
            else
                Q[i, j] += c; Q[j, i] += c
            end
        end
        aff = f.aff
    elseif f isa VariableRef
        aff = AffExpr(0.0, f => 1.0)
    elseif !(f isa AffExpr)
        error("unsupported objective $(typeof(f))")
    end
    for (v, c) in aff.terms; q[idx[v]] += c; end
    c0 = aff.constant

    rows(rowsvec) = (A = spzeros(length(rowsvec), n);
                     for (k, (terms, _)) in enumerate(rowsvec), (i, c) in terms; A[k, i] += c; end;
                     (A, [b for (_, b) in rowsvec]))
    affrow(e::AffExpr, sgn = 1.0, shift = 0.0) =
        ([(idx[v], sgn * c) for (v, c) in e.terms], sgn * e.constant + shift)

    eqs = Any[]; ineqs = Any[]; Ls = Any[]; Rs = Any[]
    # complementarity pairs 0 <= A ⟂ B >= 0 recorded by load_model
    # (a plain `x >= 0` bound of a variable that is itself one side of a pair is
    # dropped: it is already enforced by the pair)
    compl_lb_vars = Set{VariableRef}()
    issinglevar(e) = length(e.terms) == 1 && e.constant == 0.0 && first(values(e.terms)) == 1.0
    for (A, B) in ccs
        push!(Ls, affrow(A)); push!(Rs, affrow(B))
        for e in (A, B)
            issinglevar(e) && push!(compl_lb_vars, first(keys(e.terms)))
        end
    end
    for (F, S) in list_of_constraint_types(model)
        S <: MOI.Complements && error("unexpected MOI.Complements constraint")
        for c in all_constraints(model, F, S)
            o = constraint_object(c)
            if F == VariableRef
                v = o.func
                if S <: MOI.GreaterThan
                    (v in compl_lb_vars && o.set.lower == 0.0) && continue   # already enforced by a pair
                    push!(ineqs, ([(idx[v], 1.0)], -o.set.lower))
                elseif S <: MOI.LessThan
                    push!(ineqs, ([(idx[v], -1.0)], o.set.upper))
                elseif S <: MOI.EqualTo
                    push!(eqs, ([(idx[v], 1.0)], -o.set.value))
                elseif S <: MOI.Interval
                    push!(ineqs, ([(idx[v], 1.0)], -o.set.lower))
                    push!(ineqs, ([(idx[v], -1.0)], o.set.upper))
                else
                    error("unsupported bound $S")
                end
            elseif F == AffExpr
                e = o.func
                if S <: MOI.EqualTo
                    push!(eqs, affrow(e, 1.0, -o.set.value))
                elseif S <: MOI.GreaterThan
                    push!(ineqs, affrow(e, 1.0, -o.set.lower))
                elseif S <: MOI.LessThan
                    push!(ineqs, affrow(e, -1.0, o.set.upper))
                elseif S <: MOI.Interval
                    push!(ineqs, affrow(e, 1.0, -o.set.lower))
                    push!(ineqs, affrow(e, -1.0, o.set.upper))
                else
                    error("unsupported set $S")
                end
            else
                error("unsupported constraint type $F in $S")
            end
        end
    end
    Je, be = rows(eqs); Ji, bi = rows(ineqs); L, l = rows(Ls); R, r = rows(Rs)
    return QPCC(sparse(s .* Q), s .* q, s * c0, s, Je, be, Ji, bi, L, l, R, r)
end

nz(p::QPCC) = length(p.q)
objval(p::QPCC, z) = p.sense * (0.5 * dot(z, p.Q * z) + dot(p.q, z) + p.c0)  # original sense
function violations(p::QPCC, z)
    ve = isempty(p.be) ? 0.0 : maximum(abs, p.Je * z .+ p.be)
    vi = isempty(p.bi) ? 0.0 : max(0.0, -minimum(p.Ji * z .+ p.bi))
    if isempty(p.l)
        vc = 0.0
    else
        a = p.L * z .+ p.l; b = p.R * z .+ p.r
        vc = maximum(max.(-a, -b, min.(abs.(a), abs.(b))))
    end
    return ve, vi, vc
end

# ---------------------------------------------------------------- solvers
const MARBLE_OPTS = (convergence_kkt_norm = 1e-6, convergence_eq_violation = 1e-8,
    convergence_ineq_violation = 1e-8, convergence_comp_violation = 1e-8,
    penalty_initial = 10.0, penalty_scaling = 10.0, penalty_max = 1e7,
    relaxation_initial = 0.1, relaxation_scaling = 0.5, relaxation_min = 1e-9,
    verbosity = 0)

function run_marble(p::QPCC; reps = 3, opts = MARBLE_OPTS)
    best = Inf; res = nothing
    for _ in 1:reps
        solver = Marble.Solver()
        Marble.setup!(solver, p.Q, p.q, p.c0; J_eq = p.Je, b_eq = p.be, J_ineq = p.Ji,
                      b_ineq = p.bi, L = p.L, l = p.l, R = p.R, r = p.r, opts...)
        local r
        t = @elapsed try
            r = Marble.solve!(solver)
        catch err
            # the C++ core throws e.g. "Linesearch failed for all regularization values!"
            return (z = zeros(nz(p)), converged = false, iters = -1, solve_time_s = NaN,
                    error = sprint(showerror, err)), NaN
        end
        if t < best
            best = t
            res = (z = collect(Marble.z(r)), converged = Marble.converged(r),
                   iters = Marble.iterations(r), solve_time_s = Marble.solve_time_s(r), error = "")
        end
    end
    return res, best
end

function run_ipopt_scholtes(p::QPCC)
    n = nz(p)
    m = Model(Ipopt.Optimizer)
    set_silent(m)
    set_attribute(m, "tol", 1e-8)
    set_attribute(m, "max_iter", 3000)
    set_attribute(m, "print_level", 0)
    @variable(m, z[1:n], start = 0.0)
    @objective(m, Min, 0.5 * z' * p.Q * z + p.q' * z + p.c0)
    isempty(p.be) || @constraint(m, p.Je * z .+ p.be .== 0)
    isempty(p.bi) || @constraint(m, p.Ji * z .+ p.bi .>= 0)
    nc = length(p.l)
    cons = ConstraintRef[]
    if nc > 0
        @variable(m, a[1:nc] >= 0, start = 0.0); @variable(m, b[1:nc] >= 0, start = 0.0)
        @constraint(m, a .== p.L * z .+ p.l)
        @constraint(m, b .== p.R * z .+ p.r)
        cons = [@constraint(m, a[i] * b[i] <= 1.0) for i in 1:nc]
    end
    total = 0.0; ok = true; zlast = zeros(n)
    ts = nc > 0 ? [10.0^(-k) for k in 0:9] : [0.0]
    for t in ts
        for c in cons; set_normalized_rhs(c, t); end
        optimize!(m)
        total += solve_time(m)
        st = termination_status(m)
        ok = st in (MOI.LOCALLY_SOLVED, MOI.OPTIMAL, MOI.ALMOST_LOCALLY_SOLVED)
        has_values(m) || (ok = false; break)
        zs = value.(z)
        av = nc > 0 ? value.(a) : Float64[]; bv = nc > 0 ? value.(b) : Float64[]
        zlast = zs
        ok || break
        set_start_value.(z, zs)
        if nc > 0
            set_start_value.(a, av); set_start_value.(b, bv)
        end
    end
    return zlast, ok, total
end

# ---------------------------------------------------------------- main
function dump_problem(file, p::QPCC, name, fstar)
    d(A) = [Vector(A[i, :]) for i in 1:size(A, 1)]   # row-major (JSON.jl would write a Matrix column-major)
    open(file, "w") do io
        JSON.print(io, Dict("name" => name, "fstar" => fstar, "sense" => p.sense,
            "Q" => d(p.Q), "q" => p.q, "c0" => p.c0,
            "Je" => d(p.Je), "be" => p.be, "Ji" => d(p.Ji), "bi" => p.bi,
            "L" => d(p.L), "l" => p.l, "R" => d(p.R), "r" => p.r, "n" => nz(p)))
    end
end

const FEAS_TOL = 1e-5
isfeas(v) = all(x -> x <= FEAS_TOL, v)
isglobal(f, fstar, feas) = feas && fstar !== nothing && abs(f - fstar) <= 1e-3 * max(1.0, abs(fstar))

if abspath(PROGRAM_FILE) == @__FILE__
results = NamedTuple[]
# warm-up (JIT) on a tiny problem
let (mdl, _, ccs) = load_model("jr1"); p = to_qpcc(mdl, ccs); run_marble(p; reps = 1); run_ipopt_scholtes(p); end

@printf("%-12s %5s %4s %5s %4s | %-30s | %-30s | %10s\n", "problem", "nz", "neq", "nineq", "ncc",
        "Marble: feas glob obj time", "IPOPT-Scholtes: feas glob obj time", "f* (MacMPEC)")
for name in PROBLEMS
    local mdl, pinfo, p, ccs
    try
        mdl, pinfo, ccs = load_model(name)
        p = to_qpcc(mdl, ccs)
    catch err
        println("$name: LOAD/CONVERT ERROR ", sprint(showerror, err)[1:min(end, 200)])
        push!(results, (problem = name, nz = 0, neq = 0, nineq = 0, ncc = 0, fstar = NaN,
            marble_feas = false, marble_global = false, marble_obj = NaN, marble_time = NaN, marble_iters = 0, marble_conv = false, marble_error = "load",
            ipopt_feas = false, ipopt_global = false, ipopt_obj = NaN, ipopt_time = NaN))
        continue
    end
    fstar = pinfo.solution
    dump_problem(joinpath(OUT, "problems", "$name.json"), p, name, fstar)
    mr, mt = run_marble(p)
    mf = objval(p, mr.z); mfeas = isfeas(violations(p, mr.z))
    iz, iok, it = run_ipopt_scholtes(p)
    ifv = objval(p, iz); ifeas = isfeas(violations(p, iz))
    r = (problem = name, nz = nz(p), neq = length(p.be), nineq = length(p.bi), ncc = length(p.l),
         fstar = fstar === nothing ? NaN : fstar,
         marble_feas = mfeas, marble_global = isglobal(mf, fstar, mfeas), marble_obj = mf,
         marble_time = mt, marble_iters = mr.iters, marble_conv = mr.converged, marble_error = mr.error,
         ipopt_feas = ifeas, ipopt_global = isglobal(ifv, fstar, ifeas), ipopt_obj = ifv, ipopt_time = it)
    push!(results, r)
    @printf("%-12s %5d %4d %5d %4d | %s %s %12.5g %8.2fms | %s %s %12.5g %8.1fms | %10.5g %s\n",
        name, r.nz, r.neq, r.nineq, r.ncc,
        mfeas ? "Y" : "n", r.marble_global ? "Y" : "n", mf, 1e3mt,
        ifeas ? "Y" : "n", r.ipopt_global ? "Y" : "n", ifv, 1e3it, r.fstar, mr.error)
end
df = DataFrame(results)
CSV.write(joinpath(OUT, "macmpec_julia.csv"), df)
ok = filter(r -> r.nz > 0, df)
println()
println("[bench] problems loaded/converted: $(nrow(ok))/$(nrow(df)); not loadable from MacMPEC.jl: ",
        join(filter(r -> r.nz == 0, df).problem, ", "))
@printf("[bench] Marble (Julia):  feasible %d/%d, best-known %d/%d, converged flag %d/%d, total time %.1f ms\n",
    sum(ok.marble_feas), nrow(ok), sum(ok.marble_global), nrow(ok), sum(ok.marble_conv), nrow(ok), 1e3 * sum(filter(isfinite, ok.marble_time)))
@printf("[bench] IPOPT-Scholtes:  feasible %d/%d, best-known %d/%d, total time %.1f ms\n",
    sum(ok.ipopt_feas), nrow(ok), sum(ok.ipopt_global), nrow(ok), 1e3 * sum(filter(isfinite, ok.ipopt_time)))
end # main
