# Shared by the analyses (tables.jl, supplement.jl): argument [protocol], number formatting,
# summaries of the runs of a task, L/L̄ of the instances.

include(joinpath(@__DIR__, "..", "common.jl"))

const PROTOCOL = length(ARGS) >= 1 ? ARGS[1] : "current"

"key=value pairs of an instance label (fragments without '=', from nested instances, are skipped)."
parse_label(s) = Dict(String(strip(p[1])) => String(strip(p[2])) for p in (split(kv, '='; limit=2) for kv in split(s, ';')) if length(p) == 2)

# ---------------------------------------------------------------------------
# formatting
# ---------------------------------------------------------------------------

"Integer rounded half up, with thin spaces between thousands."
function fint(x)
    isnan(x) && return "--"
    s = string(round(Int, x, RoundNearestTiesUp))
    neg = startswith(s, "-"); s = lstrip(s, '-')
    parts = String[]
    while length(s) > 3
        pushfirst!(parts, s[end-2:end]); s = s[1:end-3]
    end
    pushfirst!(parts, s)
    return (neg ? "-" : "") * join(parts, "\\,")
end
"Time in seconds with 4 significant digits; below 0.001, ``<0,001``."
function ftime(t)
    isnan(t) && return "--"
    t < 1e-3 && return "\$<0.001\$"
    t >= 1000 && return fint(t)
    d = t >= 100 ? 1 : t >= 10 ? 2 : 3
    return @sprintf("%.*f", d, t)
end
fdec(x, d=3) = isnan(x) ? "--" : @sprintf("%.*f", d, x)
star(g) = g === nothing || g.converged == g.runs ? "" : "\$^{*}\$"

# ---------------------------------------------------------------------------
# summaries
# ---------------------------------------------------------------------------

const SUMMARY_FIELDS = ("iter", "fevals", "grad_evals", "matrix_passes", "block0_steps", "doublings", "doublings_step5",
                        "elapsed", "grad_evals_block0", "matrix_passes_block0")

"""
    summarize_task(task; prefix=task)

Group the runs of `task` (protocol PROTOCOL, ids starting with "<prefix>|") by id without the starting point;
return Dict(group => summary). A summary keeps its runs in `rows`.
"""
function summarize_task(task; prefix=task)
    # BCDMO_SOURCE=<task> reads the runs of another task file (e.g. validation) and keeps the ids of `task`
    source = get(ENV, "BCDMO_SOURCE", task)
    rows = filter(r -> string(r["protocol"]) == PROTOCOL && startswith(string(r["id"]), prefix * "|"), task_rows(source))
    groups = Dict{String,Vector{Dict{String,Any}}}()
    for r in rows
        g = join(filter(p -> !startswith(p, "k=") && p != PROTOCOL, split(string(r["id"]), '|')), '|')
        push!(get!(groups, g, Dict{String,Any}[]), r)
    end
    out = Dict{String,Any}()
    csv = Any[]
    for (g, rs) in sort(collect(groups); by=first)
        med = Dict(f => median_(Float64.([r[f] for r in rs])) for f in SUMMARY_FIELDS)
        q1 = Dict(f => quantile_(Float64.([r[f] for r in rs]), 0.25) for f in SUMMARY_FIELDS)
        q3 = Dict(f => quantile_(Float64.([r[f] for r in rs]), 0.75) for f in SUMMARY_FIELDS)
        conv = count(r -> string(r["status"]) == "converged", rs)
        res = maximum(Float64(r["max_residual"]) for r in rs)
        out[g] = (; runs=length(rs), converged=conv, med, q1, q3, max_residual=res,
                  instance=parse_label(string(rs[1]["instance"])), method=string(rs[1]["method"]), rows=rs)
        push!(csv, Any[g, length(rs), conv, (med[f] for f in SUMMARY_FIELDS)..., (q1[f] for f in SUMMARY_FIELDS)...,
                       (q3[f] for f in SUMMARY_FIELDS)..., res])
    end
    isempty(out) || write_csv(joinpath(RESULTS, task, "summary_$(PROTOCOL).csv"),
                              ["group", "runs", "converged", ("median_" .* SUMMARY_FIELDS)..., ("q1_" .* SUMMARY_FIELDS)...,
                               ("q3_" .* SUMMARY_FIELDS)..., "max_residual"], csv)
    return out
end

function write_table(name, lines)
    mkpath(TABLES)
    file = joinpath(TABLES, "$(name)_$(PROTOCOL).tex")
    open(io -> foreach(l -> println(io, l), lines), file, "w")
    println("wrote ", file)
end

const INDICATOR = let f = joinpath(RESULTS, "indicator", "indicator.csv")
    isfile(f) ? Dict(string(r["key"]) => Float64(r["value"]) for r in read_rows(f)) : Dict{String,Float64}()
end
indicator(key) = get(INDICATOR, key, NaN)

cfmt(c) = c == 0 ? "0" : fdec(c, c == round(c) ? 0 : 1)
