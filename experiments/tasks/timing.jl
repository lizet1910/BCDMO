# Variation of the times between two sessions under the same protocol: repeats the runs of the tasks real,
# nonconvex and competitors (blocks, block 0 only and FS-BB; FS and the variants of S2.1 are left out) with
# the same ids, so that each run can be paired with the one of the original task.
include(joinpath(@__DIR__, "real.jl"))
include(joinpath(@__DIR__, "nonconvex.jl"))
include(joinpath(@__DIR__, "competitors.jl"))
function timing_tasks(; protocol=default_protocol())
    C = filter(t -> t.method in ("blocks", "block0", "fsbb"), competitors_tasks(; protocol, extras=false))
    return vcat(real_tasks(; protocol), nonconvex_tasks(; protocol), C)
end
tasks() = timing_tasks()
