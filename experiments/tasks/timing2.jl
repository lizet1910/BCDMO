# Second part of the timing check: repeats, with the same ids, the runs left out of timing.jl, so that every
# time compared in Sec. 5 has two sessions: FS on the synthetic matrices of competitors and all runs of columns.
include(joinpath(@__DIR__, "competitors.jl"))
include(joinpath(@__DIR__, "columns.jl"))
function timing2_tasks(; protocol=default_protocol())
    C = filter(t -> t.method == "fs", competitors_tasks(; protocol, extras=false))
    return vcat(C, columns_tasks(; protocol))
end
tasks() = timing2_tasks()
