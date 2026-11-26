# Tab. S1 and S6: the nine SuiteSparse matrices of tab:grad with ε = 1e-3 (construction (a), 20 points):
# blocks with first- and second-order models, block 0 only (first order), FS and FS-BB.
include(joinpath(@__DIR__, "real.jl"))
tasks() = real_tasks(; ε=1e-3, block0_hess=false, points_synthetic=1:0)
