"""
BCDMO: block coordinate descent with quadratic regularization for
unconstrained multiobjective optimization (Algorithm 1 of the paper).
"""
module BCDMO

using LinearAlgebra, SparseArrays, Random, Printf, DelimitedFiles
using JuMP, HiGHS, Clarabel, MatrixMarket

include("problems/interface.jl")
include("problems/lp_regression.jl")
include("problems/linear_power.jl")
include("problems/jos1.jl")
include("problems/scalarized.jl")
include("problems/data.jl")
include("measure.jl")
include("subproblem.jl")
include("options.jl")
include("bcd.jl")
include("steepest_descent.jl")
include("pareto.jl")
include("metrics.jl")

export AbstractMOProblem, LpRegression, LinearPower, JOS1, Scalarized,
       nobjectives, nvariables, objectives, objectives_step, block_jacobian, curvature_matrices, curvature_bound, curvature_psd,
       synthetic_matrix, read_matrix, lp_regression_same_matrix, lp_regression_split_rows,
       linear_power_blocks, consecutive_blocks, scale_blocks,
       stationarity_measure, solve_subproblem,
       BCDOptions, BCDStats, bcdmo, steepest_descent,
       nondominated, multistart, summarize, save_stats,
       hypervolume, spread, front_metrics, performance_profile, block_lipschitz_ratio

end # module
