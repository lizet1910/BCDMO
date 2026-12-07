# ---------------------------------------------------------------------------
# Problem interface
#
# Every problem P <: AbstractMOProblem must implement
#   nobjectives(P)                 number of objectives r
#   nvariables(P)                  dimension n
#   objectives(P, x)               vector (f_1(x), ..., f_r(x))
#   block_jacobian(P, x, idx)      n_j × r matrix whose columns are ∇_(j) f_i(x),
#                                  where idx are the coordinates of block j
# and, optionally,
#   curvature_matrices(P, x, idx)  nothing (linear model), one matrix common to all
#                                  objectives, or a vector with one matrix per objective
#   curvature_bound(P)             constant B of Assumption 2
#   curvature_psd(P)               true if the matrices B_{i,(j)} are always positive
#                                  semidefinite (the test of Step 5 reduces to 2σ ≥ θ)
# ---------------------------------------------------------------------------

"""
    AbstractMOProblem

Supertype of the problems. A problem implements [`nobjectives`](@ref), [`nvariables`](@ref),
[`objectives`](@ref) and [`block_jacobian`](@ref); optionally [`objectives_step`](@ref),
[`BCDMO.objectives_delta`](@ref) (used with `difference_test`), [`curvature_matrices`](@ref),
[`curvature_bound`](@ref) and [`curvature_psd`](@ref).
"""
abstract type AbstractMOProblem end

"    nobjectives(P)

Number of objectives `r`."
function nobjectives end

"    nvariables(P)

Dimension `n`."
function nvariables end

"    objectives(P, x)

Vector `(f_1(x), …, f_r(x))`."
function objectives end

"""
    block_jacobian(P, x, idx)

`n_j × r` matrix whose columns are the partial gradients `∇_(j) f_i(x)` on the coordinates `idx` of block `j`.
"""
function block_jacobian end

"""
    curvature_bound(P)

Constant `B` of Assumption 2 (`‖B_{i,(j)}‖ ≤ B`); default 0. Used only with `acceptance = :sigma`, in which
[`bcdmo`](@ref) takes `max(1, B)`.
"""
curvature_bound(::AbstractMOProblem) = 0.0

"""
    curvature_psd(P)

`true` if the matrices `B_{i,(j)}` are always positive semidefinite, so that the test of Step 5 reduces to
`2σ ≥ θ`; default `false`.
"""
curvature_psd(::AbstractMOProblem) = false

"""
    curvature_matrices(P, x, idx)

Matrices `B_{i,(j)}(x)` of the models on block `idx`: `nothing` (linear model, the default), one matrix common to
all objectives, or a vector with one matrix per objective.
"""
curvature_matrices(::AbstractMOProblem, x, idx) = nothing

"""
    objectives_step(P, x, xt, idx, s)

Values F(xt) at the trial point xt = x + U_j s. By default, calls `objectives(P, xt)`;
problems may specialize it to exploit the fact that only block `idx` changed.
"""
objectives_step(P::AbstractMOProblem, x, xt, idx, s) = objectives(P, xt)

"""
    objectives_delta(P, Ft, Fx)

Change `F(xt) − F(x)` of the last [`objectives_step`](@ref). Default: difference of the values; `LpRegression`
returns the sum computed only over the touched rows, without going through the scale of `F` (option
`difference_test` of [`BCDOptions`](@ref)).
"""
objectives_delta(P::AbstractMOProblem, Ft, Fx) = Ft .- Fx
