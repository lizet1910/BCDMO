# ---------------------------------------------------------------------------
# Family 1: f_i(x) = (1/p_i) ‖A_i x − b_i‖_{p_i}^{p_i},  1 < p_i ≤ 2
# The gradient is Hölder continuous with exponent β_i = p_i − 1.
# ---------------------------------------------------------------------------

# State of Family 1 at the current iterate x: residuals r_i = A_i x − b_i, weights
# w_i = sign(r_i)|r_i|^(p_i−1) and values f_i. A step in block j changes only
# the rows in which A_i[:, idx] has nonzero entries; the trial point stores
# only those rows, and acceptance updates the state on them. Thus, the cost of a
# block step is proportional to nnz(A_i[:, idx]), as in [A].
const _CompactBlock = Tuple{SparseMatrixCSC{Float64,Int},Vector{Int}}

# Counter of "passes over the matrix": each product with the columns idx (partial gradient
# or evaluation of F at a trial point) adds Σ_i nnz(A_i[:, idx]) / Σ_i nnz(A_i); a
# full recomputation of the residual adds 1. Copying the changed rows when a step is
# accepted is not counted. Reset with `BCDMO.MATRIX_PASSES[] = 0.0` before each run.
"""
    BCDMO.MATRIX_PASSES

Counter of passes over the data matrices of [`LpRegression`](@ref): a product with the columns `idx` adds
`Σ_i nnz(A_i[:, idx]) / Σ_i nnz(A_i)`; a full recomputation of the residuals adds 1. Reset with
`BCDMO.MATRIX_PASSES[] = 0.0` before a run if the counter itself is read; `BCDStats.matrix_passes` is a difference
and needs no reset. Assembling the curvature matrices (`use_hessian = true`) and copying the changed rows when a
step is accepted are not counted.
"""
const MATRIX_PASSES = Ref(0.0)
_nnz_total(P) = sum(nnz, P.A)

mutable struct _ResidualCache
    x::Vector{Float64}
    r::Vector{Vector{Float64}}
    w::Vector{Vector{Float64}}
    f::Vector{Float64}
    xt::Vector{Float64}
    rows_t::Vector{Vector{Int}}
    rt::Vector{Vector{Float64}}
    ft::Vector{Float64}
    blocks::Dict{UInt64,Vector{_CompactBlock}}
    n_accepted::Int        # incremental updates since the last full recomputation
    rho::Vector{Vector{Float64}}    # ρ(r_l) per row, at the stored iterate
    rhot::Vector{Vector{Float64}}   # ρ on the touched rows, at the last trial point
    dt::Vector{Float64}             # f_i(xt) − f_i(x) of the last trial point, summed only over the touched rows
end
_ResidualCache() = _ResidualCache(Float64[], Vector{Float64}[], Vector{Float64}[], Float64[],
                                Float64[], Vector{Int}[], Vector{Float64}[], Float64[],
                                Dict{UInt64,Vector{_CompactBlock}}(), 0,
                                Vector{Float64}[], Vector{Float64}[], Float64[])

"""
    LpRegression(A, b, p; use_hessian=false, common_hessian=false, hessian_max_size=2000, D=1.0, loss=:power)

Family 1: `f_i(x) = Σ_l ϱ((A_i x − b_i)_l)` with `ϱ(t) = |t|^p_i/p_i` (`loss = :power`, convex) or
`ϱ(t) = log(1 + |t|^p_i)` (`loss = :cauchy`, nonconvex). `A`, `b` and `p` are vectors with one entry per objective;
the constructor asserts `1 < p_i ≤ 2`, the same number of columns in every `A_i` and `loss ∈ {:power, :cauchy}`.
With `use_hessian = true` the models use `B_{i,(j)} = A_{i,(j)}ᵀ D̃_i A_{i,(j)}`, with the second derivative of
the loss clamped to `[−D, D]` (negative weights are possible with `:cauchy`); `common_hessian`
uses their mean in every objective; blocks with more than `hessian_max_size` coordinates use the linear model.
Keeps the residuals at the current iterate, so a block step costs `nnz(A_i[:, idx])`. See
[`lp_regression_same_matrix`](@ref) and [`lp_regression_split_rows`](@ref).
"""
struct LpRegression <: AbstractMOProblem
    A::Vector{SparseMatrixCSC{Float64,Int}}
    b::Vector{Vector{Float64}}
    p::Vector{Float64}
    use_hessian::Bool   # true: B_{i,(j)} = A_j' D̃_i A_j truncated, as in [A]
    common_hessian::Bool  # true: common matrix B_{(j)} = (1/r) Σ_i A_j' D̃_i A_j (subproblem with Cholesky)
    hessian_max_size::Int     # blocks with more coordinates use B = 0 (in general, only block 0)
    loss::Symbol     # :power, ρ(t) = |t|^p/p (convex), or :cauchy, ρ(t) = log(1 + |t|^p) (nonconvex)
    D::Float64        # truncation of the Hessian weights
    B::Float64        # bound of Assumption 2
    cache::_ResidualCache
end

function LpRegression(A::AbstractVector, b::AbstractVector, p::AbstractVector;
                     use_hessian::Bool=false, common_hessian::Bool=false,
                     hessian_max_size::Int=2000, D::Real=1.0, loss::Symbol=:power)
    @assert loss in (:power, :cauchy) "loss must be :power or :cauchy"
    r = length(A)
    @assert length(b) == r && length(p) == r
    n = size(A[1], 2)
    @assert all(size(Ai, 2) == n for Ai in A) "all A_i must have n columns"
    @assert all(1 < pe <= 2 for pe in p) "requires 1 < p_i ≤ 2"
    Asp = [SparseMatrixCSC{Float64,Int}(Ai) for Ai in A]
    B = use_hessian ? Float64(D) * maximum(estimated_norm2(Ai)^2 for Ai in Asp) : 0.0
    return LpRegression(Asp, [Vector{Float64}(bi) for bi in b], Vector{Float64}(p),
                       use_hessian, common_hessian, hessian_max_size, loss, Float64(D), B, _ResidualCache())
end

nobjectives(P::LpRegression) = length(P.A)
nvariables(P::LpRegression) = size(P.A[1], 2)
curvature_bound(P::LpRegression) = P.B
curvature_psd(P::LpRegression) = P.loss === :power   # with :cauchy, the weights can be negative

# Loss per residual and its derivatives. With :power, f_i = Σ_l |r_l|^p / p; with :cauchy,
# f_i = Σ_l log(1 + |r_l|^p), whose derivative p|t|^(p−1)sign(t)/(1 + |t|^p) is also
# (p−1)-Hölder, but whose second derivative p|t|^(p−2)(p − 1 − |t|^p)/(1 + |t|^p)^2 changes sign.
_rho(t, p, loss) = loss === :power ? abs(t)^p / p : log1p(abs(t)^p)
function _weight(t, p, loss=:power)
    loss === :power && return sign(t) * abs(t)^(p - 1)
    return p * sign(t) * abs(t)^(p - 1) / (1 + abs(t)^p)
end

# For each objective, A_i[:, idx] restricted to its nonzero rows, and those rows.
function _compact_block(P::LpRegression, idx)
    c = P.cache
    return get!(c.blocks, hash(idx)) do
        [begin
             Aj = P.A[i][:, idx]
             rows = sort!(unique(rowvals(Aj)))
             (Aj[rows, :], rows)
         end for i in 1:nobjectives(P)]
    end
end

function _recompute!(P::LpRegression, x)
    c = P.cache
    c.x = copy(x)
    c.r = [P.A[i] * x .- P.b[i] for i in 1:nobjectives(P)]
    c.w = [_weight.(c.r[i], P.p[i], P.loss) for i in 1:nobjectives(P)]
    c.rho = [_rho.(c.r[i], P.p[i], P.loss) for i in 1:nobjectives(P)]
    c.f = [sum(c.rho[i]) for i in 1:nobjectives(P)]
    c.xt = Float64[]
    c.n_accepted = 0
    MATRIX_PASSES[] += 1.0
    return c
end

# Bring the state to x: nothing to do if x is the stored iterate; incremental
# update if x is the last trial point; full recomputation otherwise
# (and every 1000 incremental updates, to avoid accumulation of rounding errors).
# The identity tests (===) avoid comparing whole vectors, an O(n) cost per
# call, in the common case of Algorithm 1; the comparison by value remains as a fallback.
function _synchronize!(P::LpRegression, x)
    c = P.cache
    c.x === x && return c
    trial = c.xt === x
    if !trial && length(c.x) == length(x) && c.x == x
        return c
    elseif (trial || (length(c.xt) == length(x) && c.xt == x)) && c.n_accepted < 1000
        for i in 1:nobjectives(P)
            l = c.rows_t[i]
            c.r[i][l] .= c.rt[i]
            c.w[i][l] .= _weight.(c.rt[i], P.p[i], P.loss)
            c.rho[i][l] .= c.rhot[i]
        end
        c.f = copy(c.ft)
        c.x = c.xt
        c.xt = Float64[]
        c.n_accepted += 1
        return c
    end
    return _recompute!(P, x)
end

objectives(P::LpRegression, x) = copy(_synchronize!(P, x).f)

function objectives_step(P::LpRegression, x, xt, idx, s)
    c = _synchronize!(P, x)
    blk = _compact_block(P, idx)
    r = nobjectives(P)
    c.rows_t = Vector{Vector{Int}}(undef, r)
    c.rt = Vector{Vector{Float64}}(undef, r)
    c.rhot = Vector{Vector{Float64}}(undef, r)
    c.ft = zeros(r)
    c.dt = zeros(r)
    MATRIX_PASSES[] += sum(nnz(blk[i][1]) for i in 1:r) / _nnz_total(P)
    for i in 1:r
        Ajr, rows = blk[i]
        pe = P.p[i]
        rold = c.r[i][rows]
        rnew = rold .+ Ajr * s
        ρnew = _rho.(rnew, pe, P.loss)
        c.dt[i] = sum(ρnew) - sum(c.rho[i][rows])   # ρ of the old rows comes from the cache
        c.ft[i] = c.f[i] + c.dt[i]
        c.rhot[i] = ρnew
        c.rows_t[i] = rows
        c.rt[i] = rnew
    end
    c.xt = xt   # no copy: Algorithm 1 does not modify xt after this call
    return copy(c.ft)
end

objectives_delta(P::LpRegression, Ft, Fx) = copy(P.cache.dt)

function block_jacobian(P::LpRegression, x, idx)
    c = _synchronize!(P, x)
    blk = _compact_block(P, idx)
    V = zeros(length(idx), nobjectives(P))
    MATRIX_PASSES[] += sum(nnz(blk[i][1]) for i in 1:nobjectives(P)) / _nnz_total(P)
    for i in 1:nobjectives(P)
        Ajr, rows = blk[i]
        V[:, i] = Ajr' * c.w[i][rows]
    end
    return V
end

# weight of the truncated Hessian (second derivative of the loss per residual): with :power,
# (p − 1)|t|^(p−2) bounded by D (min(D, 1) for p = 2); with :cauchy, the signed second derivative
# clamped to [−D, D]
function _hessian_weight(t, pe, D, loss=:power)
    if loss === :power
        return pe == 2 ? min(D, 1.0) : (t == 0 ? D : min(D, (pe - 1) * abs(t)^(pe - 2)))
    end
    t == 0 && return pe == 2 ? clamp(2.0, -D, D) : D
    a = abs(t); u = a^pe
    return clamp(pe * a^(pe - 2) * (pe - 1 - u) / (1 + u)^2, -D, D)   # can be negative
end

function curvature_matrices(P::LpRegression, x, idx)
    (P.use_hessian && length(idx) <= P.hessian_max_size) || return nothing
    c = _synchronize!(P, x)
    blk = _compact_block(P, idx)
    r = nobjectives(P)
    term(i) = (Ajr = blk[i][1]; d = _hessian_weight.(c.r[i][blk[i][2]], P.p[i], P.D, P.loss); Ajr' * Diagonal(d) * Ajr)
    if P.common_hessian
        # sparse sum and a single conversion to a dense matrix (saves memory in block 0)
        S = term(1)
        for i in 2:r
            S += term(i)
        end
        return Matrix(S) ./ r
    end
    return [Matrix(term(i)) for i in 1:r]
end

"""Guaranteed upper bound for ‖A‖₂: √(‖A‖₁‖A‖_∞). Used in the constant B of
Assumption 2 when `use_hessian = true`."""
function estimated_norm2(A)
    Aabs = abs.(A)
    n1 = maximum(sum(Aabs; dims=1))      # ‖A‖₁: largest column sum
    ninf = maximum(sum(Aabs; dims=2))    # ‖A‖_∞: largest row sum
    return sqrt(n1 * ninf)
end

"""
    lp_regression_same_matrix(A, p; seed = 1, kwargs...)

Construction (a): the same matrix `A` for all objectives, vectors `b_i` with standard normal entries (generator
seeded with `seed`), one objective per entry of `p`. The other keywords go to [`LpRegression`](@ref).
"""
function lp_regression_same_matrix(A, p::AbstractVector; seed::Int=1, kwargs...)
    rng = MersenneTwister(seed)
    r = length(p)
    m = size(A, 1)
    b = [randn(rng, m) for _ in 1:r]
    return LpRegression([A for _ in 1:r], b, p; kwargs...)
end

"""
    lp_regression_split_rows(A, p; seed = 1, kwargs...)

Construction (b): the rows of `A` are split randomly into `r = length(p)` groups of nearly equal sizes, one per
objective, with vectors `b_i` with standard normal entries (generator seeded with `seed`). The other keywords go to
[`LpRegression`](@ref).
"""
function lp_regression_split_rows(A, p::AbstractVector; seed::Int=1, kwargs...)
    rng = MersenneTwister(seed)
    r = length(p)
    m = size(A, 1)
    perm = randperm(rng, m)
    cuts = round.(Int, range(0, m, length=r + 1))
    As = [A[perm[cuts[i]+1:cuts[i+1]], :] for i in 1:r]
    b = [randn(rng, size(Ai, 1)) for Ai in As]
    return LpRegression(As, b, p; kwargs...)
end
