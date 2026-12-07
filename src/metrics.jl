# ---------------------------------------------------------------------------
# Metrics to compare approximations of the Pareto front (r = 2 or 3), performance
# profiles of Dolan and Moré, and the indicator L/L̄ of block heterogeneity.
#
# Fronts: each front is an r × N matrix of values of F. The metrics use the
# values normalized per objective, (f − min)/(max − min), with min and max taken
# over the union of all compared fronts. They follow Custódio, Madeira, Vaz and Vicente
# (SIAM J. Optim., 2011):
#   purity   fraction of the nondominated points of the method that remain nondominated
#            in the union of all fronts;
#   Γ        largest distance between consecutive points along each objective,
#            including the extremes of the reference front (smaller is better);
#   Δ        uniformity of the distribution of the points (smaller is better);
#   hypervolume  volume dominated with respect to the point (1.1, …, 1.1) (larger is better).
# ---------------------------------------------------------------------------

function _normalize(fronts::Vector{<:AbstractMatrix})
    U = reduce(hcat, fronts)
    lo = vec(minimum(U; dims=2)); hi = vec(maximum(U; dims=2))
    scales = max.(hi .- lo, eps())
    return [(F .- lo) ./ scales for F in fronts]
end

"Hypervolume (minimization) of the points in F (2 × N) with respect to R."
function _hv2(F::AbstractMatrix, R)
    idx = sortperm(F[1, :])
    hv = 0.0; prev = R[2]
    for k in idx
        f1, f2 = F[1, k], F[2, k]
        (f1 >= R[1] || f2 >= R[2]) && continue
        if f2 < prev
            hv += (R[1] - f1) * (prev - f2)
            prev = f2
        end
    end
    return hv
end

"""
    hypervolume(F, R)

Hypervolume (minimization) of the points in the columns of `F` (r × N, r = 2 or 3, asserted) with respect to
the reference point `R`; points not strictly below `R` in every objective are ignored. In 3D, by slices in f₃.
"""
function hypervolume(F::AbstractMatrix, R::AbstractVector)
    r = size(F, 1)
    r == 2 && return _hv2(F, R)
    @assert r == 3 "hypervolume implemented for r = 2 and r = 3"
    inside = [k for k in 1:size(F, 2) if all(F[:, k] .< R)]
    G = F[:, inside]
    order = sortperm(G[3, :])
    z = vcat(G[3, order], R[3])
    hv = 0.0
    for k in 1:length(order)
        height = z[k+1] - z[k]
        height > 0 || continue
        hv += height * _hv2(G[1:2, order[1:k]], R[1:2])
    end
    return hv
end

"""
    spread(F, lo, hi)

Return `(Γ, Δ)` of Custódio et al. for the front `F` (r × N, already normalized), with reference extremes `lo`
and `hi`; each is the largest value over the objectives.
"""
function spread(F::AbstractMatrix, lo::AbstractVector, hi::AbstractVector)
    r, N = size(F)
    Γ = 0.0; Δ = 0.0
    for j in 1:r
        v = vcat(lo[j], sort(F[j, :]), hi[j])
        δ = diff(v)                               # δ_0, …, δ_N
        Γ = max(Γ, maximum(δ))
        if N >= 2
            δint = δ[2:end-1]
            δm = sum(δint) / length(δint)
            num = δ[1] + δ[end] + sum(abs.(δint .- δm))
            den = δ[1] + δ[end] + (N - 1) * δm
            Δ = max(Δ, den > 0 ? num / den : 0.0)
        else
            Δ = max(Δ, 1.0)
        end
    end
    return Γ, Δ
end

"""
    front_metrics(fronts)

Take a vector of fronts (r × N_s, one per method) and return a vector with one NamedTuple per method,
`(points, purity, Γ, Δ, hypervolume)`, where `points` is the number of nondominated points of the method. The
values are normalized per objective over the union of the fronts; `Γ` and `Δ` use the extremes of the
nondominated points of that union, and the hypervolume the reference point `(1.1, …, 1.1)` (r = 2 or 3).
"""
function front_metrics(fronts::Vector{<:AbstractMatrix})
    Fn = _normalize(fronts)
    own = [F[:, nondominated(F)] for F in Fn]
    U = reduce(hcat, own)
    ref = U[:, nondominated(U)]
    lo = vec(minimum(ref; dims=2)); hi = vec(maximum(ref; dims=2))
    R = fill(1.1, size(U, 1))
    res = NamedTuple[]
    for F in own
        at_ref = count(k -> any(l -> F[:, k] == ref[:, l], 1:size(ref, 2)), 1:size(F, 2))
        Γ, Δ = spread(F, lo, hi)
        push!(res, (points=size(F, 2), purity=at_ref / size(F, 2), Γ=Γ, Δ=Δ,
                    hypervolume=hypervolume(F, R)))
    end
    return res
end

"""
    performance_profile(T)

T: problems × methods matrix with the cost of each run (Inf for failure).
Return (τ, ρ), with ρ[k, s] = fraction of the problems in which method s has performance
ratio ≤ τ[k] (Dolan and Moré, 2002); problems in which every method failed are left out of the fraction.
"""
function performance_profile(T::AbstractMatrix)
    best = vec(minimum(T; dims=2))
    valid = findall(isfinite, best)
    Rz = T[valid, :] ./ best[valid]
    τ = sort(unique(filter(isfinite, vec(Rz))))
    ρ = [count(<=(t), Rz[:, s]) / length(valid) for t in τ, s in 1:size(T, 2)]
    return τ, ρ
end

# λ_max(MᵀM) by the power method (large sparse matrices)
function _lmax(M; iter::Int=300)
    v = randn(MersenneTwister(1), size(M, 2))     # random initial vector (A·1 = 0 for the homology matrices)
    v ./= norm(v)
    λ = 0.0
    for _ in 1:iter
        w = M' * (M * v)
        λ = norm(w)
        λ == 0 && return 0.0
        v = w ./ λ
    end
    return λ
end

"""
    block_lipschitz_ratio(A, blocks)

Ratio L/L̄ between ‖A‖² and the mean of ‖A U_j‖² over the blocks, the classical
quantity of the analysis of block coordinate descent (Nesterov, 2012; Wright, 2015). ‖A‖² and ‖A U_j‖² of blocks
with more than 1500 columns are estimated by 300 iterations of the power method; the other blocks use the exact
largest eigenvalue.
"""
function block_lipschitz_ratio(A, blocks)
    L = _lmax(A)
    Lj = [length(b) <= 1500 ? eigmax(Symmetric(Matrix(A[:, b]' * A[:, b]))) : _lmax(A[:, b])
          for b in blocks]
    return L / (sum(Lj) / length(Lj))
end
