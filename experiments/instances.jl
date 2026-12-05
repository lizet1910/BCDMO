# Test problems of the experiments. An instance is a NamedTuple with a field `kind`;
# `instance(spec, k)` returns (P, blocks, x0) with the k-th starting point. Problems are built once
# per process and reused (the residual cache of LpRegression belongs to the problem).
#
# Common fields: p (exponent of Family 1, default 1.5), loss (:power or :cauchy), model (:linear,
# B = 0; :hess, common truncated Hessian (1/r)Σ_l A_jᵀD_lA_j in every block with at most 2000
# coordinates, which includes block 0 when n ≤ 2000; :hess_total, the same with at most 5000).
#
#   (kind=:synthetic, n, c, construction)      sparse synthetic matrices of the paper:
#       A0 = synthetic_matrix(m, n; density, seed=1), blocks of size tb, columns of block j scaled by
#       10^(c(j−1)/(q−1)); (m, density, tb) fixed by n (SYNTHETIC). construction = :a (A_i = A, b_i with
#       seed 2), :b (rows of A split into r groups, seed 2) or :different (A_2 from seed 11, same scales).
#       x0 = randn(seed 3) ./ scales.
#   (kind=:family1_r3)                          Family 1 with r = 3 of tab:regras: construction (b) of
#       synthetic_matrix(300, 50; density=0.1, seed=1), p = (1.5, 1.7, 1.9), blocks of 5.
#   (kind=:real, name, construction)            SuiteSparse matrix (data/), q = 10 blocks, x0 = randn(seed 3).
#   (kind=:linear_power, ω)                     Family 2: linear_power_blocks(consecutive_blocks(100, 5), 2;
#       p = 1.5, overlap = ω, seed = 1); x0 = randn(seed 3).
#   (kind=:intro)                               example of the Introduction: f_i(x) = x_i + ‖x‖²/2, n = 2 (Family 2
#       with a = I and p = 2), blocks {1} and {2}, x0 = 0.
#   (kind=:coupling, structure=:uniform|:band, param, equal::Bool)   coupling family of the revision (E6):
#       n = 1000, m = 2000, 10 blocks of 100, entries N(0,1) scaled by 1/√(rows of the column).
#       :uniform: sparse with density param (+1 entry per column); param = 1 is dense. :band: block j dense on
#       its own 200 rows and on a fraction param of the others. equal = false: A_2 with the same structure
#       and other values (seed 11). b_i ~ N(0,1) (seed 2).
#   (kind=:conditioning, base=:uniform|:synthetic, d, s, normalize)  conditioning family (E6), A_1 = A_2:
#       :uniform: coupling matrix of density d, column c multiplied by 10^(s·u_c), u_c ~ U(0,1) (seed 5);
#       :synthetic: synthetic_matrix(3000, 1000; density=0.005), blocks of 50, normalize = true divides each
#       column by its norm.
#   (kind=:gaussian, n, equal::Bool, seed, family=:gaussian|:scaled, param, q)   dense Gaussian A_i with
#       entries N(0, 1/(2n)), 2n rows (generator of AAKS2026-CBCMO); x0 = 0.
#   (kind=:ff1, n, N)                           FF1 (Fonseca and Fleming) with a = 1/√n (fronts, Fig. S3):
#       f_{1,2}(x) = 1 − exp(−‖x ∓ a‖²), blocks of 50; x0_k = ξ_k a + (0.3/√n) z_k, ξ = range(−1.5, 1.5, N),
#       z_k ~ N(0, I) drawn in sequence with seed 3 (starting points spread along the Pareto set).
#   (kind=:scalarized, base, r=2, N) / (kind=:scalarized, base, r=3, h)   weighted sum of the instance
#       `base` with the k-th weight: (t_k, 1 − t_k), t = range(0, 1, N), or the grid {(a, b, h − a − b)/h};
#       blocks and starting points of `base`.
# Optional field x0_seed: seed of the starting points (default 3).

const SYNTHETIC = Dict(50 => (200, 0.1, 5), 1000 => (3000, 0.005, 50), 2000 => (6000, 0.002, 100),
                       5000 => (15000, 0.001, 100))

const REAL_GROUPS = Dict("ch6-6-b3" => "JGD_Homology", "ch7-8-b2" => "JGD_Homology", "mk10-b3" => "JGD_Homology",
                         "Franz5" => "JGD_Franz", "Franz6" => "JGD_Franz", "Franz7" => "JGD_Franz",
                         "Franz8" => "JGD_Franz", "Franz9" => "JGD_Franz", "Franz10" => "JGD_Franz")
const REAL_NAMES = ["ch6-6-b3", "ch7-8-b2", "mk10-b3", "Franz5", "Franz6", "Franz7", "Franz8", "Franz9", "Franz10"]

const HESSIAN_MAX = Dict(:hess => 2000, :hess_total => 5000)

"Read the SuiteSparse matrix `name` from data/, downloading it if absent."
function real_matrix(name)
    mtx = joinpath(DATA, name, name * ".mtx")
    if !isfile(mtx)
        mkpath(DATA)
        file = joinpath(DATA, name * ".tar.gz")
        g = REAL_GROUPS[name]
        for url in ("https://www.cise.ufl.edu/research/sparse/MM/$g/$name.tar.gz",
                    "https://suitesparse-collection-website.herokuapp.com/MM/$g/$name.tar.gz")
            isfile(file) && break
            try Downloads.download(url, file) catch; isfile(file) && rm(file) end
        end
        isfile(file) || error("download of $name failed")
        run(`tar -xzf $file -C $DATA`)
    end
    return read_matrix(mtx)
end

function _model_kw(spec)
    model = get(spec, :model, :linear)
    kw = (; loss=get(spec, :loss, :power))
    model === :linear && return kw
    return (; kw..., use_hessian=true, common_hessian=true, hessian_max_size=HESSIAN_MAX[model])
end

function _lp(A, construction, p; kw...)
    construction === :a && return lp_regression_same_matrix(A, p; seed=2, kw...)
    construction === :b && return lp_regression_split_rows(A, p; seed=2, kw...)
    error("unknown construction: $construction")
end

"Contiguous partition of 1:n into q nearly equal blocks."
function even_partition(n, q)
    base, extra = divrem(n, q); out = Vector{Vector{Int}}(undef, q); first = 1
    for i in 1:q
        len = base + (i <= extra ? 1 : 0); out[i] = collect(first:first+len-1); first += len
    end
    return out
end

"Coupling matrix (E6); columns with entries N(0, 1/rows of the column)."
function coupling_matrix(structure, param, m, n, q, seed)
    rng = MersenneTwister(seed); I = Int[]; J = Int[]; V = Float64[]
    if structure === :uniform
        for c in 1:n
            rows = unique!(vcat(findall(rand(rng, m) .< param), rand(rng, 1:m)))
            append!(I, rows); append!(J, fill(c, length(rows))); append!(V, randn(rng, length(rows)) ./ sqrt(length(rows)))
        end
    else
        mb, nb = m ÷ q, n ÷ q
        for j in 1:q
            own = collect((j-1)*mb+1:j*mb); others = setdiff(1:m, own)
            rows = sort!(vcat(own, others[rand(rng, length(others)) .< param]))
            for c in (j-1)*nb+1:j*nb
                append!(I, rows); append!(J, fill(c, length(rows))); append!(V, randn(rng, length(rows)) ./ sqrt(length(rows)))
            end
        end
    end
    return sparse(I, J, V, m, n)
end

"FF1 with a = 1/√n (Fonseca and Fleming 1995), defined here: it is used only in the fronts of S3."
struct FF1 <: BCDMO.AbstractMOProblem
    n::Int
    a::Vector{Float64}
end
FF1(n::Int) = FF1(n, fill(1 / sqrt(n), n))
BCDMO.nobjectives(::FF1) = 2
BCDMO.nvariables(P::FF1) = P.n
BCDMO.objectives(P::FF1, x) = [1 - exp(-sum(abs2, x .- P.a)), 1 - exp(-sum(abs2, x .+ P.a))]
function BCDMO.block_jacobian(P::FF1, x, idx)
    e1 = exp(-sum(abs2, x .- P.a)); e2 = exp(-sum(abs2, x .+ P.a))
    return hcat(2 .* (x[idx] .- P.a[idx]) .* e1, 2 .* (x[idx] .+ P.a[idx]) .* e2)
end

"k-th starting point of FF1 (see the header)."
function ff1_point(P::FF1, N, k)
    rng = MersenneTwister(3); ξ = range(-1.5, 1.5; length=N); x = Float64[]
    for j in 1:k
        x = ξ[j] .* P.a .+ (0.3 / sqrt(P.n)) .* randn(rng, P.n)
    end
    return x
end

"k-th weight of a weighted-sum instance (see the header)."
function weight_vector(spec, k)
    spec.r == 2 && (t = range(0, 1; length=spec.N)[k]; return [t, 1 - t])
    h = spec.h
    return [[a / h, b / h, (h - a - b) / h] for a in 0:h for b in 0:(h - a)][k]
end

# (P, blocks, scale of the starting points, seed of the starting points)
function build(spec)
    p = get(spec, :p, 1.5)
    kind = spec.kind
    if kind === :synthetic
        m, density, tb = SYNTHETIC[spec.n]
        blocks = consecutive_blocks(spec.n, tb)
        A1, scales = scale_blocks(synthetic_matrix(m, spec.n; density=density, seed=1), blocks, spec.c)
        if spec.construction === :different
            A2, _ = scale_blocks(synthetic_matrix(m, spec.n; density=density, seed=11), blocks, spec.c)
            rng = MersenneTwister(2)
            P = LpRegression([A1, A2], [randn(rng, m) for _ in 1:2], [p, p]; _model_kw(spec)...)
        else
            P = _lp(A1, spec.construction, [p, p]; _model_kw(spec)...)
        end
        return P, blocks, 1 ./ scales, 3
    elseif kind === :family1_r3
        A = synthetic_matrix(300, 50; density=0.1, seed=1)
        return lp_regression_split_rows(A, [1.5, 1.7, 1.9]; seed=2), consecutive_blocks(50, 5), 1.0, 3
    elseif kind === :real
        A = real_matrix(spec.name); n = size(A, 2)
        return _lp(A, spec.construction, [p, p]; _model_kw(spec)...), consecutive_blocks(n, cld(n, 10)), 1.0, 3
    elseif kind === :linear_power
        blocks = consecutive_blocks(100, 5)
        return linear_power_blocks(blocks, 2; p=1.5, overlap=spec.ω, seed=1), blocks, 1.0, 3
    elseif kind === :intro
        return LinearPower(Matrix(1.0I, 2, 2), 2.0), [[1], [2]], 0.0, 3
    elseif kind === :coupling
        n, m, q = 1000, 2000, 10
        As = [coupling_matrix(spec.structure, spec.param, m, n, q, seed) for seed in (1, 11)]
        spec.equal && (As[2] = As[1])
        rng = MersenneTwister(2)
        return LpRegression(As, [randn(rng, m) for _ in 1:2], [p, p]), consecutive_blocks(n, 100), 1.0, 3
    elseif kind === :conditioning
        if spec.base === :uniform
            A = coupling_matrix(:uniform, spec.d, 2000, 1000, 10, 1); blocks = consecutive_blocks(1000, 100)
            A = A * Diagonal(10.0 .^ (spec.s .* rand(MersenneTwister(5), 1000)))
        else
            A = synthetic_matrix(3000, 1000; density=0.005, seed=1); blocks = consecutive_blocks(1000, 50)
            spec.normalize && (A = A * Diagonal(1 ./ [norm(A[:, c]) for c in 1:size(A, 2)]))
        end
        A = sparse(A); rng = MersenneTwister(2)
        return LpRegression([A, A], [randn(rng, size(A, 1)) for _ in 1:2], [p, p]), blocks, 1.0, 3
    elseif kind === :ff1
        return FF1(spec.n), consecutive_blocks(spec.n, 50), 1.0, 3
    elseif kind === :gaussian
        n = spec.n; rows = 2n; rng = MersenneTwister(spec.seed)
        As = [randn(rng, rows, n) ./ sqrt(rows) for _ in 1:2]
        bs = [randn(rng, rows) for _ in 1:2]
        if get(spec, :family, :gaussian) === :scaled
            scales = zeros(n)
            for (g, idx) in enumerate(even_partition(n, 10))
                scales[idx] .= spec.param^((g - 1) / 9)
            end
            As = [A .* scales' for A in As]
        end
        spec.equal && (As[2] = As[1])
        return LpRegression(As, bs, [p, p]), even_partition(n, get(spec, :q, 10)), 0.0, 3
    end
    error("unknown kind of instance: $kind")
end

const _BUILT = Dict{Any,Any}()

"(P, blocks, x0) for the k-th starting point of the instance `spec`."
function instance(spec, k)
    if spec.kind === :scalarized
        P, blocks, x0 = instance(spec.base, k)
        return Scalarized(P, weight_vector(spec, k)), blocks, x0
    end
    P, blocks, scale, seed = get!(() -> build(spec), _BUILT, spec)
    spec.kind === :ff1 && return P, blocks, ff1_point(P, spec.N, k)
    x0 = starting_points(nvariables(P), k, scale; seed=get(spec, :x0_seed, seed))[k]
    return P, blocks, x0
end

"Label of an instance, used in the CSV files: key=value pairs separated by ';'."
label(spec) = join(("$(k)=$(v)" for (k, v) in pairs(spec)), ";")
