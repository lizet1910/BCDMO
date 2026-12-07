# ---------------------------------------------------------------------------
# Family 2: f_i(x) = ⟨a_i, x⟩ + (1/p) Σ_l |x_l|^p,  1 < p ≤ 2
# With n = 2, a = I and p = 2, this is the example of the Introduction.
# ---------------------------------------------------------------------------

"""
    LinearPower(a, p)

Family 2: `f_i(x) = ⟨a_i, x⟩ + (1/p) Σ_l |x_l|^p`, with `a_i` the columns of `a` (`n × r`). See
[`linear_power_blocks`](@ref).
"""
struct LinearPower <: AbstractMOProblem
    a::Matrix{Float64}   # n × r, column i = a_i
    p::Float64
end

nobjectives(P::LinearPower) = size(P.a, 2)
nvariables(P::LinearPower) = size(P.a, 1)

function objectives(P::LinearPower, x)
    s = sum(abs.(x) .^ P.p) / P.p
    return [dot(view(P.a, :, i), x) + s for i in 1:nobjectives(P)]
end

function block_jacobian(P::LinearPower, x, idx)
    xb = x[idx]
    g = sign.(xb) .* abs.(xb) .^ (P.p - 1)
    return P.a[idx, :] .+ g
end

"""
    linear_power_blocks(blocks, r; p = 1.5, overlap = 0.0, seed = 1)

Return a [`LinearPower`](@ref) (Family 2) with `r` objectives and controlled conflict between blocks: each block
is assigned to one objective (round-robin), and `a_i` has standard normal entries on its blocks. On the other
blocks, `a_i` receives standard normal noise multiplied by `overlap`. With `overlap = 0` and `x = 0`,
`G_j(0) = 0` for every proper block (if `r ≥ 2`) and `G(0) > 0` (if every objective owns a block, `q ≥ r`).
"""
function linear_power_blocks(blocks::Vector{Vector{Int}}, r::Int;
                                p::Real=1.5, overlap::Real=0.0, seed::Int=1)
    rng = MersenneTwister(seed)
    n = sum(length, blocks)
    a = zeros(n, r)
    for (k, bl) in enumerate(blocks)
        owner = mod1(k, r)
        for i in 1:r
            a[bl, i] .= i == owner ? randn(rng, length(bl)) : overlap .* randn(rng, length(bl))
        end
    end
    return LinearPower(a, Float64(p))
end
