# ---------------------------------------------------------------------------
# Test data: synthetic and Matrix Market matrices, column scaling by block,
# and partitions of the variables into blocks.
# ---------------------------------------------------------------------------

"""
    synthetic_matrix(m, n; density = 0.05, seed = 1)

Random sparse `m × n` matrix with standard normal entries and the given `density`, plus one standard normal entry
at a random row of each column, so that no column is zero (generator seeded with `seed`).
"""
function synthetic_matrix(m::Int, n::Int; density::Real=0.05, seed::Int=1)
    rng = MersenneTwister(seed)
    A = sprandn(rng, m, n, density)
    A += sparse(rand(rng, 1:m, n), collect(1:n), randn(rng, n), m, n)
    return A
end

"Read a matrix in Matrix Market format (.mtx), such as those of the SuiteSparse collection."
read_matrix(path::AbstractString) = SparseMatrixCSC{Float64,Int}(MatrixMarket.mmread(path))

"""
    scale_blocks(A, blocks, c)

Multiply the columns of block j by 10^(c·(j−1)/(q−1)), so that the scales
of the blocks range from 1 to 10^c (with q = 1, every factor is 1). Return (scaled A, vector of factors per
column).
"""
function scale_blocks(A, blocks::Vector{Vector{Int}}, c::Real)
    q = length(blocks)
    scales = ones(size(A, 2))
    for (j, bl) in enumerate(blocks)
        scales[bl] .= 10.0^(c * (j - 1) / max(q - 1, 1))
    end
    return A * Diagonal(scales), scales
end

"Partition of 1:n into consecutive blocks of size `block_size` (the last one may be smaller)."
consecutive_blocks(n::Int, block_size::Int) = [collect(i:min(i + block_size - 1, n)) for i in 1:block_size:n]
