# Dimensions of the nine SuiteSparse matrices and, in construction (a) (q = 10 blocks of consecutive columns), the
# fraction of the rows of A reached by each block (rows with a nonzero in a column of the block): the cost in time of a
# step in a block is proportional to these rows. Output: experiments/results/matrices/matrices.csv (one line per
# matrix: rows, columns, nonzeros, blocks, smallest, median and largest fraction over the blocks).
#
#   julia --project=experiments experiments/matrices.jl

include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "instances.jl"))

function main()
    rows = Any[]
    for name in REAL_NAMES
        A = real_matrix(name); m, n = size(A)
        blocks = consecutive_blocks(n, cld(n, 10))
        frac = [length(unique(rowvals(A[:, idx]))) / m for idx in blocks]
        push!(rows, Any[name, m, n, nnz(A), length(blocks), minimum(frac), median_(frac), maximum(frac), provenance()])
        @printf("%-9s %6d × %5d, nnz %7d, %2d blocks, rows reached %.3f–%.3f\n", name, m, n, nnz(A), length(blocks),
                minimum(frac), maximum(frac))
    end
    file = joinpath(RESULTS, "matrices", "matrices.csv")
    write_csv(file, ["name", "rows", "columns", "nnz", "blocks", "frac_min", "frac_median", "frac_max", "provenance"], rows)
    println("wrote ", file)
end
main()
