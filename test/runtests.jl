using Test, BCDMO, LinearAlgebra, SparseArrays, Random

@testset "BCDMO" begin
    include("unit.jl")
    include("counts.jl")
end
