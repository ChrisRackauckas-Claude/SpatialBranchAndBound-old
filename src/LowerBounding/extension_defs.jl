export McCormickLP
struct McCormickLP{A, B} <: SpatialBranchAndBound.AbstractLBDRoutine
    alg::A  # Can be any alg compatible with Optimization.jl
    num_linearizations::B
end