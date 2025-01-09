export McCormickLP
struct McCormickLP{A, B} <: AbstractLBDRoutine
    alg::A  # Can be any alg compatible with Optimization.jl
    num_linearizations::B
end

export SumOfSquaresSDP
struct SumOfSquaresSDP{A, B} <: AbstractLBDRoutine
    alg::A  # Can be any alg compatible with JuMP
    num_iters_per_degree_increment::B
    init_max_degree::B
end