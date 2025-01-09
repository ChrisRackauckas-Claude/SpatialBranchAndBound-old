export McCormickLP
struct McCormickLP{A, B} <: AbstractLBDRoutine
    alg::A  # Can be any alg compatible with Optimization.jl
    num_linearizations::B
end

export SumOfSquaresSDP
struct SumOfSquaresSDP{A} <: AbstractLBDRoutine
    alg::A  # Can be any alg compatible with JuMP
end