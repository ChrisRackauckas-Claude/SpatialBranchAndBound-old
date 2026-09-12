using BenchmarkTools
using ForwardDiff
using Optimization
using SpatialBranchAndBound

const SUITE = BenchmarkGroup()

function quartic_problem()
    f(x, p = nothing) = (x[1]^2 - 2)^2
    opt_f = OptimizationFunction(f, Optimization.AutoForwardDiff())
    return OptimizationProblem(opt_f, [0.0]; lb = [-2.5], ub = [2.5])
end

function rosenbrock_problem()
    f(x, p = nothing) = (1.0 - x[1])^2 + 100.0 * (x[2] - x[1]^2)^2
    opt_f = OptimizationFunction(f, Optimization.AutoForwardDiff())
    return OptimizationProblem(opt_f, [0.0, 0.0]; lb = [-2.0, -2.0], ub = [2.0, 2.0])
end

function interval_alg(; max_iters = 200, abstol = 1.0e-4)
    return SpatialBABOptimizer(;
        LBD_routine = IntervalLBD(),
        UBD_routine = IntervalMidPoint(),
        branching_strategy = BreadthFirstSearch(),
        node_selection_strategy = HighestLBD(),
        termination_criterion = CompleteEpsilonTol(),
        max_iters = max_iters,
        abstol = abstol,
    )
end

SUITE["interval_bab"] = BenchmarkGroup()
SUITE["interval_bab"]["construct"] = @benchmarkable interval_alg()
SUITE["interval_bab"]["quartic_1d"] = @benchmarkable SpatialBranchAndBound.global_solve(
    quartic_problem(), interval_alg()
)
SUITE["interval_bab"]["rosenbrock_2d"] = @benchmarkable SpatialBranchAndBound.global_solve(
    rosenbrock_problem(), interval_alg()
)
