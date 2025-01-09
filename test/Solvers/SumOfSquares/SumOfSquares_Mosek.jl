using Pkg

if abspath(Base.active_project()) == abspath(joinpath(pwd(), "Project.toml"))
    Pkg.develop(url = abspath(joinpath(@__DIR__, "../../../../SpatialBranchAndBound.jl")))
end # else calling from a repo with SBAB

include(joinpath(@__DIR__, "../../Problems/all_problems.jl" )) 
# Note clash of @variables

using DynamicPolynomials, SumOfSquares, MultivariatePolynomials
using OptimizationMOI, Ipopt, ForwardDiff

using SpatialBranchAndBound

# Load algorithm: 
ipopt_silent = OptimizationMOI.MOI.OptimizerWithAttributes(Ipopt.Optimizer,"print_level" => 0)

using JuMP
using MosekTools
sdp_solver = OptimizationMOI.MOI.OptimizerWithAttributes(Mosek.Optimizer,"QUIET" => true, "INTPNT_CO_TOL_DFEAS" => 1e-7)

alg = SpatialBABOptimizer(;
    LBD_routine = SumOfSquaresSDP(sdp_solver),
    UBD_routine = ipopt_silent,
    branching_strategy = BreadthFirstSearch(),
    node_selection_strategy = HighestLBD(),
    termination_criterion = CompleteEpsilonTol(),
    max_iters = 200,
    abstol =  1e-2
)


all_solutions = Dict()

prob = polynomial_problems["HockSchittkowski"]

@run global_sol, bab_tree = SpatialBranchAndBound.global_solve(prob, alg)
