using Pkg

#if abspath(Base.active_project()) == abspath(joinpath(pwd(), "Project.toml"))
Pkg.develop(url = abspath(joinpath(@__DIR__, "../../../../../SpatialBranchAndBound.jl")))
#end # else calling from a repo with SBAB

include(joinpath(@__DIR__, "../../../Problems/all_problems.jl"))
# Note clash of @variables

using DynamicPolynomials, SumOfSquares, MultivariatePolynomials
using OptimizationMOI, Ipopt, ForwardDiff

using SpatialBranchAndBound

# Load algorithm: 
ipopt_silent =
    OptimizationMOI.MOI.OptimizerWithAttributes(Ipopt.Optimizer, "print_level" => 0)

using JuMP
using Clarabel
sdp_solver = OptimizationMOI.MOI.OptimizerWithAttributes(
    Clarabel.Optimizer,
    "verbose" => false,
    "tol_feas" => 1e-7,
)
num_iters_per_degree_increment = 5
init_max_degree = 2

alg = SpatialBABOptimizer(;
    LBD_routine = SumOfSquaresSDP(
        sdp_solver,
        num_iters_per_degree_increment,
        init_max_degree,
    ),
    UBD_routine = ipopt_silent,
    branching_strategy = BreadthFirstSearch(),
    node_selection_strategy = HighestLBD(),
    termination_criterion = CompleteEpsilonTol(),
    max_iters = 20,
    abstol = 1e-2,
)

#= prob = polynomial_problems["HockSchittkowski"]
global_sol, bab_tree = SpatialBranchAndBound.global_solve(prob, alg) =#

#ENV["JULIA_DEBUG"] = "SpatialBranchAndBound"
#ENV["JULIA_DEBUG"] = "SumOfSquaresSDPSpatialBranchAndBoundExt"
all_solutions = Dict()
for (name, prob) in polynomial_problems
    println()
    @info "Solving $name with Sum Of Squares lower bounding - Clarabel SDP solver"
    try
        global_sol, bab_tree = SpatialBranchAndBound.global_solve(prob, alg)
        @info "Solution of $name: UBD: $(bab_tree.global_ubd), LBD: $(bab_tree.global_lbd)"
        all_solutions[name] = (; global_sol, bab_tree)
    catch e
        @show e
        @info "Solution of $name failed with SumOfSquaresSDP - Clarabel SDP solver"
        continue
    end
end
