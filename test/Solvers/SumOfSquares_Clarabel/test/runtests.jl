using Pkg

#if abspath(Base.active_project()) == abspath(joinpath(pwd(), "Project.toml"))
Pkg.develop(url = abspath(joinpath(@__DIR__, "../../../../../SpatialBranchAndBound.jl")))
#end # else calling from a repo with SBAB

include(joinpath(@__DIR__, "../../../Problems/all_problems.jl"))
# Note clash of @variables

using DynamicPolynomials, SumOfSquares, MultivariatePolynomials
using OptimizationMOI, Ipopt, ForwardDiff
using Test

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

all_solutions = Dict()
@testset "SumOfSquaresSDP lower bounding - Clarabel SDP solver" begin
    # Every problem definition must load; a broken definition is a real failure,
    # not something to be silently skipped.
    @testset "problem definitions load" begin
        for (path, err) in failed_problem_loads
            @error "Problem failed to load: $path" exception = err
        end
        @test isempty(failed_problem_loads)
    end

    for (name, prob) in polynomial_problems
        println()
        @info "Solving $name with Sum Of Squares lower bounding - Clarabel SDP solver"
        @testset "$name" begin
            global_sol, bab_tree = SpatialBranchAndBound.global_solve(prob, alg)
            @info "Solution of $name: UBD: $(bab_tree.global_ubd), LBD: $(bab_tree.global_lbd)"
            all_solutions[name] = (; global_sol, bab_tree)

            # A successful global solve must produce a finite feasible upper bound,
            # a valid (non-NaN) lower bound that does not exceed the upper bound, and
            # a finite incumbent solution vector.
            @test isfinite(bab_tree.global_ubd)
            @test !isnan(bab_tree.global_lbd)
            @test bab_tree.global_lbd <= bab_tree.global_ubd + alg.abstol
            @test all(isfinite, global_sol)
        end
    end
end
