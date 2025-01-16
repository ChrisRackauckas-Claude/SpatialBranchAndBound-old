using Pkg
using OrderedCollections

#if abspath(Base.active_project()) == abspath(joinpath(pwd(), "Project.toml"))
    Pkg.develop(url = abspath(joinpath(@__DIR__, "../../../../../SpatialBranchAndBound.jl")))
#end

using OptimizationMOI, Ipopt, ForwardDiff
using McCormick

using SpatialBranchAndBound

# Load algorithm: 
ipopt_silent = OptimizationMOI.MOI.OptimizerWithAttributes(Ipopt.Optimizer,"print_level" => 0)
alg = SpatialBABOptimizer(;
    LBD_routine = McCormickLP(ipopt_silent, 5),
    UBD_routine = ipopt_silent,
    branching_strategy = BreadthFirstSearch(),
    node_selection_strategy = HighestLBD(),
    termination_criterion = CompleteEpsilonTol(),
    max_iters = 1000,
    abstol =  1e-2
)

# Load problems: 
include(joinpath(@__DIR__, "../../../Problems/all_problems.jl" ))

#= prob = all_problems["2D1Constraint"]
global_sol, bab_tree = SpatialBranchAndBound.global_solve(prob, alg) =#

all_solutions = OrderedDict()
for (name, prob) in all_problems
    println()
    @info "Solving $name with McCormickLP lower bounding"
    try 
        global_sol, bab_tree = SpatialBranchAndBound.global_solve(prob, alg)
        @info "Solution of $name: UBD: $(bab_tree.global_ubd), LBD: $(bab_tree.global_lbd)"
        all_solutions[name] = (; global_sol, bab_tree)
    catch e
        @show e
        @info "Solution of $name failed with McCormickLP"
        continue
    end
end
