using OptimizationMOI, Gurobi
using SciMLBase
# Load problems: 
include(joinpath(@__DIR__, "../../Problems/all_problems.jl" ))

solver = OptimizationMOI.MOI.OptimizerWithAttributes(Gurobi.Optimizer, "TimeLimit" => 100, "Presolve" => 0, "OutputFlag" => 0)


for (name, prob) in all_problems
    println()
    @info "Solving $name with Gurobi v12"
    try 
        sol = solve(prob, solver)
    catch e
        @show e
        @info "Solution of $name failed with OptimizationMOI.Gurobi"
        continue
    end
        if SciMLBase.successful_retcode(sol)
        @info "Solution of $name: Objective: $(sol.objective)"
    else 
        @info "Solution of $name failed with Gurobi"
    end
    
end

pro
b = polynomial_problems["HockSchittkowski"]
sol = solve(prob, solver)