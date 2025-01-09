using Optimization, OptimizationMOI, OptimizationOptimJL, Ipopt
using ForwardDiff
using Test

# Original example: https://github.com/GAMS-dev/gamsworld/ GLOBALLIB benchmark suite

obj_f(x, p=nothing) = sin(11*x[1]) + cos(13*x[1]) - sin(17*x[1]) - cos(19*x[1])
xL = [-2.0]
xU = [5.0]
x0 = [1.0]

cons(res, x, p=nothing) = (res .= [-x[1] + 5*sin(x[1])])

opt_f = OptimizationFunction(obj_f, Optimization.AutoForwardDiff(), cons = cons)
prob = OptimizationProblem(opt_f, x0, [], lb = xL, ub = xU, lcons = [-Inf], ucons = [0.0])

if isdefined(Main, :all_problems)
    all_problems["SimpleTrig"] = prob
    correct_obj_val["SimpleTrig"] = -3.76250149
    @info "SimpleTrig added to problem lists"
else
    @info "SimpleTrig not added to problem lists"
end

#= @test isapprox(bab_tree.global_ubd, -3.76250149, atol = 1e-2)  
@test isapprox(bab_tree.global_sol, [2.66695657], atol = 1e-2) =#

