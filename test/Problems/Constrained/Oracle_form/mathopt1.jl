using Optimization, OptimizationMOI, OptimizationOptimJL, Ipopt
using ForwardDiff
using Test

# Original example: https://github.com/GAMS-dev/gamsworld/ GLOBALLIB benchmark suite

obj_f(x, p=nothing) = 10*((x[1])^0.5 - x[2])^0.5 + (x[1] - 1)^0.5
xL = [-10.0, -15.0]
xU = [20.0, 20.0]
x0 = [8.0, -14.0]

cons(res, x, p=nothing) = (res .= [
    x[1] - x[1]*x[2]
    3*x[1] + 4*x[2]
])

opt_f = OptimizationFunction(obj_f, Optimization.AutoForwardDiff(), cons = cons)
prob = OptimizationProblem(opt_f, x0, [], lb = xL, ub = xU, lcons = [0.0, -Inf], ucons = [0.0, 25])

if isdefined(Main, :polynomial_problems) && isdefined(Main, :all_problems)
    polynomial_problems["MathOpt1"] = prob
    all_problems["MathOpt1"] = prob
    @info "MathOpt1 added to problem lists"
else
    @info "MathOpt1 not added to problem lists"
end
