using Optimization, OptimizationMOI, OptimizationOptimJL, Ipopt
using ForwardDiff

rosenbrock(x, p) = (p[1] - x[1])^2 + p[2] * (x[2] - x[1]^2)^2
xL = [-1.0, -1.0]
xU = [1.0, 1.0]
x0 = (xL .+ xU) ./ 2.0
_p = [1.0, 1.0]

cons(res, x, p) = (res .= [x[1]^2 + x[2]^2, x[1] * x[2]])

opt_f = OptimizationFunction(rosenbrock, Optimization.AutoForwardDiff(), cons = cons)
prob = OptimizationProblem(opt_f, x0, _p, lb = xL, ub = xU, lcons = [-Inf, -1.0], ucons = [0.8, 2.0])

if isdefined(Main, :polynomial_problems) && isdefined(Main, :all_problems)
    polynomial_problems["ConstrainedRosenbrock"] = prob
    all_problems["ConstrainedRosenbrock"] = prob
    @info "ConstrainedRosenbrock added to problem lists"
else
    @info "ConstrainedRosenbrock not added to problem lists"
end
