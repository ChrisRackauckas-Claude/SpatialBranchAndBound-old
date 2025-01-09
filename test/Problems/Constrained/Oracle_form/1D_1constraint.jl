using Optimization, OptimizationMOI, OptimizationOptimJL, Ipopt
using ForwardDiff

using IntervalArithmetic

f(x, p = nothing) = x[1] 

xL = [-4.0]
xU = [4.0]
x0 = (xL .+ xU) ./ 2.0
host_set = IntervalBox(xL, xU)

g(x) = (x[1] + 1)*(3 − x[1])
cons(res, x, p = nothing) = (res .= (x[1] + 1)*(3 − x[1]))

optprob = OptimizationFunction(f, Optimization.AutoForwardDiff(), cons = cons)
prob = OptimizationProblem(optprob, x0, [], lb = xL, ub = xU, lcons = [-Inf], ucons = [0.0])

if isdefined(Main, :polynomial_problems) && isdefined(Main, :all_problems)
    polynomial_problems["1D1constraint"] = prob
    all_problems["1D1constraint"] = prob
    @info "1D1constraint added to problem lists"
else
    @info "1D1constraint not added to problem lists"
end

