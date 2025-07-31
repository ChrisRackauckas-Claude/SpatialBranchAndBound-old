using Optimization
using ModelingToolkit, Symbolics


# 1. Optimization problem written in MTK/symbolic form: 
vars = @variables begin
    x1, [bounds = (100.0, 10000.0)]
    x2, [bounds = (1000.0, 10000.0)]
    x3, [bounds = (1000.0, 10000.0)]
    x4, [bounds = (10.0, 1000.0)]
    x5, [bounds = (10.0, 1000.0)]
    x6, [bounds = (10.0, 1000.0)]
    x7, [bounds = (10.0, 1000.0)]
    x8, [bounds = (10.0, 1000.0)]
end

start_vals = (ModelingToolkit.getbounds(vars).lb .+ ModelingToolkit.getbounds(vars).ub) ./ 2
obj = x1 + x2 + x3

eqns = [
    0.0025 * (x4 + x6) ≲ 1
    0.0025 * (-x4 + x5 + x7) ≲ 1
    0.01 * (-x5 + x8) ≲ 1
    100.0x1 - x1 * x6 + 8333.33252x4 ≲ 250000.0/3
    x2 * x4 - x2 * x7 - 1250.0*x4 + 1250.0*x5 ≲ 0
    x3 * x5 - x3 * x8 - 2500.0*x5 + 1250000.0 ≲ 0
]

@named sys = OptimizationSystem(obj, vars, []; constraints = eqns)
sys_red = structural_simplify(sys)

prob = OptimizationProblem(
    sys_red,
    vars .=> start_vals,
    [],
    cons_j = true,
    cons_h = true,
    grad = true,
    hess = true,
)

if isdefined(Main, :polynomial_problems) && isdefined(Main, :all_problems)
    polynomial_problems["HockSchittkowski"] = prob
    all_problems["HockSchittkowski"] = prob
    @info "HockSchittkowski added to problem lists"
else
    @info "HockSchittkowski not added to problem lists"
end
