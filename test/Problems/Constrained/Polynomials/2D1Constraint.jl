using Optimization
using ModelingToolkit, Symbolics


# 1. Optimization problem written in MTK/symbolic form: 
vars = @variables begin
    x, [bounds = (-4.0, 4.0)]
    y, [bounds = (-4.0, 4.0)]
end

start_vals = (ModelingToolkit.getbounds(vars).lb .+ ModelingToolkit.getbounds(vars).ub) ./ 2
obj = x^4 + y^4

eqns = [
    x^2 + y^2 ≲ 4
    x^2 + y^2 ≳ 1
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
    polynomial_problems["2D1Constraint"] = prob
    all_problems["2D1Constraint"] = prob
    @info "2D1Constraint added to problem lists"
else
    @info "2D1Constraint not added to problem lists"
end
