using Optimization, ModelingToolkit, Symbolics
using ForwardDiff

vars = @variables begin
    x1, [bounds = (0.0, 10.0)]
    x2, [bounds = (0.0, 10.0)]
    x3, [bounds = (0.0, 10.0)]
    x4, [bounds = (0.0, 10.0)]
    x5, [bounds = (0.0, 10.0)]
    x6, [bounds = (0.0, 10.0)]
    obj, [bounds = (-100.0, 10.0)]
end

obj = (
    0.5*x1*x2 - x1*x1 + 0.5*x2*x1 - x2*x2 + 0.5*x2*x3 + 0.5*x3*x2 - x3*x3 +
    0.5*x3*x4 +
    0.5*x4*x3 - x4*x4 +
    0.5*x4*x5 +
    0.5*x5*x4 - x5*x5 +
    0.5 * x5 * x6 +
    0.5*x6*x5 - x6*x6
)

eqns = [
    - x1 - 2*x2 - 3*x3 - 4*x4 - 5*x5 - 6*x6 ≲ 0
    - 2*x1 - 3*x2 - 4*x3 - 5*x4 - 6*x5 - x6 ≲ 0
    - 3*x1 - 4*x2 - 5*x3 - 6*x4 - x5 - 2*x6 ≲ 0
    - 4*x1 - 5*x2 - 6*x3 - x4 - 2*x5 - 3*x6 ≲ 0
    - 5*x1 - 6*x2 - x3 - 2*x4 - 3*x5 - 4*x6 ≲ 0
    - 6*x1 - x2 - 2*x3 - 3*x4 - 4*x5 - 5*x6 ≲ 0
    x1 + 2*x2 + 3*x3 + 4*x4 + 5*x5 + 6*x6 ≲ 21
    2*x1 + 3*x2 + 4*x3 + 5*x4 + 6*x5 + x6 ≲ 21
    3*x1 + 4*x2 + 5*x3 + 6*x4 + x5 + 2*x6 ≲ 21
    4*x1 + 5*x2 + 6*x3 + x4 + 2*x5 + 3*x6 ≲ 21
    5*x1 + 6*x2 + x3 + 2*x4 + 3*x5 + 4*x6 ≲ 21
    6*x1 + x2 + 2*x3 + 3*x4 + 4*x5 + 5*x6 ≲ 21
]

@named opt_sys = OptimizationSystem(obj, vars, []; constraints = eqns)
sysRed = structural_simplify(opt_sys)

prob = OptimizationProblem(
    sysRed,
    unknowns(sysRed) .=> 0.01,
    [],
    cons_j = true,
    cons_h = true,
    grad = true,
    hess = true,
)

if isdefined(Main, :all_problems)
    all_problems["MINLPLIB_st_qpk2"] = prob
    polynomial_problems["MINLPLIB_st_qpk2"] = prob
    @info "MINLPLIB_st_qpk2 added to problem lists"
else
    @info "MINLPLIB_st_qpk2 not added to problem lists"
end

#= @test bab_tree.global_ubd ≈ -12.25 atol=1e-2
@test_broken @assert bab_tree.global_lbd >= -13.0  =#
