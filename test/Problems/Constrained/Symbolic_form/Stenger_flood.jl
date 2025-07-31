using ModelingToolkit, Symbolics

unks = Symbolics.@variables begin
    x[1:2], [bounds=(49.0, 51.0)]
    y[1], [bounds=(0.0, 1.0)]
end
cstrs = [
    y[1] ≲ 1.0
    x[1]*y[1] + x[2]*(1.0 - y[1]) ~ 50.0
]
sys = OptimizationSystem(
    (-1.0 + y[1])*((1.0 / (18.0*sqrt((1/5000)*(54.5 - x[2]))))^(3/5)) -
    y[1]*((1 / (18sqrt((1/5000)*(54.5 - x[1]))))^(3/5)),
    reduce(vcat, Symbolics.scalarize.(unks)),
    [];
    constraints = cstrs,
    name = :sys,
)
sys = structural_simplify(sys)
prob = OptimizationProblem(
    sys,
    unknowns(sys) .=> [50.0, 50.5, 0.25],
    [],
    cons_j = true,
    cons_h = true,
    grad = true,
    hess = true,
)#, nanmath = false)

if isdefined(Main, :all_problems)
    all_problems["StengerFlood"] = prob
    @info "StengerFlood added to problem lists"
else
    @info "StengerFlood not added to problem lists"
end
