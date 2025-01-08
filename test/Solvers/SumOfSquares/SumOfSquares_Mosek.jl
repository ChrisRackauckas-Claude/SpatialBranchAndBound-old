using Pkg

if abspath(Base.active_project()) == abspath(joinpath(pwd(), "Project.toml"))
    Pkg.develop(url = abspath(joinpath(@__DIR__, "../../../../SpatialBranchAndBound.jl")))
end # else calling from a repo with SBAB

include(joinpath(@__DIR__, "../../Problems/all_problems.jl" )) 
# Note clash of @variables

using DynamicPolynomials, SumOfSquares, MultivariatePolynomials
using OptimizationMOI, Ipopt, ForwardDiff

using SpatialBranchAndBound

using ModelingToolkit, Symbolics
const MTK = ModelingToolkit
# Load algorithm: 
ipopt_silent = OptimizationMOI.MOI.OptimizerWithAttributes(Ipopt.Optimizer,"print_level" => 0)

#= alg = SpatialBABOptimizer(;
    LBD_routine = McCormickLP(ipopt_silent, 5),
    UBD_routine = ipopt_silent,
    branching_strategy = BreadthFirstSearch(),
    node_selection_strategy = HighestLBD(),
    termination_criterion = CompleteEpsilonTol(),
    max_iters = 200,
    abstol =  1e-2
)
 =#

 # Load problems:


all_solutions = Dict()

prob = polynomial_problems["HockSchittkowski"]

mtk_unknowns = MTK.get_unknowns(prob.f.sys)
mtk_var_names = getproperty.(mtk_unknowns, :name)


#= expr = Expr(:macrocall, Symbol("@polyvar"), mtk_var_names...)
polyvars = eval(expr) =#

# Default ordering types (as used by the @polyvar macro)
#= default_var_order   = DynamicPolynomials.Commutative{DynamicPolynomials.CreationOrder}
default_monom_order = DynamicPolynomials.Graded{DynamicPolynomials.LexOrder}
default_complex_kind = DynamicPolynomials.REAL

polyvars = [DynamicPolynomials.Variable(String(v), default_var_order, default_monom_order, default_complex_kind) for v in mtk_var_names]

vars_sub = Dict(mtk_unknowns .=> polyvars)
 =#

# Trying with @polyvar but vector version 
@polyvar poly_x[1:length(mtk_unknowns)]

vars_sub = Dict(mtk_unknowns[i] => poly_x[i] for i in 1:length(mtk_unknowns))

obj_mtk = MTK.get_op(prob.f.sys)
obj_poly = MTK.substitute(obj_mtk, vars_sub)

all_constraints_mtk = MTK.get_constraints(prob.f.sys)
equality_cons_mtk = filter(e -> e isa Equation, all_constraints_mtk)
equality_cons_mtk = map(e -> e.lhs - e.rhs, equality_cons_mtk)
equality_cons_poly = map(identity, [MTK.substitute(e, vars_sub) for e in equality_cons_mtk])

inequality_cons_mtk = filter(e -> e isa Inequality, all_constraints_mtk)
geq_inequality_cons_mtk = []
for i in inequality_cons_mtk
    if i.relational_op == Symbolics.geq 
        push!(geq_inequality_cons_mtk, i.lhs - i.rhs)
    elseif i.relational_op == Symbolics.leq
        push!(geq_inequality_cons_mtk, i.rhs - i.lhs)
    else
        error("Unknown relational operator")
    end
end

# Add variable bounds as inequalities:
lb, ub = MTK.getbounds(mtk_unknowns)

for var in mtk_unknowns
    lb, ub = MTK.getbounds(var)
    push!(geq_inequality_cons_mtk, var - lb)
    push!(geq_inequality_cons_mtk, ub - var)
end

geq_inequality_cons_poly = [MTK.substitute(e, vars_sub) for e in geq_inequality_cons_mtk]

if length(equality_cons_poly) == 0
    K = SumOfSquares.basic_semialgebraic_set(FullSpace(), geq_inequality_cons_poly)
else
    K = basic_semialgebraic_set(algebraic_set(equality_cons_poly), geq_inequality_cons_poly)
end


using JuMP
using MosekTools
solver = OptimizationMOI.MOI.OptimizerWithAttributes(Mosek.Optimizer,"QUIET" => true, "INTPNT_CO_TOL_DFEAS" => 1e-7)

function solve_SOS(; solver, obj, domain, maxdegree)
    model = SOSModel(solver)
    JuMP.@variable(model, α)
    @objective(model, Max, α)
    @constraint(model, c, obj >= α, domain = domain, maxdegree = maxdegree)
    optimize!(model)
    return model
end

model = solve_SOS(; solver = solver, obj = obj_poly, domain = K, maxdegree = 2)

#= 
@polyvar x1 x2 x3 x4 x5 x6 x7 x8

inequality_vec = [
    1 - 0.0025 * (x4 + x6)
    1 - 0.0025 * (-x4 + x5 + x7)
    1 - 0.01 * (-x5 + x8)
    250000/3 - (100x1 - x1 * x6 + 8333.33252x4)
    0 - (x2 * x4 - x2 * x7 - 1250x4 + 1250x5)
    0 - (x3 * x5 - x3 * x8 - 2500x5 + 1250000)
    
    # Bounds: 
    x1 - 100
    10000 - x1
    x2 - 1000
    10000 - x2
    x3 - 1000
    10000 - x3
    x4 - 10
    1000 - x4
    x5 - 10
    1000 - x5
    x6 - 10
    1000 - x6
    x7 - 10
    1000 - x7
    x8 - 10
    1000 - x8
]

p1 = inequality_vec[1]
K2 = basic_semialgebraic_set(FullSpace(), inequality_vec) =#

map(i -> typeof(inequality_vec[i]) == typeof(geq_inequality_cons_poly[i]), 1:length(inequality_vec))