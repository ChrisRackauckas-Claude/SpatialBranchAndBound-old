using Pkg
Pkg.add(url = abspath(joinpath(@__DIR__, "../../../SpatialBranchAndBound.jl")))

using SpatialBranchAndBound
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

start_vals = (ModelingToolkit.getbounds(vars).lb .+ ModelingToolkit.getbounds(vars).ub)./2
obj = x1 + x2 + x3

eqns = [
    0.0025 * (x4 + x6) ≲ 1
    0.0025 * (-x4 + x5 + x7) ≲ 1
    0.01 * (-x5 + x8) ≲ 1
    100x1 - x1 * x6 + 8333.33252x4 ≲ 250000/3
    x2 * x4 - x2 * x7 - 1250x4 + 1250x5 ≲ 0
    x3 * x5 - x3 * x8 - 2500x5 + 1250000 ≲ 0
]

@named sys = OptimizationSystem(obj, vars, []; constraints = eqns)
sys_red = structural_simplify(sys)

prob = OptimizationProblem(sys_red, vars .=> start_vals, [])#, unknowns(sysRed) .=> 150.0, [], cons_j=true, cons_h=true, grad = true, hess = true)


# 2. Equivalent translation written in SOS semantics: 
using DynamicPolynomials, DynamicPolynomials

@polyvar x[1:8]
p = sum(x[1:3])

#=
# Written with SOS macros:
K = @set 0.0025 * (x[4] + x[6]) <= 1 &&
    0.0025 * (-x[4] + x[5] + x[7]) <= 1 &&
    0.01 * (-x[5] + x[8]) <= 1 &&
    100x[1] - x[1] * x[6] + 8333.33252x[4] <= 250000/3 &&
    x[2] * x[4] - x[2] * x[7] - 1250x[4] + 1250x[5] <= 0 &&
    x[3] * x[5] - x[3] * x[8] - 2500x[5] + 1250000 <= 0 &&
    100 <= x[1] && 
    x[1] <= 10000 &&
    1000 <= x[2] &&
    x[2] <= 10000 &&
    1000 <= x[3] &&
    x[3] <= 10000 &&
    10 <= x[4] &&
    x[4] <= 1000 &&
    10 <= x[5] &&
    x[5] <= 1000 &&
    10 <= x[6] &&
    x[6] <= 1000 &&
    10 <= x[7] &&
    x[7] <= 1000 &&
    10 <= x[8] && 
    x[8] <= 1000 =#

# Using vector and function notation without the macro: 
inequality_vec = [
    1 - 0.0025 * (x[4] + x[6])
    1 - 0.0025 * (-x[4] + x[5] + x[7])
    1 - 0.01 * (-x[5] + x[8])
    250000/3 - (100x[1] - x[1] * x[6] + 8333.33252x[4])
    0 - (x[2] * x[4] - x[2] * x[7] - 1250x[4] + 1250x[5])
    0 - (x[3] * x[5] - x[3] * x[8] - 2500x[5] + 1250000)
    
    # Bounds: 
    x[1] - 100
    10000 - x[1]
    x[2] - 1000
    10000 - x[2]
    x[3] - 1000
    10000 - x[3]
    x[4] - 10
    1000 - x[4]
    x[5] - 10
    1000 - x[5]
    x[6] - 10
    1000 - x[6]
    x[7] - 10
    1000 - x[7]
    x[8] - 10
    1000 - x[8]
]

equality_vec = []
#push!(equality_vec,  1 - 0.0025 * (x[4] + x[6]))
equality_vec = map(identity, equality_vec) # type inference

if length(equality_vec) == 0
    K2 = basic_semialgebraic_set(FullSpace(), inequality_vec)
else
    K2 = basic_semialgebraic_set(algebraic_set(equality_vec), inequality_vec)
end
    
import Clarabel
solver = Clarabel.Optimizer

function solve(d, solver)
    model = SOSModel(solver)
    @variable(model, α)
    @objective(model, Max, α)
    @constraint(model, c, p >= α, domain = K2, maxdegree = d)
    optimize!(model)
    println(solution_summary(model))
    return model
end

model2 = solve(2, solver)

# %% Mosek: 
using JuMP
using MosekTools
solver = Mosek.Optimizer
model = Model(solver)
set_attribute(model, "QUIET", true)
set_attribute(model, "INTPNT_CO_TOL_DFEAS", 1e-7)

model2 = solve(2, solver)

ν2 = moment_matrix(model2[:c])
η = atomic_measure(ν2, 1e-3) # Returns nothing as the dual is not atomic

# Using clarabel: 
using Clarabel
solver = Clarabel.Optimizer