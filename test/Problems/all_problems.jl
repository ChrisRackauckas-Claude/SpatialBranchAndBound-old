using OrderedCollections

polynomial_problems = OrderedDict()
all_problems = OrderedDict()
correct_obj_val = OrderedDict()

@info "Adding unconstrained problems in oracle form"
include(joinpath(@__DIR__, "Unconstrained/Oracle_form/1D_quartic_nonconvex.jl"))
include(joinpath(@__DIR__, "Unconstrained/Oracle_form/Branin_function.jl"))
include(joinpath(@__DIR__, "Unconstrained/Oracle_form/rosenbrock_function.jl"))

@info "Adding constrained problems written in oracle form"
include(joinpath(@__DIR__, "Constrained/Oracle_form/1D_1constraint.jl"))
include(joinpath(@__DIR__, "Constrained/Oracle_form/Constrained_Rosenbrock.jl"))
include(joinpath(@__DIR__, "Constrained/Oracle_form/mathopt1.jl"))
include(joinpath(@__DIR__, "Constrained/Oracle_form/SimpleTrig.jl"))

@info "Adding constrained problems written in symbolic form"

include(joinpath(@__DIR__, "Constrained/Polynomials/HockSchittkowski.jl"))
include(joinpath(@__DIR__, "Constrained/Polynomials/2D1Constraint.jl"))
include(joinpath(@__DIR__, "Constrained/Symbolic_form/MINLPLIB/ex14_1_5.jl"))
include(joinpath(@__DIR__, "Constrained/Symbolic_form/MINLPLIB/st_qpk2.jl"))
include(joinpath(@__DIR__, "Constrained/Symbolic_form/abel.jl"))
include(joinpath(@__DIR__, "Constrained/Symbolic_form/Stenger_flood.jl"))

