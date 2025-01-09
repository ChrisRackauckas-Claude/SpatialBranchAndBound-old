polynomial_problems = Dict()
all_problems = Dict()
correct_obj_val = Dict()

@info "Adding constrained problems written in oracle form"
include(joinpath(@__DIR__, "Constrained/Oracle_form/1D_1constraint.jl"))
include(joinpath(@__DIR__, "Constrained/Oracle_form/ConstrainedRosenbrock.jl"))
include(joinpath(@__DIR__, "Constrained/Oracle_form/mathopt1.jl"))
include(joinpath(@__DIR__, "Constrained/Oracle_form/SimpleTrig.jl"))

include(joinpath(@__DIR__, "Constrained/Polynomials/HockSchittkowski.jl"))