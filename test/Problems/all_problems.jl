using OrderedCollections

polynomial_problems = OrderedDict()
all_problems = OrderedDict()
correct_obj_val = OrderedDict()

# Problem files whose definition failed to load (e.g. a problem that no longer
# constructs under the current dependency versions). These are recorded rather
# than allowed to abort loading of the remaining problems, so that every working
# problem still gets solved and asserted. The solver test suites assert that this
# collection is empty, so a broken problem definition surfaces as a real test
# failure instead of a silently swallowed crash.
failed_problem_loads = OrderedDict{String,Any}()

function include_problem(path)
    try
        include(joinpath(@__DIR__, path))
    catch e
        @error "Problem definition failed to load: $path" exception = (e, catch_backtrace())
        failed_problem_loads[path] = e
    end
end

@info "Adding unconstrained problems in oracle form"
include_problem("Unconstrained/Oracle_form/1D_quartic_nonconvex.jl")
include_problem("Unconstrained/Oracle_form/Branin_function.jl")
include_problem("Unconstrained/Oracle_form/rosenbrock_function.jl")

@info "Adding constrained problems written in oracle form"
include_problem("Constrained/Oracle_form/1D_1constraint.jl")
include_problem("Constrained/Oracle_form/Constrained_Rosenbrock.jl")
include_problem("Constrained/Oracle_form/mathopt1.jl")
include_problem("Constrained/Oracle_form/SimpleTrig.jl")

@info "Adding constrained problems written in symbolic form"

include_problem("Constrained/Polynomials/HockSchittkowski.jl")
include_problem("Constrained/Polynomials/2D1Constraint.jl")
include_problem("Constrained/Symbolic_form/MINLPLIB/ex14_1_5.jl")
include_problem("Constrained/Symbolic_form/MINLPLIB/st_qpk2.jl")
include_problem("Constrained/Symbolic_form/abel.jl")
include_problem("Constrained/Symbolic_form/Stenger_flood.jl")
