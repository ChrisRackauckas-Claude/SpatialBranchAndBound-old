module SumOfSquaresSDPSpatialBranchAndBoundExt

    using DynamicPolynomials
    using SumOfSquares
    using JuMP

    using ModelingToolkit, Symbolics
    const MTK = ModelingToolkit

    using SpatialBranchAndBound

    function solve_SOS(; solver, obj, domain, maxdegree)
        model = SOSModel(solver)
        JuMP.@variable(model, α)
        @objective(model, Max, α)
        @constraint(model, c, obj >= α, domain = domain, maxdegree = maxdegree)
        optimize!(model)
        return model
    end

    function SpatialBranchAndBound.get_LBD(prob, host_set, LBD_routine::SpatialBranchAndBound.SumOfSquaresSDP{A}) where {A}
        mtk_unknowns = MTK.get_unknowns(prob.f.sys)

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

        model = solve_SOS(; solver = LBD_routine.alg, obj = obj_poly, domain = K, maxdegree = 2)

        if termination_status(model) == JuMP.OPTIMAL
            lbd_bound = objective_value(model)
            return SpatialBranchAndBound.SubProblemSolution(; retcode = SpatialBranchAndBound.OPTIMAL, bound = lbd_bound, solution = NaN)
        end
        @debug "Lower bound routine failed"
        return SpatialBranchAndBound.DefaultSubProblemSolution()
    end
end