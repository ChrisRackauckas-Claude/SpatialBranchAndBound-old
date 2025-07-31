struct BreadthFirstSearch <: AbstractBranchingStrategy end

function branch_on_node!(
    bab_tree,
    current_node,
    node_selection_strategy,
    branching_strategy::BreadthFirstSearch,
)
    local x1, x2
    try
        i = argmax(diam.(current_node.host_set))
        x1, x2 = bisect(current_node.host_set, i)
    catch e
        #@debug "Using IntervalBox with IntervalArithmetic at  v0.20"
        x1, x2 = bisect(current_node.host_set)
    end

    (; lbd, ubd) = current_node
    priority =
        calc_priority(current_node, node_selection_strategy; num_iters = bab_tree.num_iters)

    if maximum(diam.(x1)) >= bab_tree.abstol
        enqueue!(bab_tree.node_list, BABNode(x1, lbd, ubd) => priority)
    end
    if maximum(diam.(x2)) >= bab_tree.abstol
        enqueue!(bab_tree.node_list, BABNode(x2, lbd, ubd) => priority)
    end
end
