using SpatialBranchAndBound
using SafeTestsets

const GROUP = get(ENV, "GROUP", "All")

@time begin
    if GROUP == "All"
        @info "Testing full SpatialBranchAndBound.jl"
    end

end