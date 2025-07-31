using Optimization

# Taken from Applied Interval Analysis: Luc Jaulin, Michel Kieffer, Olivier Didrit, Eric Walter. Example 5.4.:
branin(u, p) =
    (u[2] - (5.1/(4π^2))*u[1]^2 + (5/π)*u[1] - 6)^2 + 10*(1 - 1/(8π))*cos(u[1]) + 10

#= u_1 = LinRange(-5, 10, 100)
u_2 = LinRange(0, 15, 100)
z = [branin([u1, u2], nothing) for u1 in u_1, u2 in u_2]

surface(u_1, u_2, z, title="Branin Function", xlabel="x", ylabel="y", zlabel="f(x, y)", color=:viridis)
 =#
u0 = zeros(2) # u0 does not matter when using a global optimizer
prob = OptimizationProblem(branin, u0, nothing, lb = [-5, 0], ub = [10, 15])

if isdefined(Main, :all_problems)
    all_problems["Branin"] = prob
    @info "Branin added to problem lists"
else
    @info "Branin not added to problem lists"
end
