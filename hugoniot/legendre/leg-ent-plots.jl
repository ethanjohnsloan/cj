using Plots
using NaNMath

include(joinpath(@__DIR__, "../../functions.jl"))
 
q = 10
x = range(0.40, 1.00, length=500)
gamma = 5/3
eta = eta_cj(q, gamma=gamma)
t = x .* hugoniot.(x, q, gamma=gamma)

S_hug = entropy.(x, t, q, gamma=gamma)
S_leg = leg_ent_rl_x.(x, eta, gamma=gamma)

p = plot(x, S_hug, size = (900, 600), label = "Scorah's entropy", lw=2, xlabel = "x", ylabel = "y", ylims = (0,4), legend = :topright)

plot!(p, x, S_leg, label="Entropy Legendre", lw=2)
savefig(p, "entropy_legendre_plot2.png")
display(p)

