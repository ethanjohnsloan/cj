using Plots

include(joinpath(@__DIR__, "../functions.jl"))
 
q = 10
x = range(0.8, 3, length=500)
gamma = 5/3
eta = eta_cj(q, gamma=gamma)

right_bern = bernoulli_rhs.(x, eta)
right_bern_scorah = bernoulli_rhs_scorah.(x, q, gamma=gamma)


p = plot(x, right_bern, size = (900, 600), label = "RHS of Bern. Eq.", lw=2, xlabel = "x", ylabel = "y", title = "RHS of Bern. Eq., correct and mistaken a la Scorah", ylims = (-1,10), legend = :topright)

plot!(p, x, right_bern_scorah, label = "Scorah RHS of Bern. Eq.", lw=2)
savefig(p, "bernoulli_plot.png")
display(p)
