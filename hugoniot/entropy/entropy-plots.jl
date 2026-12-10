using Plots

include(joinpath(@__DIR__, "../../functions.jl"))
 
q = 10
x = range(0.40, 1.00, length=500)
gamma = 5/3
eta = eta_cj(q, gamma=gamma)

y_rayleigh = rayleigh.(x, eta)
y_evil_rayleigh = evil_rayleigh.(x, q, gamma=gamma, h=10^(-8))

t = y_rayleigh .* x
t_evil = y_evil_rayleigh .* x

S = entropy.(x, t, q, gamma=gamma)
S_evil = entropy.(x, t_evil, q, gamma=gamma)

p = plot(x, S, size = (900, 600), label = "entropy", lw=2, xlabel = "x", ylabel = "y", title = "A Tale of Two Entropies", ylims = (0,30), legend = :topright)

plot!(p, x, S_evil, label = "evil entropy", lw=2)
savefig(p, "entropyapprox_plot.png")
display(p)

