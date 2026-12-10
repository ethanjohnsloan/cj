using Plots
using NaNMath

include(joinpath(@__DIR__, "../../functions.jl"))
 
q = 10
x = range(0.40, 1.00, length=500)
gamma = 5/3
eta = eta_cj(q, gamma=gamma)

y_rayleigh = rayleigh.(x, eta)
y_evil_rayleigh = evil_rayleigh.(x, q, gamma=gamma, h=10^(-8))

t_approx = y_rayleigh .* x
t_evil_approx = y_evil_rayleigh .* x

S_approx = entropy.(x, t_approx, q, gamma=gamma)
S_evil_approx = entropy.(x, t_evil_approx, q, gamma=gamma)

p = plot(x, S_approx, size = (900, 600), label = "entropy approx", lw=2, xlabel = "x", ylabel = "y", title = "A Tale of Two Entropies", ylims = (0,4), legend = :topright)

plot!(p, x, S_evil_approx, label = "evil entropy approx", lw=2)
savefig(p, "plot_approx.png")
display(p)

