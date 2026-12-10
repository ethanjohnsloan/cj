using Plots
using NaNMath

include(joinpath(@__DIR__, "../../functions.jl"))
 
q = 10
x = range(0.40, 1.00, length=500)
gamma = 5/3
eta = eta_cj(q, gamma=gamma)

y_rayleigh = rayleigh.(x, eta)
y_evil_rayleigh = evil_rayleigh.(x, q, gamma=gamma, h=10^(-8))
y_hug = hugoniot.(x, q, gamma=gamma)
y_evil_hug = hugoniot_corr.(x, q, gamma=gamma)

t_approx = y_rayleigh .* x
t_evil_approx = y_evil_rayleigh .* x
t = y_hug .* x
t_evil = y_evil_hug .* x

S = entropy.(x, t, q, gamma=gamma)
S_evil = entropy.(x, t_evil, q, gamma=gamma)
S_approx = entropy.(x, t_approx, q, gamma=gamma)
S_evil_approx = entropy.(x, t_evil_approx, q, gamma=gamma)

p = plot(x, S_approx, size = (900, 600), label = "entropy approx", lw=2, xlabel = "x", ylabel = "y", title = "A Tale of Two Entropies", ylims = (0,4), legend = :topright)

plot!(p, x, S_evil_approx, label = "evil entropy approx", lw=2)
plot!(p, x, S_evil, label = "entropy", lw=2)
plot!(p, x, S_evil_approx, label="evil entropy", lw=2)
savefig(p, "plot.png")
display(p)

