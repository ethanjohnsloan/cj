using Plots
using NaNMath

include(joinpath(@__DIR__, "../../functions.jl"))
 
q = 10
x = range(0.40, 1.00, length=500)
gamma = 5/3
eta = eta_cj(q, gamma=gamma)

y_hug = hugoniot.(x, q, gamma=gamma)
y_evil_hug = hugoniot_corr.(x, q, gamma=gamma)

t = y_hug .* x
t_evil = y_evil_hug .* x

S = entropy.(x, t, q, gamma=gamma)
S_evil = entropy.(x, t_evil, q, gamma=gamma)

p = plot(x, S, size = (900, 600), label = "entropy", lw=2, xlabel = "x", ylabel = "y", title = "A Tale of Two Entropies", ylims = (0,4), legend = :topright)

plot!(p, x, S_evil, label = "evil entropy", lw=2)
savefig(p, "plot_exact.png")
display(p)

