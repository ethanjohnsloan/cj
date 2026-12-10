using Plots

include(joinpath(@__DIR__, "../functions.jl"))
 
q = 10
x = range(0.40, 1.00, length=500)
gamma = 5/3
eta = eta_cj(q, gamma=gamma)

y_hug = hugoniot.(x, q, gamma=gamma)
y_hug_corr = hugoniot_corr.(x, q, gamma=gamma)
y_rayleigh = rayleigh.(x, eta)
y_evil_rayleigh = evil_rayleigh.(x)

p = plot(x, y_hug, size = (900, 600), label = "Hugoniot", lw=2, xlabel = "x", ylabel = "y", title = "A Tale of Two Hugoniots", ylims = (0,30), legend = :topright)

plot!(p, x, y_hug_corr, label = "Corrected Hugoniot", lw=2)
plot!(p, x, y_rayleigh, label = "Rayleigh Line", lw=2)
plot!(p, x, y_evil_rayleigh, label="Evil Rayleigh Line", lw=2)
savefig(p, "hugoniot_plot.png")
display(p)

print("X_CJ: ", x_cj(q, gamma=gamma))
print("Y_CJ: ", y_cj(q, gamma=gamma))
print("ETA_CJ: ", eta)
print("CORR. AT CJ: ", dhugoniot_corr(x_cj(q, gamma=gamma), q, gamma=gamma))

