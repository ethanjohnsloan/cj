using Plots

include(joinpath(@__DIR__, "functions.jl"))
 
q = 10
x = range(0.4, 1.0, length=500)
gamma = 5/3
b = q*(gamma^2 - 1)
eta = sqrt(gamma + b + sqrt(b*(b + 2*gamma)))

y_rayleigh = rayleigh.(x, eta)
y_hugoniot = hugoniot.(x, q, gamma=gamma)
y_soundspeed = soundspeed.(x, gamma=gamma)
y_soundspeed = [ (xi <= gamma/(gamma + 1) || yi > 45) ? NaN : yi for (xi, yi) in zip(x, y_soundspeed) ]

p = plot(x, y_rayleigh, size = (900, 600), label = "Rayleigh Line", lw=2, xlabel = "x", ylabel = "y", title = "Hugoniot, Rayleigh Line, and Sound Speed Curve, η = $(round(eta, digits=5))", ylims = (0,30), legend = :topright)

plot!(p, x, y_hugoniot, label = "Hugoniot", lw=2)
plot!(p, x, y_soundspeed, label="Sound Speed Curve", lw=2)
savefig(p, "curves_plot.png")
display(p)
