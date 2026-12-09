using Plots

include(joinpath(@__DIR__, "functions.jl"))

eta = 6.32
q = 10
x = range(0.4, 1.0, length=500)

y_rayleigh = rayleigh.(x, eta)
y_hugoniot = hugoniot.(x, q)
y_soundspeed = soundspeed.(x)

p = plot(x, y_rayleigh, label = "Rayleigh Line", lw=2, xlabel = "x", ylabel = "y", title = "Hugoniot, Rayleigh Line, and Sound Speed Curve", ylims = (0,30), legend = :topright)

plot!(p, x, y_hugoniot, label = "Hugoniot", lw=2)
plot!(p, x, y_soundspeed, label="Sound Speed Curve", lw=2)
savefig(p, "curves_plot.png")
display(p)
