using Plots

include(joinpath(@__DIR__, "../../functions.jl"))
 
q = 10
x = range(0.40, 1.00, length=500)
gamma = 5/3
eta = eta_cj(q, gamma=gamma)

y_hug_corr = hugoniot_corr.(x, q, gamma=gamma)
y_hug_leg = leg_hug_x.(x, q, gamma=gamma)

p = plot(x, y_hug_corr, size = (900, 600), label = "Hugoniot Corrected", lw=2, xlabel = "x", ylabel = "y", ylims = (0,30), legend = :topright)

plot!(p, x, y_hug_leg, label = "Hugoniot Legendre", lw=4)
savefig(p, "hugoniot_legendre_plot1.png")
display(p)

