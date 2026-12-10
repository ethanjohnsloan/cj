include(joinpath(@__DIR__, "../functions.jl"))
 
q = 10
x = range(0.40, 1.00, length=500)
gamma = 5/3
eta = eta_cj(q, gamma=gamma)
xcj = x_cj(q, gamma=gamma)
ycj = y_cj(q, gamma=gamma)

# compute corrected derivative numerically

h = 10^(-8)
d2h = (hugoniot_corr(xcj + h, q, gamma=gamma) - hugoniot_corr(xcj - h, q, gamma=gamma))/(2*h)

print("X_CJ: ", xcj, "...")
print("Y_CJ: ", ycj, "...")
print("ETA_CJ: ", eta, "...")
print("CORR. SLOPE AT CJ: ", d2h, "...")

