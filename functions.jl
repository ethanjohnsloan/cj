# The Rayleigh Line
function rayleigh(x, eta)
    return 1 - eta^2 *(x - 1)
end

# The Hugoniot Curve
function hugoniot(x, q; gamma=5/3)
    GR = (gamma + 1)/(gamma - 1)
    N = 2*q + GR -x
    D = GR*x - 1
    return N/D
end

# The Sound Speed Curve
function soundspeed(x; gamma=5/3)
    D = x*(1 + gamma) - gamma
    return x/D
end

# Entropy of Ideal Gas
function entropy(x,q; gamma=5/3)
    K = 1/(gamma - 1)
    t = x*hugoniot(x,q, gamma=gamma)
    return K*log(t) + log(x)
end

# Work/Integral of Rayleigh Line
function work(x, eta)
    return -(x - 1) + ((eta^2)/2)*(x - 1)^2
end

# Eta of CJ Solution
function eta_cj(q; gamma=5/3)
    b = q*(gamma^2 -1)
    return sqrt(gamma + b + sqrt(b*(b + 2*gamma)))
end

# Left-Hand Side of Bernoulli Equation
function bernoulli_lhs(x, q; gamma=5/3)
    K = gamma/(gamma - 1)
    t = x*hugoniot(x,q, gamma=gamma)
    return K*(t-1)-q
end

# Right-Hand Side of Bernoulli Equation
function bernoulli_rhs(x, eta)
    return -(x-1) + ((eta^2)/2)*(x - 1)^2
end

# Derivative of the Hugoniot
function dhugoniot(x, q; gamma=gamma)
    GR = (gamma + 1)/(gamma - 1)
    N = (1-GR*x) - GR*(2*q + GR - x)
    D = (GR*x - 1)^2
    return N/D
end

# "Corrected" Hugoniot (Scorah)
function hugoniot_corr(x, q; gamma=5/3)
    corr = 0.5*(dhugoniot(x,q, gamma=gamma)*(x - 1) - (hugoniot(x,q, gamma=gamma) - 1))
    return hugoniot(x,q, gamma=gamma) - corr
end






