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
function entropy(x,t,q; gamma=5/3)
    K = 1/(gamma - 1)
    return K*NaNMath.log(t) + NaNMath.log(x)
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

#Right-Hand Side of Bernoulli (Scorah Mistake)
function bernoulli_rhs_scorah(x,q; gamma=5/3)
   eta_scorah = (hugoniot(x,q, gamma=gamma) - 1)/(1 - x)
   return -(x-1) + ((eta_scorah^2)/2)*(x - 1)^2
end

# Derivative of the Hugoniot
function dhugoniot(x, q; gamma=5/3)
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

function x_cj(q; gamma=5/3)
    N = gamma*(1 + eta_cj(q, gamma=gamma)^2)
    D = (eta_cj(q, gamma=gamma)^2)*(1 + gamma)
    return N/D
end

function y_cj(q; gamma=5/3)
    N = 1 + eta_cj(q, gamma=gamma)^2
    D = 1 + gamma
    return N/D
end

function evil_rayleigh(x, q; gamma=5/3, h = 10^(-8))
    xcj = x_cj(q, gamma=gamma)
    ycj = y_cj(q, gamma=gamma)
    evil_eta = (hugoniot_corr(xcj + h, q, gamma=gamma) - hugoniot_corr(xcj - h, q, gamma=gamma))/(2*h)
    b = ycj - evil_eta*xcj
    return evil_eta*x + b
end

function leg_hug_x(x, q; gamma=5/3)
    return dhugoniot(x, q, gamma=gamma)*x - hugoniot(x, q, gamma=gamma)
end

function leg_ent_rl_x(x, eta; gamma=5/3)
    K = 1/(gamma - 1)
    N = -x*(eta^2)+ rayleigh(x, eta)
    D = x*rayleigh(x, eta)
    return K*(N/D) + (1/x)
end
