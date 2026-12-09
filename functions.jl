function rayleigh(x, eta)
    return 1 - eta^2 *(x - 1)
end

function hugoniot(x, q; gamma=5/3)
    GR = (gamma + 1)/(gamma - 1)
    N = 2*q + GR -x
    D = GR*x - 1
    return N/D
end

function soundspeed(x; gamma=5/3)
    D = x*(1 + gamma) - gamma
    return x/D
end

function entropy(x,q; gamma=5/3)
    K = 1/(gamma - 1)
    t = x*hugoniot(x,q, gamma=gamma)
    return K*log(t) + log(x)
end

function work(x, eta)
    return -(x - 1) + ((eta^2)/2)*(x - 1)^2
end
