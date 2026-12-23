function x = rk4(f, x, u, Ts, substeps)
% One step of length Ts with u held
    h = Ts / substeps;
    for i = 1:substeps
        k1 = f(x, u);
        k2 = f(x + h/2 * k1, u);
        k3 = f(x + h/2 * k2, u);
        k4 = f(x + h * k3, u);
        x = x + h/6 * (k1 + 2*k2 + 2*k3 + k4);
    end
end
