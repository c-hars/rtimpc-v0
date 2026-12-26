function x_next = lit11_dyn(x, u, scale)
% x = [altitude; speed; flight path angle; mass; length of the previous step (s)], divided by scale (ft, ft/s, rad, slug)
% u = [angle of attack (rad); length of this step (s)]
    if ~isnumeric(x) || ~isnumeric(u)
        x_next = casadi_step(x, u, scale);
        return
    end
    x_next = [rk4(@(x, alpha) climb(x .* scale(1:4), alpha) ./ scale(1:4), x(1:4), u(1), u(2), 2); u(2)];
end

function x_next = casadi_step(x, u, scale)
    persistent F
    if isempty(F)
        xs = casadi.SX.sym('x', 5);
        us = casadi.SX.sym('u', 2);
        F = casadi.Function('F', {xs, us}, {[rk4(@(x, alpha) climb(x .* scale(1:4), alpha) ./ scale(1:4), xs(1:4), us(1), us(2), 2); us(2)]});
    end
    x_next = F(x, u);
end

function dx = climb(x, alpha)
    S = 530;  g_0 = 32.174;  Isp = 1600;
    t = tables();
    h = x(1);  v = x(2);  gamma = x(3);  m = x(4);
    rho = spline_value(t.rho, h);
    mach = v / spline_value(t.c, h);
    C_La = spline_value(t.C_La, mach);
    C_D = spline_value(t.C_D0, mach) + spline_value(t.eta, mach) * C_La * alpha^2;
    T = thrust(t, mach, h);
    q = 1/2 * rho * v^2;
    D = q * S * C_D;
    L = q * S * C_La * alpha;
    dx = [v * sin(gamma)
          (T*cos(alpha) - D)/m - g_0*sin(gamma)
          (T*sin(alpha) + L - m*g_0*cos(gamma)) / (m*v)
          -T / (g_0*Isp)];
end

function t = tables()
% YAPSS's fits: not-a-knot cubic splines (SciPy's CubicSpline, MATLAB's spline), and a cubic radial basis function for the thrust
    persistent saved
    if isempty(saved)
        atmosphere = [0 2.377e-3 1116.5; 5 2.048e-3 1097.1; 10 1.756e-3 1077.4; 15 1.496e-3 1057.4; 20 1.267e-3 1036.9
                      25 1.066e-3 1016.1; 30 8.907e-4 994.8; 35 7.382e-4 973.1; 40 5.873e-4 968.1; 45 4.623e-4 968.1
                      50 3.639e-4 968.1; 55 2.865e-4 968.1; 60 2.256e-4 968.1; 65 1.777e-4 968.1; 70 1.392e-4 970.9
                      75 1.091e-4 974.3; 80 8.571e-5 977.6; 85 6.743e-5 981.0; 90 5.315e-5 984.3];  % U.S. 1976 Standard Atmosphere (ft, slug/ft^3, ft/s)
        saved.rho = spline(1000*atmosphere(:, 1), atmosphere(:, 2));
        saved.c = spline(1000*atmosphere(:, 1), atmosphere(:, 3));
        e = 1e-5;
        saved.C_La = spline([0 0.4 0.8 0.84-e 0.84 0.9 1.0 1.2 1.4 1.6 1.8], [3.44 3.44 3.44 3.44 3.44 3.58 4.44 3.44 3.01 2.86 2.44]);
        saved.C_D0 = spline([0 0.4 0.8 0.86-e 0.86 0.9 1.0 1.2 1.4 1.6 1.8], [0.013 0.013 0.013 0.013 0.013 0.014 0.031 0.041 0.039 0.036 0.035]);
        saved.eta = spline([0 0.4 0.8-e 0.8 0.9 1.0 1.0+e 1.2-e 1.2 1.4 1.6 1.6+e 1.8-e 1.8], ...
                           [0.54 0.54 0.54 0.54 0.74 0.79 0.79-e/10 0.78+e/10 0.78 0.89 0.93 0.93 0.93 0.93]);
        mach = (0:0.2:1.8)';
        h = [0 5 10 15 20 25 30 40 50 70];
        T = [24.2    0    0    0    0    0    0    0    0    0  % thousands of lb, 0 = no data
             28.0 24.6 21.1 18.1 15.2 12.8 10.7    0    0    0
             28.3 25.2 21.9 18.7 15.9 13.4 11.2  7.3  4.4    0
             30.8 27.2 23.8 20.5 17.3 14.7 12.3  8.1  4.9    0
             34.5 30.3 26.6 23.2 19.8 16.8 14.1  9.4  5.6  1.1
             37.9 34.3 30.4 26.8 23.3 19.8 16.8 11.2  6.8  1.4
             36.1 38.0 34.9 31.3 27.3 23.6 20.1 13.4  8.3  1.7
                0 36.6 38.5 36.1 31.6 28.1 24.2 16.2 10.0  2.2
                0    0    0 38.7 35.7 32.0 28.1 19.3 11.9  2.9
                0    0    0    0    0 34.6 31.1 21.7 13.3  3.1];
        [i, j] = find(T');  % in YAPSS's order
        P = [mach(j)/1.8, h(i)'/70];
        values = 1000 * T(sub2ind(size(T), j, i));
        n = size(P, 1);
        r = sqrt((P(:, 1) - P(:, 1)').^2 + (P(:, 2) - P(:, 2)').^2);
        Q = [ones(n, 1), P];
        w = [r.^3, Q; Q', zeros(3)] \ [values; zeros(3, 1)];
        saved.P = P;
        saved.w_rbf = w(1:n);
        saved.w_poly = w(n+1:end);
    end
    t = saved;
end

function T = thrust(t, mach, h)
    a = mach/1.8;  b = h/70000;
    T = t.w_rbf' * ((a - t.P(:, 1)).^2 + (b - t.P(:, 2)).^2).^(3/2) + t.w_poly' * [1; a; b];
end

function y = spline_value(pp, x)
% ppval, written out for CasADi's symbols
    if isnumeric(x), y = ppval(pp, x); return, end
    b = pp.breaks;  c = pp.coefs;  n = size(c, 1);
    piece = @(i) ((c(i, 1)*(x - b(i)) + c(i, 2))*(x - b(i)) + c(i, 3))*(x - b(i)) + c(i, 4);
    y = piece(n);
    for i = n-1:-1:1
        y = if_else(x < b(i+1), piece(i), y);
    end
end
