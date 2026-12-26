function x_next = lit10_dyn(x, u, Ts)
% x = [distance; altitude (1000 ft); speed (1000 ft/s); flight path angle; angle of attack (rad); time (s); lowest altitude so far (1000 ft)]
% u = [rate of the angle of attack (rad/s); lowest altitude (1000 ft)]
    x_next = [rk4(@fly, x(1:6), u(1), Ts, 2); u(2)];
end

function dx = fly(z, u)
    a_0 = 0.4456e5;  a_1 = -0.2398e2;  a_2 = 0.1442e-1;  beta_0 = 0.3825;  beta_rate = 0.2;
    b_0 = 0.1552;  b_1 = 0.12369;  b_2 = 2.4203;  c_0 = 0.7125;  c_1 = 6.0877;  c_2 = -9.0277;  alpha_star = 12*pi/180;
    rho = 0.2203e-2;  S = 0.1560e4;  g = 3.2172e1;  m = 150000 / g;  delta = 2*pi/180;
    x = 1000*z(1);  h = 1000*z(2);  V = 1000*z(3);  gamma = z(4);  alpha = z(5);  t = z(6);
    T = pick(t <= (1 - beta_0)/beta_rate, beta_0 + beta_rate*t, 1) * (a_0 + a_1*V + a_2*V^2);
    D = 1/2 * (b_0 + b_1*alpha + b_2*alpha^2) * rho*S*V^2;
    C_L = c_0 + c_1*alpha + pick(alpha <= alpha_star, 0, c_2*(alpha - alpha_star)^2);
    L = 1/2 * C_L * rho*S*V^2;
    [A, dA, B, dB] = wind(x);
    x_dot = V*cos(gamma) + A;
    h_dot = V*sin(gamma) + h/1000 * B;
    wx_dot = dA * x_dot;
    wh_dot = h/1000 * dB * x_dot + B/1000 * h_dot;
    V_dot = (T*cos(alpha + delta) - D)/m - g*sin(gamma) - (wx_dot*cos(gamma) + wh_dot*sin(gamma));
    gamma_dot = (T*sin(alpha + delta) + L)/(m*V) - g/V*cos(gamma) + (wx_dot*sin(gamma) - wh_dot*cos(gamma))/V;
    dx = [x_dot/1000; h_dot/1000; V_dot/1000; gamma_dot; u; 1];
end

function [A, dA, B, dB] = wind(x)
% Horizontal wind A(x) and downdraft B(x) at 1000 ft (ft/s), and their slopes
    a = 6e-8;  b = -4e-11;  c = -log(25/30.6)*1e-12;  d = -8.02881e-8;  e = 6.28083e-11;
    y = 4600 - x;
    A  = pick(x <= 500, -50 + a*x^3 + b*x^4, pick(x <= 4100, (x - 2300)/40, pick(x <= 4600, 50 - a*y^3 - b*y^4, 50)));
    dA = pick(x <= 500, 3*a*x^2 + 4*b*x^3, pick(x <= 4100, 1/40, pick(x <= 4600, 3*a*y^2 + 4*b*y^3, 0)));
    B  = pick(x <= 500, d*x^3 + e*x^4, pick(x <= 4100, -51*exp(-c*(x - 2300)^4), pick(x <= 4600, d*y^3 + e*y^4, 0)));  % Betts prints -e*y^4, which breaks continuity at 4100
    dB = pick(x <= 500, 3*d*x^2 + 4*e*x^3, pick(x <= 4100, 204*c*(x - 2300)^3*exp(-c*(x - 2300)^4), pick(x <= 4600, -3*d*y^2 - 4*e*y^3, 0)));
end

function y = pick(condition, a, b)
% a where condition holds, otherwise b (for numbers, and for CasADi's symbols)
    if islogical(condition)
        if condition, y = a; else, y = b; end
    else
        y = if_else(condition, a, b);
    end
end
