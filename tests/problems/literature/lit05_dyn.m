function x_next = lit05_dyn(x, u)
% x = [distance; altitude (m); horizontal speed; vertical speed (m/s); length of the previous step (s)]
% u = [lift coefficient; length of this step (s)]
    x_next = [rk4(@glide, x(1:4), u(1), u(2), 1); u(2)];
end

function dx = glide(x, c_L)
    u_c = 2.5;  r_c = 100;  c_0 = 0.034;  c_1 = 0.069662;  S = 14;  rho = 1.13;  m = 100;  g = 9.81;
    r = (x(1)/r_c - 2.5)^2;
    updraft = u_c * (1 - r) * exp(-r);
    w = x(4) - updraft;
    v = sqrt(x(3)^2 + w^2);
    sin_eta = w / v;
    cos_eta = x(3) / v;
    D = 1/2 * (c_0 + c_1*c_L^2) * rho*S*v^2;
    L = 1/2 * c_L * rho*S*v^2;
    dx = [x(3)
          x(4)
          1/m * (-L*sin_eta - D*cos_eta)
          1/m * (L*cos_eta - D*sin_eta) - g];
end
