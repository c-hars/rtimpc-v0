function dx = acados02_dyn(x, u)
% x = [concentration; temperature; level], u = [coolant temperature; outlet flow]
    F0 = 0.1;  T0 = 350;  c0 = 1;  r = 0.219;  k0 = 7.2e10;  EbR = 8750;
    U = 54.94;  rho = 1000;  Cp = 0.239;  dH = -5e4;
    area = pi * r^2;  volume = area * (x(3) + 1e-5);
    rate = k0 * exp(-EbR / x(2)) * x(1);
    dx = [F0 * (c0 - x(1)) / volume - rate
          F0 * (T0 - x(2)) / volume - dH / (rho*Cp) * rate + 2*U / (r*rho*Cp) * (u(1) - x(2))
          (F0 - u(2)) / area];
end
