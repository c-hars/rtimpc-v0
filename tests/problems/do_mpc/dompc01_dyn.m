function dx = dompc01_dyn(x, u)
% x = [biomass; substrate; product; volume], u = feed
    mu_m = 0.02;  K_m = 0.05;  K_i = 5;  v_par = 0.004;  Y_p = 1.2;  Y_x = 0.5;  S_in = 200;
    X = x(1);  S = x(2);  P = x(3);  V = x(4);
    growth = mu_m * S / (K_m + S + S^2/K_i) * X;
    dx = [growth - u/V * X
          -growth/Y_x - v_par*X/Y_p + u/V * (S_in - S)
          v_par*X - u/V * P
          u];
end
