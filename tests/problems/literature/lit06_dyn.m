function x_next = lit06_dyn(x, u)
% x = [height from the Earth's centre; speed; mass; length of the previous step], dimensionless
% u = [thrust; length of this step]
    x_next = [rk4(@ascend, x(1:3), u(1), u(2), 1); u(2)];
end

function dx = ascend(x, T)
    h_0 = 1;  m_0 = 1;  g_0 = 1;  h_c = 500;  v_c = 620;
    c   = 1/2 * sqrt(g_0 * h_0);
    D_c = 1/2 * v_c * m_0/g_0;
    h = x(1);  v = x(2);  m = x(3);
    D = D_c * v^2 * exp(-h_c * (h - h_0)/h_0);
    g = g_0 * (h_0/h)^2;
    dx = [v
          (T - D)/m - g
          -T/c];
end
