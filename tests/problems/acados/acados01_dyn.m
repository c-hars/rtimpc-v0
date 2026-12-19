function dx = acados01_dyn(x, u)
% x = [position; angle (0 = upright); velocity; angular velocity], u = force on the cart
    M = 1;  m = 0.1;  l = 0.8;  g = 9.81;
    s = sin(x(2));  c = cos(x(2));  w = x(4);
    den = M + m - m*c^2;
    dx = [x(3)
          w
          (-l*m*s*w^2 + g*m*c*s + u) / den
          (-l*m*c*s*w^2 + (M + m)*g*s + u*c) / (l*den)];
end
