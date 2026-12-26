function dx = lit09_dyn(x, u)
% x = [radius; polar angle; radial and tangential speed; mass], dimensionless
% u = thrust direction, from the tangential
    T = 0.1405;  m_dot = 0.0749;  mu = 1;
    r = x(1);  v_r = x(3);  v_t = x(4);  m = x(5);
    dx = [v_r
          v_t / r
          v_t^2 / r - mu / r^2 + T / m * sin(u)
          -v_r * v_t / r + T / m * cos(u)
          -m_dot];
end
