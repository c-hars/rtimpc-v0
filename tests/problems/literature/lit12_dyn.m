function x_next = lit12_dyn(x, u)
% x = [position (up, east, north); velocity (m, m/s); mass (kg); length of the previous step (s)]
% u = [net thrust (N); length of this step (s)]
    x_next = [rk4(@descend, x(1:7), u(1:3), u(4), 1); u(4)];
end

function dx = descend(x, T)
    g = [-3.7114; 0; 0];
    alpha = lit12_thrusters();
    dx = [x(4:6)
          T / x(7) + g
          -alpha * sqrt(T' * T)];
end
