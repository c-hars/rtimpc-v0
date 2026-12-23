function x_next = rockit01_dyn(x, u)
% x = [position x, y (m); heading (rad)]
% u = [steering angle (rad); speed (m/s); length of this time interval (s)]
    L = 1;
    f = @(x, u) [u(2)*cos(x(3)); u(2)*sin(x(3)); u(2)/L*tan(u(1))];
    x_next = rk4(f, x, u, u(3), 1);
end
