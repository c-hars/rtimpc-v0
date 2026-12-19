function dx = acados04_dyn(x, u)
% x = [x; y; speed; heading; turn rate], u = [acceleration; turn acceleration]
    dx = [x(3) * cos(x(4)); x(3) * sin(x(4)); u(1); x(5); u(2)];
end
