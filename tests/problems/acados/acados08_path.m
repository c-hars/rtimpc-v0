function h = acados08_path(x, u)
    [~, accel] = acados08_dyn(x, u);
    h = [accel; x(2); x(5); x(6)];  % acceleration forwards and sideways, offset, throttle, steering
end
