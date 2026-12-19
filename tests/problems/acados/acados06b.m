function p = acados06b()
    p = acados06a();
    p.name   = 'Crazyflie drone flying sideways';
    p.source = 'acados06a with a different target, to reach the tilt limit';
    p.y_ref  = [0; 0; 0; 3; 0; 0; zeros(6, 1)];  % 3 m to the side
end
