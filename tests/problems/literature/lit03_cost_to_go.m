function V = lit03_cost_to_go(x)
% Lowest cost possible from x onwards
    V = x(1)^2 * (pi/2 + atan(5*x(1))) + x(2)^2;
end
