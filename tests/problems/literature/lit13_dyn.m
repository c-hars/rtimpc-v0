function x_next = lit13_dyn(x, u)
% x = [position (horizontal, vertical); their rates; length of the previous step]
% u = [thrust angle; length of this step]
    x_next = [rk4(@steer, x(1:4), u(1), u(2), 1); u(2)];
end

function dx = steer(x, angle)
    a = 100;
    dx = [x(3:4); a*cos(angle); a*sin(angle)];
end
