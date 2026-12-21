function dx = lit03_dyn(x, u)
% x = [position; speed; cost so far]
    dx = [x(2)
          -x(1)*(pi/2 + atan(5*x(1))) - 5*x(1)^2 / (2*(1 + 25*x(1)^2)) + 4*x(2) + 3*u
          x(2)^2 + u^2];
end
