function dx = matlab01_dyn(x, u)
% x = [x; y; tilt; vx; vy; tilt rate], u = [left; right] thrust
    m = 1;  I = 50;  d = 5;  g = 9.806;
    T = u(1) + u(2);
    dx = [x(4)
          x(5)
          x(6)
          -sin(x(3)) * T / m
          cos(x(3)) * T / m - g
          d * (u(2) - u(1)) / I];
end
