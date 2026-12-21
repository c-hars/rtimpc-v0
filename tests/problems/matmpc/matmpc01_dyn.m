function dx = matmpc01_dyn(x, u)
% x = [tether angle; its rate; tilt; its rate; thrust; torque], u = [thrust rate; torque rate; slack 1; slack 2]
    g = 9.81;  l = 1;  m = 1;  J = 0.15;
    dx = [x(2)
          -g/l * cos(x(1)) + cos(x(1) + x(3)) * x(5) / (m*l)
          x(4)
          x(6) / J
          u(1)
          u(2)];
end
