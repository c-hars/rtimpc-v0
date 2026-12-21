function dx = grampc02_dyn(x, u)
% x = [two angles; their rates; their integrals], u = the two rotors
    dx = [x(3)
          x(4) + 0.01*u(1) - 0.01*u(2)
          0.19*u(1) + 0.19*u(2)
          1.32*u(1) - 1.32*u(2)
          x(1)
          x(2)];
end
