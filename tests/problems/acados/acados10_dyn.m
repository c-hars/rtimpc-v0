function dx = acados10_dyn(x, z, u)
% x = magnetic fluxes, z = currents, u = voltages
    Rs = 0.4;  speed = 300;
    dx = [u(1) - Rs*z(1) + speed*x(2)
          u(2) - Rs*z(2) - speed*x(1)];
end
