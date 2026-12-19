function dx = grampc01_dyn(x, u)
% x = [x; vx; y; vy; z; vz; roll; pitch; yaw], u = [thrust acceleration; body rates]
    g = 9.81;
    sr = sin(x(7));  cr = cos(x(7));
    sp = sin(x(8));  cp = cos(x(8));  tp = tan(x(8));
    sy = sin(x(9));  cy = cos(x(9));
    dx = [x(2)
          u(1) * (cr*cy*sp + sy*sr)
          x(4)
          u(1) * (cr*sy*sp - cy*sr)
          x(6)
          u(1) * cr*cp - g
          (u(2)*cr + u(3)*sr) / cp
          u(3)*cr - u(2)*sr
          (u(2)*cr + u(3)*sr) * tp + u(4)];
end
