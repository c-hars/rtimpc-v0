function dx = dompc03_dyn(x, u)
% x = [zenith angle; azimuth angle; heading], u = steering
    L = 400;  c = 0.028;  E_0 = 6.4642351977217514;  wind = 12.722785586307918;
    E = E_0 - c*u^2;  % lift/drag
    v = wind * E * cos(x(1));
    d_azimuth = -v / (L*sin(x(1))) * sin(x(3));
    dx = [v/L * (cos(x(3)) - tan(x(1))/E)
          d_azimuth
          v/L * u + d_azimuth*cos(x(1))];
end
