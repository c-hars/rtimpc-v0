function dx = lit02_dyn(x, u)
% x = [altitude (100,000 ft); longitude; latitude; speed (10,000 ft/s); flight path angle; heading]
% u = [angle of attack; bank angle]
    m = 203000/32.174;  S = 2690;  R = 20902900;  mu = 0.14076539e17;
    h = 1e5*x(1);  lat = x(3);  v = 1e4*x(4);  gam = x(5);  psi = x(6);
    alpha = u(1)*180/pi;  bank = u(2);
    r = R + h;
    g = mu / r^2;
    q = 0.5 * 0.002378*exp(-h/23800) * v^2;  % dynamic pressure
    L = q*S * (-0.20704 + 0.029244*alpha);
    D = q*S * (0.07854 - 0.61592e-2*alpha + 0.621408e-3*alpha^2);
    dx = [v*sin(gam) / 1e5
          v/r * cos(gam)*sin(psi)/cos(lat)
          v/r * cos(gam)*cos(psi)
          (-D/m - g*sin(gam)) / 1e4
          L/(m*v) * cos(bank) + cos(gam)*(v/r - g/v)
          L*sin(bank)/(m*v*cos(gam)) + v/(r*cos(lat)) * cos(gam)*sin(psi)*sin(lat)];
end
