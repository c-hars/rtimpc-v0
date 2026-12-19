function [dx, accel] = acados08_dyn(x, u)
% x = [distance along the track; offset from its centre; angle to it; speed; throttle; steering], u = rates of the last two
    m = 0.043;  C1 = 0.5;  C2 = 15.5;  Cm1 = 0.28;  Cm2 = 0.05;  Cr0 = 0.011;  Cr2 = 0.006;
    n = x(2);  alpha = x(3);  v = x(4);  throttle = x(5);  steer = x(6);
    k = curvature(x(1));
    F = (Cm1 - Cm2*v) * throttle - Cr2*v^2 - Cr0*tanh(5*v);
    ds = v * cos(alpha + C1*steer) / (1 - k*n);
    dx = [ds
          v * sin(alpha + C1*steer)
          v * C2 * steer - k * ds
          F/m * cos(C1*steer)
          u];
    accel = [F/m; C2*v^2*steer + F/m * sin(C1*steer)];  % forwards, sideways
end

function k = curvature(s)
% Cubic spline through acados's track points
    persistent points
    if isempty(points), points = track(); end
    if isnumeric(s)
        k = ppval(points.spline, s);
    else
        curve = casadi.interpolant('curvature', 'bspline', {points.s}, points.k);
        k = curve(s);
    end
end

function points = track()
    bend = 32 * 0.5 * sin(pi/64);  % half circle of radius 0.25 m, in 32 straight steps
    pieces = [1,      16,  0   % [length, steps, curvature]
              bend,   32, -4
              bend,   32,  4
              bend,   32, -4
              0.5,    8,   0
              bend/2, 16, -4
              0.5,    8,   0
              bend,   32,  4
              0.5,    8,   0
              bend,   32, -4
              1,      16,  0
              bend/2, 16, -4
              0.5,    7,   0];
    s = cumsum([0; repelem(pieces(:, 1) ./ pieces(:, 2), pieces(:, 2))]);
    k = repelem(pieces(:, 3), pieces(:, 2));
    points.s = [s(1:end-1) - s(end); s]';  % the lap before too, as the car starts behind the line
    points.k = [k; k; 0]';
    points.spline = spline(points.s, points.k);
end
