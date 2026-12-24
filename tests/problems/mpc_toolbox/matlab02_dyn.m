function dx = matlab02_dyn(x, u)
% x = [x; y; trailer heading; truck angle relative to the trailer], position of the trailer's rear axle
% u = [steering angle; truck speed]
    M = 1;  L1 = 6;  L2 = 10;
    theta = x(3);  beta = x(4);
    alpha = u(1);  v = u(2);
    dx = [v*cos(beta)*(1 + M/L1*tan(beta)*tan(alpha))*cos(theta)
          v*cos(beta)*(1 + M/L1*tan(beta)*tan(alpha))*sin(theta)
          v*(sin(beta)/L2 - M/L1/L2*cos(beta)*tan(alpha))
          v*(tan(alpha)/L1 - sin(beta)/L2 + M/L1/L2*cos(beta)*tan(alpha))];
end
