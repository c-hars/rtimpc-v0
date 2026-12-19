function dx = acados07_dyn(x, u)
% x = [arm angle; pendulum angle (0 = upright); their rates], u = torque on the arm
    L1 = 0.1035;  l2 = 0.0955;  m2 = 0.192;  J2 = 7.653e-4;  g = 9.81;
    J1 = 5.3875e-4 + 0.75e-4 + m2*L1^2;  % arm, with the pendulum's mass at its end
    J2 = J2 + m2*l2^2;
    b1 = 40e-4;  b2 = 2*0.098*J2;        % damping
    c = m2*L1*l2;
    th = x(2) - pi;  w1 = x(3);  w2 = x(4);
    M = [J1 + J2*sin(th)^2, c*cos(th)
         c*cos(th),         J2];
    D = [b1 + 0.5*w2*J2*sin(2*th), 0.5*w1*J2*sin(2*th) - c*sin(th)*w2
         -0.5*w1*J2*sin(2*th),     b2];
    dx = [w1; w2; M \ ([u; 0] - D * [w1; w2] - [0; g*m2*l2*sin(th)])];
end
