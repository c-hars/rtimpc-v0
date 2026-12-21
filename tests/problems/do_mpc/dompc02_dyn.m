function dx = dompc02_dyn(x, u)
% x = [cart position; angles of rods 1 and 2 (0 = upright); their rates], u = force on the cart
    m0 = 0.6;  m1 = 0.2;  m2 = 0.2;  L1 = 0.5;  L2 = 0.5;  g = 9.80665;
    l1 = L1/2;  l2 = L2/2;  J1 = m1*l1^2/3;  J2 = m2*l2^2/3;
    h1 = m0 + m1 + m2;
    h2 = m1*l1 + m2*L1;
    h3 = m2*l2;
    h4 = m1*l1^2 + m2*L1^2 + J1;
    h5 = m2*l2*L1;
    h6 = m2*l2^2 + J2;
    h7 = (m1*l1 + m2*L1) * g;
    h8 = m2*l2*g;
    th1 = x(2);  th2 = x(3);  w1 = x(5);  w2 = x(6);
    M = [h1,          h2*cos(th1),     h3*cos(th2)
         h2*cos(th1), h4,              h5*cos(th1-th2)
         h3*cos(th2), h5*cos(th1-th2), h6];
    f = [h2*w1^2*sin(th1) + h3*w2^2*sin(th2) + u
         h7*sin(th1) - h5*w2^2*sin(th1-th2)
         h5*w1^2*sin(th1-th2) + h8*sin(th2)];
    dx = [x(4); x(5); x(6); M \ f];
end
