function x_next = lit04_dyn(x, u, h)
% x = [position; speed]
% u = [acceleration at the start; acceleration at the end of the step], linear in between
    x_next = [x(1) + h*x(2) + h^2/6 * (2*u(1) + u(2))
              x(2) + h/2 * (u(1) + u(2))];
end
