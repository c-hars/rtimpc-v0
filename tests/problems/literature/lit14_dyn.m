function dx = lit14_dyn(x, u)
% x = [amounts of the first and second species], u = mixing ratio of the two catalysts
    dx = [u * (10*x(2) - x(1))
          u * (x(1) - 10*x(2)) - (1 - u) * x(2)];
end
