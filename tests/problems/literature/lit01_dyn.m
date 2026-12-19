function dx = lit01_dyn(x, u)
    mu = 0.5;
    dx = [x(2) + u * (mu + (1 - mu) * x(1))
          x(1) + u * (mu - 4 * (1 - mu) * x(2))];
end
