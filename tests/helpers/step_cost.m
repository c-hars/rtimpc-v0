function cost = step_cost(p, x, u)
    dy = p.C * x - p.y_ref;
    du = u - p.u_ref;
    cost = (dy' * p.Qy * dy) + (du' * p.R * du) + (p.r' * u);
end
