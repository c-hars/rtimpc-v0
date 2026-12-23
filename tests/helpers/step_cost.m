function cost = step_cost(p, k, x, u, u_prev)
    dy = p.C * x - p.y_ref(:, min(k, end));
    du = u - p.u_ref;
    u_change = u - u_prev;
    cost = (dy' * p.Qy * dy) + (du' * p.R * du) + (p.r' * u) + (u_change' * p.R_rate * u_change);
    if ~isempty(p.stage_cost), cost = cost + p.stage_cost(x, u); end
end
