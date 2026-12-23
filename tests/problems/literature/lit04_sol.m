function cost = lit04_sol(mode)
    cost = 4;  % exact: 4/9 / (position limit)
    if nargin > 0 && strcmp(mode, 'solve')
        cost = solve_ipopt(lit04());
    end
end
