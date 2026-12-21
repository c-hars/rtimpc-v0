function cost = lit03_sol(mode)
    cost = lit03_cost_to_go([3; -2]);  % exact, as Ts goes to 0
    if nargin > 0 && strcmp(mode, 'solve')
        cost = solve_ipopt(lit03());
    end
end
