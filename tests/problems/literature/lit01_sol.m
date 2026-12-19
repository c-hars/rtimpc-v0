function cost = lit01_sol(mode)
    cost = 1.993036;  % precomputed with IPOPT
    if nargin > 0 && strcmp(mode, 'solve')
        cost = solve_ipopt(lit01());
    end
end
