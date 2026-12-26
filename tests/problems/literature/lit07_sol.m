function cost = lit07_sol(mode)
    cost = 0.005158814174;  % precomputed with IPOPT
    if nargin > 0 && strcmp(mode, 'solve')
        cost = solve_ipopt(lit07());
    end
end
