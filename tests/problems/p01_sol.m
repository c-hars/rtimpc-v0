function cost = p01_sol(mode)
    cost = 1893.437;  % precomputed with IPOPT
    if nargin > 0 && strcmp(mode, 'solve')
        cost = solve_ipopt(p01());
    end
end
