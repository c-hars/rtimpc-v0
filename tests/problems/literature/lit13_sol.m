function cost = lit13_sol(mode)
    cost = 0.5545770239;  % precomputed with IPOPT (exact solution in cts time is 0.5545709)
    if nargin > 0 && strcmp(mode, 'solve')
        cost = solve_ipopt(lit13());
    end
end
