function cost = acados01_sol(mode)
    cost = 1893.437;  % precomputed with IPOPT
    if nargin > 0 && strcmp(mode, 'solve')
        cost = solve_ipopt(acados01());
    end
end
