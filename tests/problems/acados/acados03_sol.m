function cost = acados03_sol(mode)
    cost = 16.38545;  % precomputed with IPOPT
    if nargin > 0 && strcmp(mode, 'solve')
        cost = solve_ipopt(acados03());
    end
end
