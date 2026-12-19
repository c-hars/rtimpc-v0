function cost = acados04_sol(mode)
    cost = 599.7063;  % precomputed with IPOPT
    if nargin > 0 && strcmp(mode, 'solve')
        cost = solve_ipopt(acados04());
    end
end
