function cost = acados10_sol(mode)
    cost = 0.2226177918;  % precomputed with IPOPT
    if nargin > 0 && strcmp(mode, 'solve')
        cost = solve_ipopt(acados10());
    end
end
