function cost = acados02_sol(mode)
    cost = 0.4148336;  % precomputed with IPOPT
    if nargin > 0 && strcmp(mode, 'solve')
        cost = solve_ipopt(acados02());
    end
end
