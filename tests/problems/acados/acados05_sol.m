function cost = acados05_sol(mode)
    cost = 0.07426729;  % precomputed with IPOPT
    if nargin > 0 && strcmp(mode, 'solve')
        cost = solve_ipopt(acados05());
    end
end
