function cost = acados08_sol(mode)
    cost = 2.76437;  % precomputed with IPOPT
    if nargin > 0 && strcmp(mode, 'solve')
        cost = solve_ipopt(acados08());
    end
end
