function cost = acados07_sol(mode)
    cost = 459.7005;  % precomputed with IPOPT
    if nargin > 0 && strcmp(mode, 'solve')
        cost = solve_ipopt(acados07());
    end
end
