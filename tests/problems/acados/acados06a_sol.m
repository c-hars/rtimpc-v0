function cost = acados06a_sol(mode)
    cost = 18.03303;  % precomputed with IPOPT
    if nargin > 0 && strcmp(mode, 'solve')
        cost = solve_ipopt(acados06a());
    end
end
