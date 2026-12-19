function cost = acados06b_sol(mode)
    cost = 716.7004;  % precomputed with IPOPT
    if nargin > 0 && strcmp(mode, 'solve')
        cost = solve_ipopt(acados06b());
    end
end
