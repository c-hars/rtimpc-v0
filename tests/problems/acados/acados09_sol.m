function cost = acados09_sol(mode)
    cost = 0.67635997;  % precomputed with IPOPT at every step
    if nargin > 0 && strcmp(mode, 'solve')
        cost = run_ipopt(acados09());
    end
end
