function cost = lit10_sol(mode)
    cost = -0.502213955;  % precomputed with IPOPT
    if nargin > 0 && strcmp(mode, 'solve')
        cost = solve_ipopt(lit10());
    end
end
