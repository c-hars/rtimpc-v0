function cost = p03_sol(mode)
    cost = 492.9674;  % precomputed with IPOPT
    if nargin > 0 && strcmp(mode, 'solve')
        cost = solve_ipopt(p03());
    end
end
