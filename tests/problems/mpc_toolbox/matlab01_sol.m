function cost = matlab01_sol(mode)
    cost = 492.9674;  % precomputed with IPOPT
    if nargin > 0 && strcmp(mode, 'solve')
        cost = solve_ipopt(matlab01());
    end
end
