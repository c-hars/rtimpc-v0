function cost = grampc01a_sol(mode)
    cost = 45.50476;  % precomputed with IPOPT
    if nargin > 0 && strcmp(mode, 'solve')
        cost = solve_ipopt(grampc01a());
    end
end
