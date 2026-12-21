function cost = grampc02_sol(mode)
    cost = 213.4077;  % precomputed with IPOPT
    if nargin > 0 && strcmp(mode, 'solve')
        cost = solve_ipopt(grampc02());
    end
end
