function cost = lit08_sol(mode)
    cost = 1.257135869;  % precomputed with IPOPT
    if nargin > 0 && strcmp(mode, 'solve')
        cost = solve_ipopt(lit08());
    end
end
