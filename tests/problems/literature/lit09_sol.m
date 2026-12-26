function cost = lit09_sol(mode)
    cost = -1.525253386;  % precomputed with IPOPT
    if nargin > 0 && strcmp(mode, 'solve')
        cost = solve_ipopt(lit09());
    end
end
