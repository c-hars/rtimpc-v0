function cost = dompc01_sol(mode)
    cost = -0.9422340;  % precomputed with IPOPT; running do-mpc's example yields the same
    if nargin > 0 && strcmp(mode, 'solve')
        cost = solve_ipopt(dompc01());
    end
end
