function cost = rockit01_sol(mode)
    cost = 0.06336183;  % precomputed with IPOPT; running rockit's example yields the same
    if nargin > 0 && strcmp(mode, 'solve')
        cost = solve_ipopt(rockit01());
    end
end
