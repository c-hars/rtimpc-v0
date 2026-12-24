function cost = mpctools02_sol(mode)
    cost = 1.353915;  % precomputed with IPOPT
    if nargin > 0 && strcmp(mode, 'solve')
        cost = solve_ipopt(mpctools02());
    end
end
