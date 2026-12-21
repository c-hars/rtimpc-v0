function cost = matmpc01_sol(mode)
    cost = 1162.671;  % precomputed with IPOPT
    if nargin > 0 && strcmp(mode, 'solve')
        cost = solve_ipopt(matmpc01());
    end
end
