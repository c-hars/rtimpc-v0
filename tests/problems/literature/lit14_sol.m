function cost = lit14_sol(mode)
    cost = -0.04805561547;  % precomputed with IPOPT
    if nargin > 0 && strcmp(mode, 'solve')
        cost = solve_ipopt(lit14());
    end
end
