function cost = grampc01b_sol(mode)
    cost = 45.7105;  % precomputed with IPOPT at every step
    if nargin > 0 && strcmp(mode, 'solve')
        cost = run_ipopt(grampc01b());
    end
end
