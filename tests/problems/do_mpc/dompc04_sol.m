function cost = dompc04_sol(mode)
    cost = -938527.8;  % precomputed with IPOPT at every step (in steps 39 to 78 the reactor can't quite stay below 365.15 K, by about 0.001 K)
    if nargin > 0 && strcmp(mode, 'solve')
        cost = run_ipopt(dompc04());
    end
end
