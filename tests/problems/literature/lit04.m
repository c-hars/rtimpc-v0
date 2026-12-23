function p = lit04()
    p.name     = 'Bryson-Denham';
    p.source   = 'Bryson & Ho (1975), "Applied Optimal Control"';
    p.N        = 30;
    p.Ts       = 1 / p.N;
    p.dynamics = @(x, u) lit04_dyn(x, u, p.Ts);
    p.is_continuous_time = false;
    p.R        = p.Ts/6 * [1, 1/2; 1/2, 1];  % integral of 1/2 a^2
    p.u_min    = [-Inf; -Inf];
    p.u_max    = [Inf; Inf];
    p.x_max    = [1/9; Inf];
    p.x0       = [0; 1];
    p.x_end    = [0; -1];
    p.x_guess  = [linspace(0, 0, p.N + 1); linspace(1, -1, p.N + 1)];
end
