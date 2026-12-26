function p = lit07()
    p.name     = 'Container crane, minimum swing';
    p.source   = 'Teo, Goh & Wong (1991), "A Unified Computational Approach to Optimal Control Problems", via PSOPT (container crane)';
    p.dynamics = @lit07_dyn;
    p.N        = 90;
    p.Ts       = 9 / p.N;
    p.Qy       = p.Ts/2 * diag([0, 0, 1, 0, 0, 1]);  % integral of 1/2 (swing angle^2 + swing rate^2)
    p.u_min    = [-2.83374; -0.80865];
    p.u_max    = [2.83374; 0.71265];
    p.x_min    = [-Inf; -Inf; -Inf; -2.5; -1; -Inf];
    p.x_max    = -p.x_min;
    p.x0       = [0; 22; 0; 0; -1; 0];
    p.x_end    = [10; 14; 0; 2.5; 0; 0];
    p.x_guess  = p.x0 + (p.x_end - p.x0) * linspace(0, 1, p.N + 1);
end
