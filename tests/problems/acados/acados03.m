function p = acados03()
    p.name     = 'Chain of masses swinging into a wall';
    p.source   = 'problem taken from acados (examples/acados_python/chain_mass)';
    p.dynamics = @acados03_dyn;
    p.Ts       = 0.2;
    p.N        = 40;
    p.Qy       = p.Ts * diag([ones(1, 9), 4, 4, 4, ones(1, 9)]);  % more on the position of mass 4
    p.Qyf      = diag([ones(1, 9), 4, 4, 4, ones(1, 9)]);
    p.R        = p.Ts * 0.01 * eye(3);
    p.u_min    = [-1; -1; -1];
    p.u_max    = [1; 1; 1];
    p.x_min    = -Inf(21, p.N);
    p.x_min([2, 5, 8, 11], 1:end-1) = -0.05;  % wall, for the y of each mass
    p.x_constr_penalty_L1 = p.Ts * 1;
    p.x_constr_penalty_L2 = p.Ts * 500;
    p.y_ref    = [0.1914638617; 0; -0.5145549913  % hanging at rest, from acados03_start.py
                  0.3960000000; 0; -0.6976151145
                  0.6005361383; 0; -0.5145549913
                  0.792; 0; 0
                  zeros(9, 1)];
    p.x0       = [-0.1612282857; 0.3742313613; -0.1539378522  % already swinging, from acados03_start.py
                  -0.2217864289; 0.6247758787; -0.0699898524
                  -0.2076887846; 0.8197477307;  0.3048452888
                  -0.208; 1; 1
                  -0.6925752722; 0.7486510213;  0.6510880791
                  -0.7428995245; 0.7219261808;  0.7076104500
                  -1.0220752629; 1.0132392018;  1.0604067115];
    p.x_guess  = repmat(p.y_ref, 1, p.N + 1);
    p.options.Integrator = 'irk';
    p.options.IRKStages = 2;
    p.options.IntegratorSubsteps = 2;
end
