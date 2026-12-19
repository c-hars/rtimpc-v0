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
    p.y_ref    = [0.1914659703; 0; -0.5165376698  % hanging at rest
                  0.3960000000; 0; -0.7004685809
                  0.6005340297; 0; -0.5165376698
                  0.792; 0; 0
                  zeros(9, 1)];
    p.x0       = [-0.1612038227; 0.3742983135; -0.1529268418  % from rest, after 1 s of u = [-1; 1; 1]
                  -0.2217625830; 0.6247369662; -0.0685405675
                  -0.2076764615; 0.8197364892;  0.3058981244
                  -0.208; 1; 1
                  -0.6925388344; 0.7486856566;  0.6445617731
                  -0.7428439497; 0.7220373878;  0.6972323433
                  -1.0221112297; 1.0130704881;  1.0531075737];
    p.x_guess  = repmat(p.y_ref, 1, p.N + 1);
    p.options.Integrator = 'irk';
    p.options.IRKStages = 2;
    p.options.IntegratorSubsteps = 2;
end
