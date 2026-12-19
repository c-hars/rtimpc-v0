function p = acados02()
    p.name     = 'Chemical reactor (CSTR) start-up';
    p.source   = 'problem taken from acados (examples/acados_python/cstr)';
    p.dynamics = @acados02_dyn;
    p.Ts       = 0.25;  % minutes
    p.N        = 16;
    p.y_ref    = [0.878; 324.5; 0.659];  % operating point
    p.u_ref    = [300; 0.1];
    p.Qy       = p.Ts * diag(1 ./ p.y_ref.^2);
    p.Qyf      = diag(1 ./ p.y_ref.^2);
    p.R        = p.Ts * diag(1 ./ p.u_ref.^2);
    p.u_min    = [0.95; 0.85] .* p.u_ref;
    p.u_max    = [1.05; 1.15] .* p.u_ref;
    p.x0       = [0.05; 0.75; 0.5] .* p.y_ref;  % cold, nearly empty of reactant
    p.x_guess  = p.x0 + (p.y_ref - p.x0) * linspace(0, 1, p.N + 1);  % straight line to the operating point
end
