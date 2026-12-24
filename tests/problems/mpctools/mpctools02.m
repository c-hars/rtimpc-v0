function p = mpctools02()
    p.name     = 'CSTR start-up with input rate limits';
    p.source   = 'problem taken from MPCTools (cstr_startup.py), first step only';
    p.dynamics = @mpctools02_dyn;
    p.Ts       = 0.25;  % minutes
    p.N        = 15;
    p.y_ref    = [0.877821462059172; 324.497363649589; 0.659];  % operating point
    p.u_ref    = [300; 0.1];
    p.Qy       = 0.5 * diag(1 ./ p.y_ref.^2);
    p.Qyf      = [ 1.27231289582823,   -0.0025278184032032,  -0.0391223036549168  % LQR cost-to-go, from MPCTools
                  -0.0025278184032032,  2.6319930600564e-05,  3.9987056122865e-06
                  -0.0391223036549168,  3.9987056122865e-06,  9.75479746020563];
    p.R        = 2 * diag(1 ./ p.u_ref.^2);
    p.u_min    = [0.95; 0.85] .* p.u_ref;
    p.u_max    = [1.05; 1.15] .* p.u_ref;
    p.u_prev   = p.u_ref;
    p.rate_max = [0.01; 0.03] .* p.u_ref;  % change per step
    p.rate_min = -p.rate_max;
    p.x0       = [0.05; 0.75; 0.5] .* p.y_ref;  % cold, nearly empty of reactant
    p.x_guess  = [p.x0, repmat(p.y_ref, 1, p.N)];
end
