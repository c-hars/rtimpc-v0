function p = lit08()
    p.name     = 'Rao-Mease hypersensitive problem';
    p.source   = 'Rao & Mease (2000), "Eigenvector approximate dichotomic basis method for solving hyper-sensitive optimal control problems", via PSOPT (hypersensitive example)';
    p.dynamics = @lit08_dyn;
    p.Ts       = 0.1;
    p.N        = 500;
    p.Qy       = p.Ts/2;  % integral of 1/2 (x^2 + u^2)
    p.R        = p.Ts/2;
    p.u_min    = -Inf;
    p.u_max    = Inf;
    p.x0       = 1.5;
    p.x_end    = 1;
    p.x_guess  = ones(1, p.N + 1);  % PSOPT's
end
