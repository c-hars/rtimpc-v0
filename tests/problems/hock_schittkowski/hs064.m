function p = hs064()
% Badly scaled, starts far from the solution
    p.name  = 'HS64';
    p.f     = @(x) 5*x(1) + 50000/x(1) + 20*x(2) + 72000/x(2) + 10*x(3) + 144000/x(3);
    p.g     = @(x) 4/x(1) + 32/x(2) + 120/x(3);
    p.g_min = -Inf;
    p.g_max = 1;
    p.x_min = 1e-5*ones(3, 1);
    p.x_max = Inf(3, 1);
    p.start = [1; 1; 1];
    p.f_best = 6299.84243;  % Schittkowski (2008)
end
