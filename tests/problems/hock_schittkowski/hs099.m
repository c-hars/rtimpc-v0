function p = hs099()
% Trigonometric cost and equality constraints, badly scaled
    a  = [50; 50; 75; 75; 75; 100; 100];
    dt = [25; 25; 50; 50; 50; 90; 90];
    t  = cumsum(dt);
    p.name  = 'HS99';
    p.f     = @(x) -sum(a.*dt.*cos(x))^2;
    p.g     = @(x) [sum(dt.*(a.*sin(x) - 32).*(t(7) - t + dt/2))
                    sum(dt.*(a.*sin(x) - 32))];
    p.g_min = [1e5; 1e3];
    p.g_max = [1e5; 1e3];
    p.x_min = zeros(7, 1);
    p.x_max = 1.58*ones(7, 1);
    p.start = 0.5*ones(7, 1);
    p.f_best = -831079891.516;  % Schittkowski (2008)
end
