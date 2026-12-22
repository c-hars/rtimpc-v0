function p = hs089()
% Time-optimal heat conduction, 3 variables
    p = heat_conduction(3);
    p.name  = 'HS89';
    p.f_best = 1.36265681;  % Schittkowski (2008)
end
