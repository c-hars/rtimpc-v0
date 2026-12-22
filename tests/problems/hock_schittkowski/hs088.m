function p = hs088()
% Time-optimal heat conduction, 2 variables
    p = heat_conduction(2);
    p.name  = 'HS88';
    p.f_best = 1.36265681;  % Schittkowski (2008)
end
