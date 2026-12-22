function p = hs090()
% Time-optimal heat conduction, 4 variables
    p = heat_conduction(4);
    p.name  = 'HS90';
    p.f_best = 1.36265681;  % Schittkowski (2008)
end
