function p = hs091()
% Time-optimal heat conduction, 5 variables
    p = heat_conduction(5);
    p.name  = 'HS91';
    p.f_best = 1.36265681;  % Schittkowski (2008)
end
