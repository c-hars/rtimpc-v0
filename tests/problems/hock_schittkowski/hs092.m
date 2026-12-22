function p = hs092()
% Time-optimal heat conduction, 6 variables
    p = hs088_to_092(6);
    p.name  = 'HS92';
    p.f_best = 1.36265681;  % Schittkowski (2008)
end
