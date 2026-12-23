function gap = grampc03_path(x, ~)
% Position and angle between the two hands, 0 while both hold the object
    left  = hand(x(1:3), [0; 0; 0]);
    right = hand(x(4:6), [1; 0; pi]);
    gap   = left - right + [0; 0; pi];
end

function pose = hand(angles, base)
    lengths = [0.5, 0.3, 0.2];
    a = base(3) + cumsum(angles);
    pose = [base(1) + lengths * cos(a); base(2) + lengths * sin(a); a(3)];
end
