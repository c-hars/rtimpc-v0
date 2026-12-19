function dx = acados03_dyn(x, u)
% x = [positions of masses 1 to 4; velocities of masses 1 to 3], u = velocity of mass 4
    m = 0.033;  D = 1;  L = 0.033;  g = 9.81;
    p = reshape(x(1:12), 3, 4);
    d = p - [zeros(3, 1), p(:, 1:3)];  % springs, the first from the origin
    F = D * (1 - L ./ repmat(sqrt(sum(d.^2, 1)), 3, 1)) .* d;
    a = (F(:, 2:4) - F(:, 1:3)) / m - repmat([0; 0; g], 1, 3);
    dx = [x(13:21); u; a(:)];
end
