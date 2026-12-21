function h = dompc02_path(x, ~)
% Distance of the cart and both rod ends from the obstacle, a disc at (0, 0.6)
    cart = [x(1); 0];
    end1 = cart + 0.5 * [sin(x(2)); cos(x(2))];
    end2 = end1 + 0.5 * [sin(x(3)); cos(x(3))];
    d = @(p) sqrt(p(1)^2 + (p(2) - 0.6)^2) - 0.3*1.05;
    h = [d(cart); d(end1); d(end2)];
end
