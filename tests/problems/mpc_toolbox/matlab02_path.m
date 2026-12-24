function d = matlab02_path(x, ~)
% Distance of the trailer and the truck from each obstacle
    M = 1;
    truck = [6; 2.5];  trailer = [10; 2.5];  % length, width
    theta = x(3);  theta1 = x(3) + x(4);
    hitch = x(1:2) + trailer(1) * [cos(theta); sin(theta)];
    trailer_centre = x(1:2) + trailer(1)/2 * [cos(theta); sin(theta)];
    truck_centre   = hitch + (M + truck(1)/2) * [cos(theta1); sin(theta1)];
    left = [-11.25; -20];  right = [11.25; -20];
    d = [distance(trailer_centre - left,  theta,  trailer)
         distance(trailer_centre - right, theta,  trailer)
         distance(truck_centre   - left,  theta1, truck)
         distance(truck_centre   - right, theta1, truck)];
end

function d = distance(centre, angle, dimensions)
% From a rectangle to an obstacle at the origin, or minus the depth of their overlap
    a = dimensions / 2;
    b = [17.5; 20] / 2;
    R = [cos(angle), -sin(angle); sin(angle), cos(angle)];
    gap = largest([abs(centre) - b - abs(R) * a; abs(R' * centre) - a - abs(R') * b]);  % > 0 if they are apart
    squared = [];
    for corner = [1, 1, -1, -1; 1, -1, 1, -1]
        squared = [squared
                   sum(positive(abs(centre + R * (a .* corner)) - b).^2)
                   sum(positive(abs(R' * (b .* corner - centre)) - a).^2)];
    end
    apart = gap > 0;
    d = apart * sqrt(apart * smallest(squared) + 1 - apart) + (1 - apart) * gap;
end

% These also work with CasADi
function m = smallest(v)
    m = -largest(-v);
end

function m = largest(v)
    m = v(1);
    for i = 2:numel(v), m = m + positive(v(i) - m); end
end

function v = positive(v)
    v = (v + abs(v)) / 2;
end
