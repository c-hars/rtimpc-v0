function h = mpctools01_path(x, ~)
% Radius^2 - distance^2 to the centre of each hole, on a 3 x 3 grid
    r = 0.25;
    centres = [1, 3, 5] / 3;
    [x1, x2] = meshgrid(centres);
    h = r^2 - (x(1) - x1(:)).^2 - (x(2) - x2(:)).^2;
end
