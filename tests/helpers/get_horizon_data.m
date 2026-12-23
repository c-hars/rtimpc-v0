function [y_ref, parameters] = get_horizon_data(p, k)
% References and parameters (e.g. a disturbance forecast) along the horizon from step k
    y_ref = p.y_ref;
    parameters = p.parameters;
    if size(y_ref, 2) > 1, y_ref = y_ref(:, k + (1:p.N)); end
    if size(parameters, 2) > 1, parameters = parameters(:, k + (0:p.N-1)); end
end
