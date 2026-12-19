function s = cost_message(cost, expected, tolerance)
    s = sprintf('cost: %.7g, expected %.7g (off by %.2g%%, allowed %g%%)', cost, expected, 100 * abs(cost - expected) / abs(expected), 100 * tolerance);
end
