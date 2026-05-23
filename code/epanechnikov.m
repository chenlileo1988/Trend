function w = epanechnikov(x)

    w = 0.75 * max(1 - x.^2, 0);
end
