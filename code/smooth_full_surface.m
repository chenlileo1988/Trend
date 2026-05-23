function muF = smooth_full_surface(X, tau, K, h, Phi)

    [T, M] = size(X);

    muF = zeros(T, M);

    for t = 1:T
        for u = 1:M

            [muh, ~] = lq_fourier( ...
                X, tau, tau(t), u, K, h, Phi);

            muF(t,u) = muh;
        end
    end
end
