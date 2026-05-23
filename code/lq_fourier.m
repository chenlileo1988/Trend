function [mu_hat, v_hat] = lq_fourier( ...
    X, tau, tau0, u0, K, h, Phi)

    T = size(X,1);

    C = X * Phi(:,1:K);

    z = tau - tau0;

    w = epanechnikov(z / h) / h;

    keep = w > 0;

    n_eff = sum(keep);

    if n_eff < 5
        mu_hat = NaN;
        v_hat  = NaN;
        return;
    end

    Z = [ ...
        ones(n_eff,1), ...
        z(keep), ...
        z(keep).^2];

    W  = diag(w(keep));
    Cw = C(keep,:);

    XtWX = Z.' * W * Z;

    ridge = 1e-8 * trace(XtWX) / 3;

    XtWX_reg = XtWX + ridge * eye(3);

    XtWX_inv = XtWX_reg \ eye(3);

    a_k = zeros(K,1);
    b_k = zeros(K,1);

    for k = 1:K

        coef = XtWX_inv * (Z.' * W * Cw(:,k));

        a_k(k) = coef(1);
        b_k(k) = coef(2);
    end

    phi_at_u = Phi(u0,1:K).';

    mu_hat = (a_k.') * phi_at_u;

    v_hat  = ((b_k.') * phi_at_u) / T;
end
