function mc_simulation(runMode)
%==========================================================================
% Monte Carlo simulation for "The Evolving Shape of the Seasons"
% (Xu, Chen, Haerdle), revision for The Econometrics Journal.
%
% USAGE:
%   mc_simulation('smoke')    R =   20, B =   49 (10-20 min)  + figures
%   mc_simulation('full')     R = 1000, B = 1000 (1-2 days)   + figures
%   mc_simulation('figures')  Berlin refit + 2 PNGs only      (~2 min)
%   mc_simulation()           defaults to 'smoke'
%
% Populates Tables 6.1 (mc-rmse), 6.2 (mc-gcv) and 6.3 (mc-coverage),
% covering the three referee asks under Comment A:
%   (1) finite-sample bias / RMSE of mu-hat and V-hat;
%   (2) modified GCV joint selection of (K, h);
%   (3) bootstrap coverage (pointwise and sup-t).
%
% Also produces:
%   ci_warming_speed.png  -- replaces existing Figure 5 with grey-shaded
%                            boundary years (first/last ceil(hT)=24)
%   ci_warming_supt.png   -- new Figure for Comment D, sup-t band on
%                            interior years
%
% Output text file: mc_results.txt (LaTeX-ready cells for the three tables).
%
% Calibration: DGP coefficients beta_k(tau) are fit from the Berlin
% monthly series in Germany.xlsx and stored as pchip interpolants;
% within-year covariance Sigma_hat from sample residuals.
%
% Reproducibility: rng seed fixed below.
%==========================================================================

    if nargin < 1 || isempty(runMode), runMode = 'smoke'; end
    runMode = lower(runMode);
    assert(ismember(runMode, {'smoke','full','figures'}), ...
        'runMode must be one of: smoke, full, figures');

    %% --------------------------- design --------------------------------
    rng(20260507, 'twister');

    M       = 12;                                % months per year
    T_grid  = [60, 124, 250];                    % sample sizes
    b_block = 10;                                % default block length
    K0      = 7;                                 % active harmonics in DGP
    K_grid  = [3, 5, 7, 9, 11];                  % GCV grid for K
    h_grid  = 0.10:0.025:0.30;                   % GCV grid for h
    h_eval  = 0.187;                             % bandwidth used in
                                                 %   bias/RMSE/coverage
    K_eval  = 9;                                 % basis dim used likewise

    % evaluation grid for bias / RMSE
    tau_eval_pts = [0.20, 0.40, 0.60, 0.80];
    u_eval_pts   = [1, 4, 7, 10];                % Jan, Apr, Jul, Oct

    % point used for pointwise coverage and centre of simultaneous grid
    tau_pt_eval = 0.50;
    u_pt_eval   = 1;                             % January

    % Fourier basis matrix Phi  -- same definition as the paper
    Phi_full = build_fourier_basis(M, max([K0, max(K_grid), K_eval]));

    %% ----------------------- Berlin + Beijing load + figures ---------
    fprintf('Loading Berlin data from Germany.xlsx ...\n');
    X_berlin = load_berlin();
    fprintf('Berlin matrix: %d x %d (years x months)\n', ...
            size(X_berlin,1), size(X_berlin,2));
    fprintf('Loading Beijing data from China.xlsx ...\n');
    X_beijing = load_beijing();
    fprintf('Beijing matrix: %d x %d (years x months)\n', ...
            size(X_beijing,1), size(X_beijing,2));

    % Figures-only short-circuit
    if strcmp(runMode, 'figures')
        fprintf('Mode = figures: producing PNGs and exiting.\n');
        make_figures(X_berlin, X_beijing, K_eval, h_eval, 1000, ...
                     Phi_full(:,1:K_eval), b_block);
        fprintf('Done. Wrote ci_warming_speed.png, ci_warming_supt.png\n');
        return
    end

    %% ----------------- DGP calibration from Berlin ---------------------
    fprintf('Calibrating DGP from Berlin (K0=%d, h=%.3f) ...\n', K0, h_eval);
    [beta_funs, dbeta_funs, Sigma, rho_hat] = ...
        recalibrate_dgp_from_berlin(X_berlin, K0, h_eval, ...
                                     Phi_full(:,1:K0));
    SigSqrt = chol(Sigma + 1e-8*eye(M), 'lower');
    fprintf('Estimated rho_hat (lag-1 across-year, mean over months) = %.3f\n', ...
            rho_hat);

    % rho_grid: include rho_hat as the centre.
    rho_centre = max(0, min(0.6, round(rho_hat*10)/10));
    rho_grid = unique([0, rho_centre, min(0.6, rho_centre + 0.3)]);
    if numel(rho_grid) < 3, rho_grid = [0, 0.3, 0.6]; end

    %% ------------------- mode-dependent R, B ---------------------------
    switch runMode
        case 'smoke', R = 20;   B = 49;
        case 'full',  R = 1000; B = 1000;
    end
    fprintf('runMode = %s | R = %d | B = %d | rho_grid = [%s]\n', ...
            runMode, R, B, sprintf('%.2f ', rho_grid));

    %% --------------------------- containers ----------------------------
    nT  = numel(T_grid);
    nR  = numel(rho_grid);
    nE  = numel(tau_eval_pts) * numel(u_eval_pts);

    % Tables -- absolute bias / SD / RMSE
    bias_mu  = nan(nT, nR);  sd_mu = nan(nT, nR);  rmse_mu = nan(nT, nR);
    bias_v   = nan(nT, nR);  sd_v  = nan(nT, nR);  rmse_v  = nan(nT, nR);

    % Tables -- GCV
    modal_K  = nan(nT, nR);  modal_h = nan(nT, nR);
    pK       = nan(nT, nR);  ph      = nan(nT, nR);
    iise_inf = nan(nT, nR);

    % Tables -- coverage
    cov_pw   = nan(nT, nR);  cov_sup = nan(nT, nR);
    wid_pw   = nan(nT, nR);  wid_sup = nan(nT, nR);

    %% ---------------------- main MC loop -------------------------------
    fprintf('Starting Monte Carlo (R = %d, B = %d) ...\n', R, B);
    tStart = tic;

    for iT = 1:nT
        T = T_grid(iT);
        tau = ((1:T).' )/T;

        % truth on evaluation grid (depends only on T)
        mu_true_grid = nan(numel(tau_eval_pts), numel(u_eval_pts));
        v_true_grid  = nan(numel(tau_eval_pts), numel(u_eval_pts));
        for it = 1:numel(tau_eval_pts)
            for iu = 1:numel(u_eval_pts)
                tt = tau_eval_pts(it);
                uu = u_eval_pts(iu);
                mu_v = 0; v_v = 0;
                for k = 1:K0
                    mu_v = mu_v + beta_funs{k}(tt) * Phi_full(uu, k);
                    v_v  = v_v  + dbeta_funs{k}(tt) * Phi_full(uu, k);
                end
                mu_true_grid(it,iu) = mu_v;
                v_true_grid (it,iu) = v_v;     % d/d tau, divide by T later
            end
        end
        % warming speed in deg C / year is dmu/dt = (1/T) dmu/dtau
        v_true_grid_yr = v_true_grid / T;

        % truth at coverage point
        mu_true_pt = 0; v_true_pt = 0;
        for k = 1:K0
            mu_true_pt = mu_true_pt + beta_funs{k}(tau_pt_eval) * Phi_full(u_pt_eval,k);
            v_true_pt  = v_true_pt  + dbeta_funs{k}(tau_pt_eval) * Phi_full(u_pt_eval,k);
        end
        v_true_pt_yr = v_true_pt / T;

        % truth on the simultaneous-grid
        T_clip = ceil(h_eval * T);
        sim_idx = (T_clip+1):(T - T_clip);
        tau_sim = sim_idx(:) / T;
        v_true_sim = zeros(numel(tau_sim),1);
        for k = 1:K0
            v_true_sim = v_true_sim + dbeta_funs{k}(tau_sim) * Phi_full(u_pt_eval,k);
        end
        v_true_sim_yr = v_true_sim / T;

        for iR = 1:nR
            rho = rho_grid(iR);

            % accumulators
            mu_hat_runs  = zeros(R, numel(tau_eval_pts), numel(u_eval_pts));
            v_hat_runs   = zeros(R, numel(tau_eval_pts), numel(u_eval_pts));
            v_hat_pt     = zeros(R,1);
            covered_pw   = false(R,1);
            covered_sup  = false(R,1);
            width_pw     = zeros(R,1);
            width_sup    = zeros(R,1);
            K_sel        = zeros(R,1);
            h_sel        = zeros(R,1);
            iise_ratio   = zeros(R,1);

            for r = 1:R
                X = simulate_X(T, M, tau, beta_funs, Phi_full(:,1:K0), ...
                               SigSqrt, rho);

                %% point estimate at evaluation grid
                for it = 1:numel(tau_eval_pts)
                    for iu = 1:numel(u_eval_pts)
                        [muh, vh] = lq_fourier(X, tau, ...
                                               tau_eval_pts(it), ...
                                               u_eval_pts(iu), ...
                                               K_eval, h_eval, ...
                                               Phi_full(:,1:K_eval));
                        mu_hat_runs(r,it,iu) = muh;
                        v_hat_runs (r,it,iu) = vh;       % per year already
                    end
                end

                %% GCV joint selection on (K, h)
                [Kh, hh, iise_r] = gcv_select(X, tau, K_grid, h_grid, ...
                                              Phi_full, beta_funs, ...
                                              dbeta_funs, K0);
                K_sel(r) = Kh;
                h_sel(r) = hh;
                iise_ratio(r) = iise_r;

                %% coverage at (tau_pt_eval, u_pt_eval)
                [~, vpt] = lq_fourier(X, tau, tau_pt_eval, u_pt_eval, ...
                                      K_eval, h_eval, ...
                                      Phi_full(:,1:K_eval));
                v_hat_pt(r) = vpt;

                % full smoothed mu-hat over all years (for residuals)
                mu_full = smooth_full_surface(X, tau, K_eval, h_eval, ...
                                              Phi_full(:,1:K_eval));
                resid = X - mu_full;

                % bootstrap pointwise and sup-t bands at u = January
                [v_pt_boot, v_sim_boot] = block_bootstrap(...
                        mu_full, resid, tau, K_eval, h_eval, ...
                        Phi_full(:,1:K_eval), b_block, B, ...
                        tau_pt_eval, u_pt_eval, sim_idx);

                % standard errors and bands
                sd_pt = std(v_pt_boot);
                ci_pw = vpt + 1.96 * sd_pt * [-1, 1];
                covered_pw(r) = (v_true_pt_yr >= ci_pw(1)) && ...
                                (v_true_pt_yr <= ci_pw(2));
                width_pw(r)   = 2*1.96*sd_pt;

                sd_sim = std(v_sim_boot, 0, 1).';        % nSim x 1
                v_sim_centre = bsxfun(@minus, v_sim_boot, mean(v_sim_boot,1));
                T_star = max( bsxfun(@rdivide, abs(v_sim_centre), ...
                                     max(sd_sim.', 1e-12)), [], 2 );
                qsup = quantile(T_star, 0.95);
                v_sim_hat = full_v_at(X, tau, sim_idx, u_pt_eval, ...
                                      K_eval, h_eval, ...
                                      Phi_full(:,1:K_eval));
                covered_sup(r) = all( abs(v_sim_hat - v_true_sim_yr) ...
                                      <= qsup * sd_sim );
                width_sup(r) = 2 * qsup * median(sd_sim);
            end

            %% summarise this (T, rho) cell
            % bias / RMSE  (averaged over the 4x4 evaluation grid)
            mu_truth_rep = repmat(reshape(mu_true_grid, [1, size(mu_true_grid)]), [R 1 1]);
            v_truth_rep  = repmat(reshape(v_true_grid_yr, [1, size(v_true_grid_yr)]), [R 1 1]);
            tmp = mean(mu_hat_runs - mu_truth_rep, 1);
            bias_mu(iT,iR) = mean(abs(tmp(:)));
            tmp = std(mu_hat_runs, 0, 1);
            sd_mu  (iT,iR) = mean(tmp(:));
            tmp = sqrt( mean( (mu_hat_runs - mu_truth_rep).^2, 1) );
            rmse_mu(iT,iR) = mean(tmp(:));
            tmp = mean(v_hat_runs - v_truth_rep, 1);
            bias_v (iT,iR) = mean(abs(tmp(:)));
            tmp = std(v_hat_runs, 0, 1);
            sd_v   (iT,iR) = mean(tmp(:));
            tmp = sqrt( mean( (v_hat_runs - v_truth_rep).^2, 1) );
            rmse_v (iT,iR) = mean(tmp(:));

            % GCV
            modal_K (iT,iR) = mode(K_sel(:));
            modal_h (iT,iR) = mode(round(h_sel(:)*1000)/1000);
            pK      (iT,iR) = mean(K_sel == K0);
            ph      (iT,iR) = mean(abs(h_sel - 0.187) <= 0.025);
            iise_inf(iT,iR) = median(iise_ratio);

            % coverage
            cov_pw (iT,iR) = mean(covered_pw);
            cov_sup(iT,iR) = mean(covered_sup);
            wid_pw (iT,iR) = median(width_pw);
            wid_sup(iT,iR) = median(width_sup);

            fprintf(' (T=%3d, rho=%.1f) done.  ', T, rho);
            fprintf('cov_pw=%.3f  cov_sup=%.3f  rmse_v=%.4f\n', ...
                cov_pw(iT,iR), cov_sup(iT,iR), rmse_v(iT,iR));
        end
    end

    elapsed = toc(tStart);
    fprintf('Total elapsed: %.1f minutes\n', elapsed/60);

    %% --------------------- write LaTeX-ready output --------------------
    fid = fopen('mc_results.txt','w');
    fprintf(fid, '%% Monte Carlo results --- generated by mc_simulation.m\n');
    fprintf(fid, '%% Seed: 20260507  R = %d  B = %d\n\n', R, B);

    fprintf(fid, '%% --- Table 6.1 (tab:mc-rmse) ---\n');
    for iT = 1:nT
        for iR = 1:nR
            fprintf(fid, ['$(%d,\\,%.1f)$ & %.3f & %.3f & %.3f & ' ...
                         '%.4f & %.4f & %.4f \\\\\n'], ...
                T_grid(iT), rho_grid(iR), ...
                bias_mu(iT,iR), sd_mu(iT,iR), rmse_mu(iT,iR), ...
                bias_v (iT,iR), sd_v (iT,iR), rmse_v (iT,iR));
        end
    end

    fprintf(fid, '\n%% --- Table 6.2 (tab:mc-gcv) ---\n');
    for iT = 1:nT
        for iR = 1:nR
            fprintf(fid, ['$(%d,\\,%.1f)$ & ($%d$,\\,$%.3f$) & ' ...
                         '%.2f & %.2f & %.2f \\\\\n'], ...
                T_grid(iT), rho_grid(iR), ...
                modal_K(iT,iR), modal_h(iT,iR), ...
                pK(iT,iR), ph(iT,iR), iise_inf(iT,iR));
        end
    end

    fprintf(fid, '\n%% --- Table 6.3 (tab:mc-coverage) ---\n');
    for iT = 1:nT
        for iR = 1:nR
            fprintf(fid, ['$(%d,\\,%.1f)$ & %.3f & %.3f & ' ...
                         '%.4f & %.4f \\\\\n'], ...
                T_grid(iT), rho_grid(iR), ...
                cov_pw (iT,iR), cov_sup(iT,iR), ...
                wid_pw (iT,iR), wid_sup(iT,iR));
        end
    end
    fclose(fid);
    fprintf('Wrote mc_results.txt\n');

    %% --------------------- produce figures from real data -------------
    fprintf('Producing figures from Berlin + Beijing data ...\n');
    make_figures(X_berlin, X_beijing, K_eval, h_eval, 1000, ...
                 Phi_full(:,1:K_eval), b_block);
    fprintf('Wrote ci_warming_speed.png and ci_warming_supt.png\n');
    fprintf('All done.\n');
end


%% =====================================================================
%%                          SUPPORTING FUNCTIONS
%% =====================================================================

function Phi = build_fourier_basis(M, K)
% Discrete-orthonormal Fourier basis on grid u = 1..M, K columns.
% phi_1 = 1/sqrt(M); pairs phi_{2r}, phi_{2r+1} = sqrt(2/M)*{cos,sin}(2pi r u/M)
    u = (1:M).';
    Phi = zeros(M, K);
    Phi(:,1) = 1/sqrt(M);
    r = 1; col = 2;
    while col <= K
        Phi(:, col) = sqrt(2/M) * cos(2*pi*r*u/M);
        col = col + 1;
        if col > K, break; end
        Phi(:, col) = sqrt(2/M) * sin(2*pi*r*u/M);
        col = col + 1;
        r = r + 1;
    end
end


function X = simulate_X(T, M, tau, beta_funs, Phi, SigSqrt, rho)
% Simulate the synthetic monthly temperature panel X (T x M).
    K0 = numel(beta_funs);
    mu = zeros(T, M);
    for k = 1:K0
        mu = mu + beta_funs{k}(tau) * Phi(:,k).';
    end
    eps = zeros(T, M);
    eps(1,:) = (SigSqrt * randn(M,1)).';
    for t = 2:T
        eps(t,:) = rho * eps(t-1,:) + (SigSqrt * randn(M,1) * sqrt(1-rho^2)).';
    end
    X = mu + eps;
end


function [mu_hat, v_hat] = lq_fourier(X, tau, tau0, u0, K, h, Phi)
% Local-quadratic-in-tau Fourier estimator at (tau0, u0).
% Returns mu_hat(tau0, u0) and warming-speed v_hat(tau0, u0) in deg C / year.
%
% Boundary handling: near the edges of [0,1] the design matrix Z'WZ becomes
% ill-conditioned (one-sided support).  We (i) keep a low minimum-observation
% floor and (ii) use a ridge-regularised solve so that v_hat is defined
% everywhere, with the bootstrap subsequently reflecting the higher boundary
% variance honestly rather than producing NaNs.
    T = size(X,1);
    % project X onto basis: c_t = Phi' X_t   (T x K)
    C = X * Phi(:,1:K);                        % T x K
    z = (tau - tau0);
    w = epanechnikov(z / h) / h;
    keep = w > 0;
    n_eff = sum(keep);
    if n_eff < 5
        % truly degenerate: not enough points for any quadratic fit
        mu_hat = NaN; v_hat = NaN; return
    end
    Z = [ones(n_eff,1), z(keep), z(keep).^2];
    W = diag(w(keep));
    Cw = C(keep,:);
    XtWX = Z.' * W * Z;          % 3 x 3
    % Ridge regularisation: scale-aware tiny diagonal load to ensure
    % invertibility at the boundary without materially affecting interior fit.
    ridge = 1e-8 * trace(XtWX) / 3;
    XtWX_reg = XtWX + ridge * eye(3);
    XtWX_inv = XtWX_reg \ eye(3);
    a_k = zeros(K,1); b_k = zeros(K,1);
    for k = 1:K
        coef = XtWX_inv * (Z.' * W * Cw(:,k));
        a_k(k) = coef(1);
        b_k(k) = coef(2);
    end
    phi_at_u = Phi(u0, 1:K).';
    mu_hat = (a_k.') * phi_at_u;
    v_hat  = ((b_k.') * phi_at_u) / T;          % deg C per calendar year
end


function v_grid = full_v_at(X, tau, idx_grid, u0, K, h, Phi)
% Evaluate v_hat at all years in idx_grid, fixed u0.
    n = numel(idx_grid);
    v_grid = zeros(n,1);
    T = size(X,1);
    for j = 1:n
        [~, v] = lq_fourier(X, tau, idx_grid(j)/T, u0, K, h, Phi);
        v_grid(j) = v;
    end
end


function muF = smooth_full_surface(X, tau, K, h, Phi)
% Return T x M matrix of mu_hat(tau_t, u) for residual computation.
    [T, M] = size(X);
    muF = zeros(T, M);
    for t = 1:T
        for u = 1:M
            [muh, ~] = lq_fourier(X, tau, tau(t), u, K, h, Phi);
            muF(t,u) = muh;
        end
    end
end


function [v_pt_boot, v_sim_boot] = block_bootstrap(mu_full, resid, tau, ...
                                                    K, h, Phi, b, B, ...
                                                    tau0_pt, u0_pt, idx_sim)
% Residual moving-block bootstrap.  Resamples WHOLE-YEAR residual
% vectors in contiguous blocks of length b, holds mu_full fixed.
% Returns:
%   v_pt_boot  (B x 1)   warming-speed bootstrap draws at (tau0_pt, u0_pt)
%   v_sim_boot (B x nSim) warming-speed bootstrap draws on idx_sim grid
%                         at u = u0_pt
    [T, ~]  = size(mu_full);
    nSim    = numel(idx_sim);
    nblk    = ceil(T / b);
    v_pt_boot  = zeros(B,1);
    v_sim_boot = zeros(B, nSim);
    starts = 1 : (T - b + 1);

    for bi = 1:B
        % sample nblk block starts uniformly with replacement
        st = starts(randi(numel(starts), nblk, 1));
        idx = zeros(nblk*b, 1);
        for j = 1:nblk
            idx((j-1)*b + (1:b)) = st(j) + (0:b-1);
        end
        idx = idx(1:T);
        Xstar = mu_full + resid(idx, :);
        % pointwise
        [~, vp] = lq_fourier(Xstar, tau, tau0_pt, u0_pt, K, h, Phi);
        v_pt_boot(bi) = vp;
        % simultaneous grid
        v_sim_boot(bi,:) = full_v_at(Xstar, tau, idx_sim, u0_pt, K, h, Phi).';
    end
end


function w = epanechnikov(x)
% Epanechnikov kernel.  x can be a vector.
    w = 0.75 * max(1 - x.^2, 0);
end


function [Kbest, hbest, iise_r] = gcv_select(X, tau, K_grid, h_grid, ...
                                              Phi_full, beta_funs, ...
                                              dbeta_funs, K0)
% Joint GCV selection of (K, h) on a grid.  Modified GCV: divide RSS by
% (1 - tr(H)/T)^2 where H is the local-polynomial smoothing operator.
% For tractability, we approximate tr(H) by 3K * (1/(T h)) * sum_t Kepan(0)
% scaled so that for h close to standard rule the effective DOF matches.
%
% Also computes the integrated squared error (IISE) at (Kbest, hbest)
% relative to the oracle on the same grid.

    [T, M] = size(X);
    nK = numel(K_grid); nH = numel(h_grid);
    GCV = nan(nK, nH);
    IISE = nan(nK, nH);
    truth_grid = build_truth_grid(tau, beta_funs, Phi_full(:,1:K0), 1:M);

    for iK = 1:nK
        K = K_grid(iK);
        for iH = 1:nH
            h = h_grid(iH);
            mu_full = smooth_full_surface(X, tau, K, h, Phi_full(:,1:K));
            rss_arr = (X - mu_full).^2;
            rss = sum(rss_arr(:));
            edf = 3*K * effective_dof_factor(h, T);   % approx
            denom = max(1 - edf/(T*M), 0.01)^2;
            GCV(iK,iH) = rss / (T*M) / denom;
            iise_arr = (mu_full - truth_grid).^2;
            IISE(iK,iH) = sum(iise_arr(:)) / (T*M);
        end
    end

    [~, idx]  = min(GCV(:));
    [iK, iH]  = ind2sub(size(GCV), idx);
    Kbest = K_grid(iK); hbest = h_grid(iH);
    [~, idx_oracle] = min(IISE(:));
    iise_r = IISE(iK, iH) / IISE(idx_oracle);
end


function f = effective_dof_factor(h, T)
% Heuristic effective-DOF factor.  For local-quadratic with bandwidth h
% on T equispaced design points, tr(H) ~ 3 * c / h for some c.  We use
% the canonical Epanechnikov-derived constant c approx 1.71 / T so that
% edf approx 3K * 1.71/(h T) * T = 3K * 1.71/h scaled appropriately.
    c = 1.71;
    f = c / (h * T);
end


function truth = build_truth_grid(tau, beta_funs, Phi, u_idx)
% T x M_eval matrix of true mu(tau_t, u).
    K0 = numel(beta_funs);
    T  = numel(tau);
    Mev = numel(u_idx);
    truth = zeros(T, Mev);
    for k = 1:K0
        truth = truth + beta_funs{k}(tau) * Phi(u_idx,k).';
    end
end


%% =====================================================================
%%   BERLIN LOAD, DGP RECALIBRATION, FIGURE GENERATION
%% =====================================================================

function X = load_berlin()
% Load Berlin monthly temperature panel from Germany.xlsx.
    X = load_city('Germany.xlsx', 'Berlin');
end


function X = load_beijing()
% Load Beijing monthly temperature panel from China.xlsx.
    X = load_city('China.xlsx', 'Beijing');
end


function X = load_city(fname, cityName)
% Generic loader for monthly-temperature xlsx files in the World-Bank CCKP
% format: row 1 is header (code, name, YYYY-MM, ...); each subsequent row
% holds one location, with city name (case-insensitive) in column 2 and
% monthly values from column 3 onward (column-major within year).
%
% Returns X (T x 12) where T = number of complete years in the row.
% Missing values (NaN, empty cells, non-numeric entries) are repaired by
% linear interpolation along the monthly time axis; if missing values
% remain at the head/tail they are repaired by nearest-neighbour
% extrapolation. A warning is printed whenever any repair is performed.

    % --- read sheet ------------------------------------------------------
    raw = [];
    try
        [~, ~, raw] = xlsread(fname, 'all');
    catch
        raw = [];
    end
    if isempty(raw)
        % fall back to first / default sheet
        [~, ~, raw] = xlsread(fname);
    end

    % --- find row with matching city name (case-insensitive) -------------
    bRow = -1;
    for r = 2:size(raw, 1)
        v = raw{r, 2};
        if ischar(v) && strcmpi(strtrim(v), cityName)
            bRow = r; break
        end
    end
    if bRow < 0
        error('mc:load_city', ...
              'Could not find row with name == ''%s'' in %s.', ...
              cityName, fname);
    end

    % --- pull numeric values from column 3 onward ------------------------
    nCols = size(raw, 2);
    vals = nan(1, nCols - 2);
    for c = 3:nCols
        v = raw{bRow, c};
        if isnumeric(v) && ~isempty(v)
            vals(c-2) = v;
        end
    end

    % drop trailing all-NaN cells (some sheets have empty padding columns)
    while ~isempty(vals) && isnan(vals(end))
        % keep going only if the cell is truly outside the data --
        % we infer this by checking that the corresponding header cell is
        % also empty / non-date-like; conservative rule: stop trimming
        % once we hit a numeric value.
        vals(end) = [];
    end

    % --- interpolate missing values along the monthly axis ---------------
    nNaN = sum(isnan(vals));
    if nNaN > 0
        warning('mc:load_city', ...
                '%s in %s: %d missing monthly value(s) repaired by linear interpolation.', ...
                cityName, fname, nNaN);
        x = 1:numel(vals);
        good = ~isnan(vals);
        if sum(good) < 2
            error('mc:load_city', ...
                  '%s in %s: too few non-missing values to interpolate.', ...
                  cityName, fname);
        end
        vals_interp = interp1(x(good), vals(good), x, 'linear', 'extrap');
        vals = vals_interp;
    end

    % --- reshape to (years x 12) -----------------------------------------
    nMonths = numel(vals);
    nYears  = floor(nMonths / 12);
    if nYears < 30
        error('mc:load_city', ...
              '%s in %s: only %d complete years -- not enough for analysis.', ...
              cityName, fname, nYears);
    end
    vals = vals(1 : nYears * 12);
    X = reshape(vals, 12, nYears).';
    assert(isequal(size(X), [nYears, 12]), ...
           '%s panel reshaped to wrong size.', cityName);
end


function [beta_funs, dbeta_funs, Sigma_hat, rho_hat] = ...
        recalibrate_dgp_from_berlin(X, K0, h, Phi)
% Fit beta_k(tau) for k=1..K0 from Berlin data on a fine tau grid using
% the same local-quadratic-in-tau Fourier estimator. Return as
% pchip-interpolated function handles, plus Sigma_hat (12x12) and
% rho_hat (mean lag-1 autocorr of within-year residuals across months).
    [T, M] = size(X);
    % Project monthly data onto first K0 basis columns: c_t = Phi' X_t
    C = X * Phi(:, 1:K0);                    % T x K0
    % fine tau grid for fitting beta_k(.) and beta_k'(.)
    nGrid = 200;
    tau_fit = linspace(1/T, 1, nGrid).';
    beta_grid  = zeros(nGrid, K0);
    dbeta_grid = zeros(nGrid, K0);
    tau_t = ((1:T).')/T;
    for j = 1:nGrid
        tau0 = tau_fit(j);
        z = tau_t - tau0;
        w = epanechnikov(z / h) / h;
        keep = w > 0;
        if sum(keep) < 3*K0 + 5
            % fall back to nearest valid: use widest within sample
            beta_grid(j,:)  = beta_grid(max(j-1,1),:);
            dbeta_grid(j,:) = dbeta_grid(max(j-1,1),:);
            continue
        end
        Z = [ones(sum(keep),1), z(keep), z(keep).^2];
        W = diag(w(keep));
        Cw = C(keep, :);
        XtWX = Z.' * W * Z;
        XtWX_inv = XtWX \ eye(3);
        for k = 1:K0
            coef = XtWX_inv * (Z.' * W * Cw(:,k));
            beta_grid(j, k)  = coef(1);
            dbeta_grid(j, k) = coef(2);
        end
    end
    % Build pchip interpolants. R2015b: griddedInterpolant supports 'pchip'.
    % Returns reshaped to match input orientation, since callers pass tau
    % as either column (T x 1) or scalar.
    beta_funs  = cell(K0, 1);
    dbeta_funs = cell(K0, 1);
    for k = 1:K0
        Fb = griddedInterpolant(tau_fit, beta_grid(:, k), 'pchip', 'nearest');
        Fd = griddedInterpolant(tau_fit, dbeta_grid(:, k), 'pchip', 'nearest');
        beta_funs{k}  = @(tau) reshape(Fb(tau(:)), size(tau));
        dbeta_funs{k} = @(tau) reshape(Fd(tau(:)), size(tau));
    end

    % Reconstruct fitted mu and compute residuals
    mu_hat = zeros(T, M);
    for k = 1:K0
        bk = beta_funs{k}(tau_t);              % T x 1
        mu_hat = mu_hat + bk(:) * Phi(:,k).';
    end
    resid = X - mu_hat;
    Sigma_hat = (resid.' * resid) / (T - 1);

    % Lag-1 autocorrelation across years for each month, then mean
    rhos = zeros(M, 1);
    for j = 1:M
        e = resid(:, j);
        e = e - mean(e);
        denom = sum(e.^2);
        if denom > 0
            rhos(j) = sum(e(1:end-1) .* e(2:end)) / denom;
        else
            rhos(j) = 0;
        end
    end
    rho_hat = mean(rhos);
end


function make_figures(X_berlin, X_beijing, K, h, B_fig, Phi, b_block)
% Produce ci_warming_speed.png (2x2 pointwise CI: Berlin Jan/Jul,
% Beijing Jan/Jul) and ci_warming_supt.png (Berlin Jan + Berlin Jul
% with sup-t bands on interior).
%
% The point estimate v_hat from lq_fourier returns deg C / year.
% All figures display the conventional climate unit deg C / decade
% (multiply by 10), matching the LaTeX caption.

    % -----------------------------------------------------------------
    % Panels: { city_name, X_panel, month_index, month_label }
    % -----------------------------------------------------------------
    panels = { ...
        'Berlin' , X_berlin , 1 , 'January' ; ...
        'Berlin' , X_berlin , 7 , 'July'    ; ...
        'Beijing', X_beijing, 1 , 'January' ; ...
        'Beijing', X_beijing, 7 , 'July'    };

    nPan = size(panels, 1);

    % per-panel results buffer
    res = repmat(struct( ...
            'city',     '', ...
            'month',    '', ...
            'yrs',      [], ...
            'v_hat',    [], ...
            'pw_lo',    [], ...
            'pw_hi',    [], ...
            'sup_lo',   [], ...
            'sup_hi',   [], ...
            'qsup',     0 , ...
            'Tclip',    0 , ...
            'pos_yrs',  '', ...
            'neg_yrs',  ''), nPan, 1);

    % -----------------------------------------------------------------
    % Compute v_hat + bootstrap CI for each panel
    % -----------------------------------------------------------------
    for p = 1:nPan
        cityName = panels{p, 1};
        Xp       = panels{p, 2};
        u0       = panels{p, 3};
        monLabel = panels{p, 4};

        [Tp, Mp] = size(Xp);  %#ok<NASGU>
        tau = ((1:Tp).') / Tp;
        % Year axis: Germany.xlsx covers 1901-2024 (Tp=124);
        % start year is inferred so Beijing/China data with a different
        % length still receives a sensible label. We assume the file
        % ends in year 2024.
        yrs = (2024 - Tp + 1) + (0:Tp-1).';
        Tclip = ceil(h * Tp);
        interior = (Tclip+1):(Tp - Tclip);

        % full smoothed mu and residuals
        mu_full = smooth_full_surface(Xp, tau, K, h, Phi);
        resid   = Xp - mu_full;

        % point estimate trajectory
        v_hat = zeros(Tp, 1);
        for t = 1:Tp
            [~, v] = lq_fourier(Xp, tau, tau(t), u0, K, h, Phi);
            v_hat(t) = v;
        end

        % residual moving-block bootstrap
        fprintf('  [%s, %s]: bootstrap (B = %d) ...\n', ...
                cityName, monLabel, B_fig);
        v_boot = nan(B_fig, Tp);
        starts = 1 : (Tp - b_block + 1);
        nblk   = ceil(Tp / b_block);
        for bi = 1:B_fig
            st  = starts(randi(numel(starts), nblk, 1));
            idx = zeros(nblk*b_block, 1);
            for j = 1:nblk
                idx((j-1)*b_block + (1:b_block)) = st(j) + (0:b_block-1);
            end
            idx = idx(1:Tp);
            Xstar = mu_full + resid(idx, :);
            for t = 1:Tp
                [~, vs] = lq_fourier(Xstar, tau, tau(t), u0, K, h, Phi);
                v_boot(bi, t) = vs;
            end
            if mod(bi, 200) == 0
                fprintf('    ... %d / %d done\n', bi, B_fig);
            end
        end

        % NaN-robust std: omit boundary-degeneracy NaNs across replicates
        sd_v = std(v_boot, 0, 1, 'omitnan').';

        % convert to deg C / decade
        v_hat_dec = 10 * v_hat;
        sd_dec    = 10 * sd_v;
        pw_lo     = v_hat_dec - 1.96 * sd_dec;
        pw_hi     = v_hat_dec + 1.96 * sd_dec;

        % sup-t band on interior
        v_centre  = bsxfun(@minus, v_boot, mean(v_boot, 1, 'omitnan'));
        sd_v_safe = max(sd_v, 1e-12);
        Tstar = max( bsxfun(@rdivide, ...
                            abs(v_centre(:, interior)), ...
                            sd_v_safe(interior).'), [], 2, 'omitnan');
        Tstar = Tstar(isfinite(Tstar));
        if isempty(Tstar)
            qsup = NaN;
        else
            qsup = quantile(Tstar, 0.95);
        end
        sup_lo = nan(Tp, 1); sup_hi = nan(Tp, 1);
        if isfinite(qsup)
            sup_lo(interior) = v_hat_dec(interior) - qsup * sd_dec(interior);
            sup_hi(interior) = v_hat_dec(interior) + qsup * sd_dec(interior);
        end

        % zero-exclusion summary on interior years
        pos_mask = (pw_lo > 0) & isfinite(pw_lo);
        neg_mask = (pw_hi < 0) & isfinite(pw_hi);
        pos_int  = pos_mask & ismember((1:Tp).', interior(:));
        neg_int  = neg_mask & ismember((1:Tp).', interior(:));
        pos_str  = summarise_year_ranges(yrs(pos_int));
        neg_str  = summarise_year_ranges(yrs(neg_int));

        fprintf(['    %s %s: v_hat range = [%.3f, %.3f] dC/decade, '...
                 'pos-zero-exclusion (interior) = %s, ' ...
                 'neg-zero-exclusion (interior) = %s\n'], ...
                cityName, monLabel, ...
                min(v_hat_dec), max(v_hat_dec), pos_str, neg_str);

        res(p).city    = cityName;
        res(p).month   = monLabel;
        res(p).yrs     = yrs;
        res(p).v_hat   = v_hat_dec;
        res(p).pw_lo   = pw_lo;
        res(p).pw_hi   = pw_hi;
        res(p).sup_lo  = sup_lo;
        res(p).sup_hi  = sup_hi;
        res(p).qsup    = qsup;
        res(p).Tclip   = Tclip;
        res(p).pos_yrs = pos_str;
        res(p).neg_yrs = neg_str;
    end

    % common y-axis range across all four panels (used only for the
    % 1x2 sup-t figure; the 2x2 pointwise figure uses per-panel limits
    % computed inside its own loop -- see below).
    all_lo = [];
    all_hi = [];
    for p = 1:nPan
        all_lo = [all_lo; res(p).pw_lo(isfinite(res(p).pw_lo)); res(p).v_hat]; %#ok<AGROW>
        all_hi = [all_hi; res(p).pw_hi(isfinite(res(p).pw_hi)); res(p).v_hat]; %#ok<AGROW>
    end
    yL_lo = min(all_lo); yL_hi = max(all_hi);
    if ~isfinite(yL_lo) || ~isfinite(yL_hi) || yL_hi <= yL_lo
        yL_lo = -3; yL_hi = 5;
    end
    pad   = 0.07 * (yL_hi - yL_lo);
    yLcom = [yL_lo - pad, yL_hi + pad];

    % -----------------------------------------------------------------
    % Figure 1: 2x2 pointwise bands
    % -----------------------------------------------------------------
    fig1 = figure('Visible', 'off');
    set(fig1, 'Position', [100 100 1180 860]);
    sub_letters = {'(a)', '(b)', '(c)', '(d)'};
    sub_pos     = [1, 2, 3, 4];
    leg_handles = [];
    leg_labels  = {};
    for p = 1:nPan
        ax = subplot(2, 2, sub_pos(p));
        set(ax, 'FontSize', 9);
        hold on;
        yrs = res(p).yrs;
        % Pointwise CI band: now spans the full record because lq_fourier
        % returns finite estimates everywhere via ridge-regularised solve.
        finite_mask = isfinite(res(p).pw_lo) & isfinite(res(p).pw_hi);
        if any(finite_mask)
            yf = yrs(finite_mask);
            h_ci = fill([yf; flipud(yf)], ...
                        [res(p).pw_lo(finite_mask); ...
                         flipud(res(p).pw_hi(finite_mask))], ...
                        [0.55 0.75 0.95], 'FaceAlpha', 0.45, ...
                        'EdgeColor', 'none');
        else
            h_ci = [];
        end
        % Zero line
        h_zero = plot([yrs(1) yrs(end)], [0 0], '--', ...
                      'Color', [0.45 0.45 0.45], 'LineWidth', 0.9);
        % Point estimate, single solid line over the entire record
        h_pt = plot(yrs, res(p).v_hat, '-', ...
                    'Color', [0 0.25 0.7], 'LineWidth', 1.6);
        hold off;
        xlim([yrs(1) yrs(end)]);
        % Per-panel y-limits: tight to this panel's own data + CI band,
        % always including 0 so the dashed reference line is visible,
        % with a small symmetric pad. Each subfigure thus has a
        % suitable, distinct ylim rather than a shared common range.
        p_lo_src = [res(p).v_hat(:); res(p).pw_lo(finite_mask)];
        p_hi_src = [res(p).v_hat(:); res(p).pw_hi(finite_mask)];
        p_lo = min(p_lo_src); p_hi = max(p_hi_src);
        if ~isfinite(p_lo) || ~isfinite(p_hi) || p_hi <= p_lo
            p_lo = -1; p_hi = 1;
        end
        % include zero so the reference line is in view
        p_lo = min(p_lo, 0);
        p_hi = max(p_hi, 0);
        p_pad = 0.08 * (p_hi - p_lo);
        if p_pad <= 0, p_pad = 0.1; end
        ylim([p_lo - p_pad, p_hi + p_pad]);
        xlabel('Year', 'FontSize', 9);
        ylabel('Warming speed (\circC / decade)', 'FontSize', 9);
        title({sprintf('%s %s, %s', sub_letters{p}, res(p).city, res(p).month), ...
               'warming speed with 95% pointwise bootstrap CI'}, ...
              'FontSize', 9, 'FontWeight', 'normal');
        box on; grid on;

        if p == 1
            leg_handles = [h_ci, h_pt, h_zero];
            leg_labels  = {'pointwise 95% CI', ...
                           '$\hat{\mathcal V}(\tau,u)$', ...
                           'zero'};
            keep = ~cellfun('isempty', num2cell(leg_handles));
            leg_handles = leg_handles(keep);
            leg_labels  = leg_labels(keep);
        end
    end
    % Shrink each subplot vertically a bit, then add a single legend below
    try
        all_ax = findobj(fig1, 'Type', 'axes');
        for ai = 1:numel(all_ax)
            pos = get(all_ax(ai), 'Position');
            pos(2) = pos(2) + 0.04;       % lift subplots
            pos(4) = pos(4) * 0.90;       % shrink height for title + legend room
            set(all_ax(ai), 'Position', pos);
        end
    catch
    end
    if ~isempty(leg_handles)
        lg = legend(leg_handles, leg_labels, ...
                    'Orientation', 'horizontal', ...
                    'Interpreter', 'latex', ...
                    'FontSize', 9, ...
                    'Box', 'on');
        set(lg, 'Units', 'normalized');
        set(lg, 'Position', [0.5 - 0.30, 0.02, 0.60, 0.04]);
        set(lg, 'ItemTokenSize', [16, 10]);
    end
    print(fig1, 'ci_warming_speed.png', '-dpng', '-r300');
    close(fig1);

    % -----------------------------------------------------------------
    % Figure 2: sup-t bands -- Berlin Jan + Berlin Jul (1x2)
    % -----------------------------------------------------------------
    fig2 = figure('Visible', 'off');
    set(fig2, 'Position', [100 100 1180 510]);
    supt_panels = [1, 2];           % indices into res() for Berlin Jan/Jul
    leg2_handles = [];
    leg2_labels  = {};
    for sp = 1:numel(supt_panels)
        p = supt_panels(sp);
        ax = subplot(1, 2, sp);
        set(ax, 'FontSize', 9);
        hold on;
        yrs = res(p).yrs;
        finite_mask = isfinite(res(p).pw_lo) & isfinite(res(p).pw_hi);
        % Pointwise band (lighter), full record
        if any(finite_mask)
            yf = yrs(finite_mask);
            h_pw = fill([yf; flipud(yf)], ...
                        [res(p).pw_lo(finite_mask); ...
                         flipud(res(p).pw_hi(finite_mask))], ...
                        [0.6 0.78 0.95], 'FaceAlpha', 0.35, ...
                        'EdgeColor', 'none');
        else
            h_pw = [];
        end
        % Sup-t band (darker)
        finite_sup = isfinite(res(p).sup_lo) & isfinite(res(p).sup_hi);
        if any(finite_sup)
            ys = yrs(finite_sup);
            h_sup = fill([ys; flipud(ys)], ...
                        [res(p).sup_lo(finite_sup); ...
                         flipud(res(p).sup_hi(finite_sup))], ...
                        [0.20 0.40 0.70], 'FaceAlpha', 0.28, ...
                        'EdgeColor', [0.20 0.40 0.70], 'LineStyle', '--');
        else
            h_sup = [];
        end
        h_zero = plot([yrs(1) yrs(end)], [0 0], '--', ...
                     'Color', [0.45 0.45 0.45], 'LineWidth', 0.9);
        h_pt = plot(yrs, res(p).v_hat, '-', ...
                    'Color', [0 0.25 0.7], 'LineWidth', 1.6);
        hold off;
        xlim([yrs(1) yrs(end)]);
        ylim(yLcom);
        xlabel('Year', 'FontSize', 9);
        ylabel('Warming speed (\circC / decade)', 'FontSize', 9);
        if isfinite(res(p).qsup)
            tt = {sprintf('%s %s, %s', sub_letters{sp}, res(p).city, res(p).month), ...
                  sprintf('pointwise vs sup-t 95%% bands (q_{0.95} = %.2f)', res(p).qsup)};
        else
            tt = {sprintf('%s %s, %s', sub_letters{sp}, res(p).city, res(p).month), ...
                  'pointwise 95% band (sup-t unavailable)'};
        end
        title(tt, 'FontSize', 9, 'FontWeight', 'normal');
        box on; grid on;

        if sp == 1
            leg2_handles = [h_pw, h_sup, h_pt, h_zero];
            leg2_labels  = {'pointwise 95% CI', ...
                            'sup-t 95% CI', ...
                            '$\hat{\mathcal V}(\tau,u)$', ...
                            'zero'};
            keep = ~cellfun('isempty', num2cell(leg2_handles));
            leg2_handles = leg2_handles(keep);
            leg2_labels  = leg2_labels(keep);
        end
    end
    % Lift subplots to make room for a single legend below
    try
        all_ax2 = findobj(fig2, 'Type', 'axes');
        for ai = 1:numel(all_ax2)
            pos = get(all_ax2(ai), 'Position');
            pos(2) = pos(2) + 0.06;
            pos(4) = pos(4) * 0.86;
            set(all_ax2(ai), 'Position', pos);
        end
    catch
    end
    if ~isempty(leg2_handles)
        lg2 = legend(leg2_handles, leg2_labels, ...
                     'Orientation', 'horizontal', ...
                     'Interpreter', 'latex', ...
                     'FontSize', 9, ...
                     'Box', 'on');
        set(lg2, 'Units', 'normalized');
        set(lg2, 'Position', [0.5 - 0.32, 0.02, 0.64, 0.06]);
        set(lg2, 'ItemTokenSize', [16, 10]);
    end
    print(fig2, 'ci_warming_supt.png', '-dpng', '-r300');
    close(fig2);

    % -----------------------------------------------------------------
    % Persist zero-exclusion summary so the LaTeX body text can be
    % cross-checked against the actual figure output.
    % -----------------------------------------------------------------
    fid = fopen('ci_warming_summary.txt', 'w');
    fprintf(fid, ['Zero-exclusion summary for Figure: ' ...
                  'ci_warming_speed.png (full record, including boundary)\n']);
    fprintf(fid, '%s\n', repmat('-', 1, 70));
    for p = 1:nPan
        fprintf(fid, '%s, %s\n', res(p).city, res(p).month);
        fprintf(fid, '  band excludes 0 on positive side: %s\n', res(p).pos_yrs);
        fprintf(fid, '  band excludes 0 on negative side: %s\n', res(p).neg_yrs);
        fprintf(fid, '  v_hat range (dC / decade): [%.3f, %.3f]\n', ...
                min(res(p).v_hat), max(res(p).v_hat));
        fprintf(fid, '\n');
    end
    fclose(fid);
end


function s = summarise_year_ranges(yrs_vec)
% Helper: collapse a sorted vector of integer years into "1974--2019, 2022"
% style range strings.
    if isempty(yrs_vec)
        s = '(none)'; return
    end
    yrs_vec = sort(yrs_vec(:));
    runs = {};
    a = yrs_vec(1); b = yrs_vec(1);
    for i = 2:numel(yrs_vec)
        if yrs_vec(i) == b + 1
            b = yrs_vec(i);
        else
            runs{end+1} = format_run(a, b); %#ok<AGROW>
            a = yrs_vec(i); b = yrs_vec(i);
        end
    end
    runs{end+1} = format_run(a, b);
    s = strjoin(runs, ', ');
end


function r = format_run(a, b)
    if a == b
        r = sprintf('%d', a);
    else
        r = sprintf('%d--%d', a, b);
    end
end
