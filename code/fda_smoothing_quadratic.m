
function [TrendSurface,SpeedSurface,TrendSurface2,SpeedSurface2,A_hat]=fda_smoothing_quadratic(raw_data,K,h,n_eval2)
    [N,M]=size(raw_data); 
    tau = linspace(0, 1, N)'; 
    % Setup Basis Functions (The "Predictors")   
    s_eval = (1:M)';
    Phi = zeros(M, K); % 12 x K matrix
    Phi(:, 1) = 1/12^0.5;
    for r = 1:((K-1)/2)
        Phi(:, 2*r)     = sqrt(2/12) * cos(2*pi*r * s_eval / 12);
        Phi(:, 2*r+1)   = sqrt(2/12) * sin(2*pi*r * s_eval / 12);
    end
    eval_grid = tau; % Evaluate at every year
    n_eval = length(eval_grid);
    A_hat = zeros(n_eval, K); % Stores coefficients 'a' (Level)
    B_hat = zeros(n_eval, K); % Stores coefficients 'b' (Slope/Speed)
    C_hat = zeros(n_eval, K); % Stores coefficients 'c' (Curvature - Nuisance)
    Y_proj = raw_data * Phi;    
    M_phi = Phi' * Phi; % Should be Identity if basis is orthonormal
    for i = 1:n_eval
        tau_0 = eval_grid(i);       
        diff_t = (tau - tau_0);           % (N x 1)
        % 1. Compute Kernel Weights
        u = diff_t / h;
        %weights = exp(-u.^2/2)/6.28^0.5; 
        weights = 0.75 * (1 - u.^2); % Epanechnikov
        weights(abs(u) > 1) = 0;       
        % For quadratic, we need at least 3 distinct points in the window
        if sum(weights > 0) < 5
            continue; 
        end       
        % 2. Compute Scalar Moments (S0 to S4)
        % w_diff_k = weights .* (tau - tau_0)^k
        w_diff1 = weights .* diff_t;
        w_diff2 = w_diff1 .* diff_t;
        w_diff3 = w_diff2 .* diff_t;
        w_diff4 = w_diff3 .* diff_t;
        S_0 = sum(weights);
        S_1 = sum(w_diff1);
        S_2 = sum(w_diff2);
        S_3 = sum(w_diff3);
        S_4 = sum(w_diff4);
        % 3. Construct Block LHS Matrix (3K x 3K)
        % Structure: [S0 S1 S2; S1 S2 S3; S2 S3 S4] \otimes M_phi
        LHS = [S_0 * M_phi, S_1 * M_phi, S_2 * M_phi; ...
               S_1 * M_phi, S_2 * M_phi, S_3 * M_phi; ...
               S_2 * M_phi, S_3 * M_phi, S_4 * M_phi];      
        % 4. Construct Block RHS Vector (3K x 1)
        RHS_1 = Y_proj' * weights;        % sum(w * y)
        RHS_2 = Y_proj' * w_diff1;        % sum(w * (t-t0) * y)
        RHS_3 = Y_proj' * w_diff2;        % sum(w * (t-t0)^2 * y)
        RHS = [RHS_1; RHS_2; RHS_3];       
        % 5. Solve the system
        theta = LHS \ RHS;       
        % 6. Extract Coefficients
        A_hat(i, :) = theta(1:K)';          % Level (a)
        B_hat(i, :) = theta(K+1:2*K)';      % Slope (b) -> Warming Speed
        C_hat(i, :) = theta(2*K+1:end)';    % Curvature (c)
    end
    % Reconstruct Surfaces  
    TrendSurface = A_hat * Phi';
    SpeedSurface = (B_hat * Phi') / N;
    % Reconstruct Surfaces 
    M2=12;
    s_eval2 = linspace(1,M2,n_eval2)';
    n3=length(s_eval2);
    Phi2 = zeros(n3, K); % 12 x K matrix
    Phi2(:, 1) = 1/12^0.5;
    for r = 1:((K-1)/2)
        Phi2(:, 2*r)     = sqrt(2/12) * cos(2*pi*r * s_eval2 / 12);
        Phi2(:, 2*r+1)   = sqrt(2/12) * sin(2*pi*r * s_eval2 / 12);
    end    
    TrendSurface2 = A_hat * Phi2';
    SpeedSurface2 = (B_hat * Phi2') / N;
end

