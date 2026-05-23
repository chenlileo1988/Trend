function [K_opt,h_opt]=gcv_k_h_selection(raw_data)
    [T, M] = size(raw_data);
    tau_grid = linspace(0, 1, T)';

    % --- 1. Define Search Grid ---
    % K candidates (must be odd to maintain harmonic pairs)
    K_candidates = [ 5, 7, 9 ]; 
    
    % h candidates (rescaled time [0,1])
    h_candidates = linspace(0.12, 0.26, 19); 
    
    
    % Matrix to store GCV scores
    GCV_scores = zeros(length(K_candidates), length(h_candidates)); 
    %fprintf('Performing GCV Grid Search...\n');
    % Pre-calculate tr(L_h) for each h to save time (it is independent of K)
    trace_L_h = zeros(1, length(h_candidates));
    for h_idx = 1:length(h_candidates)
        h = h_candidates(h_idx);
        tr_val = 0;
        for t = 1:T
            tau_0 = tau_grid(t);
            u = (tau_grid - tau_0) / h;
             % Epanechnikov kernel (matches manuscript Section 5.4 and select_params_gcv.m)
             w = 0.75 * (1 - u.^2); w(abs(u) > 1) = 0;
             % w=exp(-u.^2/2)/6.28^0.5;  % previously: Gaussian (deprecated for consistency)
            % Local Quadratic Design Matrix (T x 3)
            dt = (tau_grid - tau_0);
            Z = [ones(T, 1), dt];
            W = diag(w);
            
            % S matrix for this specific time point
            S = Z' * W * Z;
            
            % Self-influence (Leverage) L_tt:
            % Because dt(t)=0, L_tt = e1' * inv(S) * e1 * w(t)
            %if rcond(S) > 1e-15
                invS = inv(S);
                tr_val = tr_val + invS(1,1) * w(t);
            %else
            %    tr_val = tr_val + 1; % Penalty for numerical instability
            %end
        end
        trace_L_h(h_idx) = tr_val;
    end
    
    % --- 2. Main Grid Search ---
    for k_idx = 1:length(K_candidates)
        K = K_candidates(k_idx);       
        % Generate Discrete Orthonormal Basis (M x K)
        Phi = zeros(M, K);
        u_seasonal = (1:M)';
        Phi(:, 1) = 1 / sqrt(M); 
        for r = 1:((K-1)/2)
            Phi(:, 2*r)   = sqrt(2/M) * cos(2*pi*r*u_seasonal / M);
            Phi(:, 2*r+1) = sqrt(2/M) * sin(2*pi*r*u_seasonal / M);
        end
        % Projected Data (T x K)
        C_raw = raw_data * Phi; 
        for h_idx = 1:length(h_candidates)
            h = h_candidates(h_idx);            
            % Calculate Fitted Values for all coefficients at once
            A_hat = zeros(T, K);
            for t = 1:T
                tau_0 = tau_grid(t);
                u = (tau_grid - tau_0) / h;
                % Epanechnikov kernel (matches manuscript Section 5.4)
                w = 0.75 * (1 - u.^2); w(abs(u) > 1) = 0;
                % w=exp(-u.^2/2)/6.28^0.5;  % previously: Gaussian (deprecated)
                dt = (tau_grid - tau_0);
                Z = [ones(T, 1), dt, dt.^2];
                W = diag(w);                
                % Solve WLS for K columns
                theta = (Z' * W * Z) \ (Z' * W * C_raw);
                A_hat(t, :) = theta(1, :); % First row is the level 'a'
            end            
            % Reconstruction of the 2D surface (T x M)
            hat_mu = A_hat * Phi';            
            % MSE calculation on the full grid
            MSE  = sum(sum((raw_data - hat_mu).^2)) / ( T* M);             
            
            % df = K (seasonal) * tr(L_h) (temporal)
            df = K * trace_L_h(h_idx);            
            % GCV Formula
            denominator = (1 - (K / M)*(trace_L_h(h_idx)/T))^2;  
            %denominator = (1 - K / M)^2*(1-trace_L_h(h_idx)/T/h)^2;  
            %denominator = (1 - K / M)*(1-trace_L_h(h_idx)/T);  
            GCV_scores(k_idx, h_idx) = MSE  / denominator; 
        end
        %fprintf('  Evaluated K = %d\n', K);
    end
    % --- 3. Result Selection ---
    [min_val, lin_idx] = min(GCV_scores(:));
    [best_k_idx, best_h_idx] = ind2sub(size(GCV_scores), lin_idx);
    K_opt = K_candidates(best_k_idx);     
    h_opt = h_candidates(best_h_idx); 


end
