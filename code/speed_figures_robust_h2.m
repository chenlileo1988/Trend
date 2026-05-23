function speed_figures_robust_h2(all_data,cityname,countryname,monthseq,K,h,fig_num)

kf=(fig_num-1)*6;
% plot the top 2 subfigures:

for d=1:2
j=d+kf;
data_s=all_data(:,j);
cityname_s=cityname(j);
countryname_s=countryname(j);
%raw_data1 =reshape(all_data(:,j),12,124)';
%[K,h]=gcv_k_h_selection(raw_data1);
subplot(1,2,d);

    years = 1901:2024;
    months = 1:12;
    [N, ~] = size(years');
    M = 12;
    
    raw_data =reshape(data_s,12,124)';
    tau = linspace(0, 1, N)'; 

    %% 2. Setup Basis Functions (The "Predictors")
    % Number of basis functions
    s_eval = (1:M)';
    Phi = zeros(M, K); % 12 x K matrix
    Phi(:, 1) = 1;
    for r = 1:((K-1)/2)
        Phi(:, 2*r)     = sqrt(2/12) * cos(2*pi*r * s_eval / 12);
        Phi(:, 2*r+1)   = sqrt(2/12) * sin(2*pi*r * s_eval / 12);
    end
    
 %% 3. One-Step Estimation Loop
    % We solve the Weighted Least Squares (WLS) problem at each time point tau_0.
   
    eval_grid = tau; % Evaluate at every year
    n_eval = length(eval_grid);
    A_hat = zeros(n_eval, K); % Stores coefficients 'a' (Level)
    B_hat = zeros(n_eval, K); % Stores coefficients 'b' (Slope)
    % Pre-calculate Y_proj (N x K) outside the loop for speed
    Y_proj = raw_data * Phi;    
    for i = 1:n_eval
        tau_0 = eval_grid(i);       
        % 1. Compute Weights (N x 1 vector)
        u = (tau - tau_0) / h;
        weights = 0.75 * (1 - u.^2); % Epanechnikov
        weights(abs(u) > 1) = 0;       
        if sum(weights) < 2
            continue; 
        end       
       M_phi = Phi' * Phi;        
        % Calculate scalar moments of the weights
        diff_t = (tau - tau_0);           % (N x 1)
        w_diff = weights .* diff_t;       % (N x 1)       
        S_0 = sum(weights);               % Scalar
        S_1 = sum(w_diff);                % Scalar
        S_2 = sum(w_diff .* diff_t);      % Scalar
        % Block Matrix Construction
        LHS = [S_0 * M_phi,     S_1 * M_phi; ...
               S_1 * M_phi,     S_2 * M_phi];          
        % 3. Formulate the RHS (Vector)
        RHS_1 = Y_proj' * weights;        % (K x N) * (N x 1) -> (K x 1)
        RHS_2 = Y_proj' * w_diff;         % (K x N) * (N x 1) -> (K x 1)      
        RHS = [RHS_1; RHS_2];        
        % 4. Solve Linear System
        theta = LHS \ RHS;      
        % Extract a and b
        A_hat(i, :) = theta(1:K)';
        B_hat(i, :) = theta(K+1:end)';
    end
    
    %% 4. Reconstruct Surfaces
    % Trend Surface = A_hat * Phi'
    TrendSurface = A_hat * Phi';
    
    % Speed Surface = B_hat * Phi'
    % Remember to scale by N if you want per-year units
    M2=12;
    s_eval2 = (1:0.1:M2)';
    n3=length(s_eval2);
    Phi2 = zeros(n3, K); % 12 x K matrix
    Phi2(:, 1) = 1;
    for r = 1:((K-1)/2)
        Phi2(:, 2*r)     = sqrt(2/12) * cos(2*pi*r * s_eval2 / 12);
        Phi2(:, 2*r+1)   = sqrt(2/12) * sin(2*pi*r * s_eval2 / 12);
    end    
    SpeedSurface = (B_hat * Phi') / N;
    SpeedSurface2 = (B_hat * Phi2') / N;

    %% 5. Visualization (Same as before)
    surf(years,s_eval2, SpeedSurface2');
    shading interp; colormap jet; 
    title(strcat(cityname_s,' (',countryname_s,')'));
    set(gca,'YTick',1:12,'YtickLabel',monthseq);
    set(gca,'YLim',[0.96,12.04]);
    set(gca,'XLim',[1901,2024]);
    set(gca,'XTick',1900:20:2020);
    view(0, -90); 
    caxis([-0.08, 0.08]);  
    axis tight;
    h1=get(gca,'position');
    h1(1)=h1(1)-0.034;
    set(gca,'position',h1);
end
fig = gcf;
set(fig, 'Units', 'pixels');
pos = get(fig, 'Position');
set(fig, 'Position', [pos(1), pos(2), 1050, 415]);
set(fig, 'PaperPositionMode', 'auto');
fname=sprintf('surf_plot_speed_robust_h_p%d',(fig_num-1)*3+1);
print(fname, '-dpng', '-r200');

%% Plot middle 2 subfigures with colorbar legend: 
for d=1:2
j=d+2+kf;
data_s=all_data(:,j);
cityname_s=cityname(j);
countryname_s=countryname(j);
%raw_data1 =reshape(all_data(:,j),12,124)';
%[K,h]=gcv_k_h_selection(raw_data1);
subplot(1,2,d);

    years = 1901:2024;
    months = 1:12;
    [N, ~] = size(years');
    M = 12;
    
    raw_data =reshape(data_s,12,124)';
    tau = linspace(0, 1, N)'; 

    %% 2. Setup Basis Functions (The "Predictors")
    
    s_eval = (1:M)';
    Phi = zeros(M, K); % 12 x K matrix
    Phi(:, 1) = 1;
    for r = 1:((K-1)/2)
        Phi(:, 2*r)     = sqrt(2/12) * cos(2*pi*r * s_eval / 12);
        Phi(:, 2*r+1)   = sqrt(2/12) * sin(2*pi*r * s_eval / 12);
    end
    
 %% 3. One-Step Estimation Loop
    % We solve the Weighted Least Squares (WLS) problem at each time point tau_0.
   
    eval_grid = tau; % Evaluate at every year
    n_eval = length(eval_grid);
    A_hat = zeros(n_eval, K); % Stores coefficients 'a' (Level)
    B_hat = zeros(n_eval, K); % Stores coefficients 'b' (Slope)
    % Pre-calculate Y_proj (N x K) outside the loop for speed
    Y_proj = raw_data * Phi;    
    for i = 1:n_eval
        tau_0 = eval_grid(i);       
        % 1. Compute Weights (N x 1 vector)
        u = (tau - tau_0) / h;
        weights = 0.75 * (1 - u.^2); % Epanechnikov
        weights(abs(u) > 1) = 0;       
        if sum(weights) < 2
            continue; 
        end       
       M_phi = Phi' * Phi;        
        % Calculate scalar moments of the weights
        diff_t = (tau - tau_0);           % (N x 1)
        w_diff = weights .* diff_t;       % (N x 1)       
        S_0 = sum(weights);               % Scalar
        S_1 = sum(w_diff);                % Scalar
        S_2 = sum(w_diff .* diff_t);      % Scalar
        % Block Matrix Construction
        LHS = [S_0 * M_phi,     S_1 * M_phi; ...
               S_1 * M_phi,     S_2 * M_phi];          
        % 3. Formulate the RHS (Vector)
        RHS_1 = Y_proj' * weights;        % (K x N) * (N x 1) -> (K x 1)
        RHS_2 = Y_proj' * w_diff;         % (K x N) * (N x 1) -> (K x 1)      
        RHS = [RHS_1; RHS_2];        
        % 4. Solve Linear System
        theta = LHS \ RHS;      
        % Extract a and b
        A_hat(i, :) = theta(1:K)';
        B_hat(i, :) = theta(K+1:end)';
    end
    
    %% 4. Reconstruct Surfaces
    % Trend Surface = A_hat * Phi'
    TrendSurface = A_hat * Phi';
    
    % Speed Surface = B_hat * Phi'
    % Remember to scale by N if you want per-year units
    M2=12;
    s_eval2 = (1:0.1:M2)';
    n3=length(s_eval2);
    Phi2 = zeros(n3, K); % 12 x K matrix
    Phi2(:, 1) = 1;
    for r = 1:((K-1)/2)
        Phi2(:, 2*r)     = sqrt(2/12) * cos(2*pi*r * s_eval2 / 12);
        Phi2(:, 2*r+1)   = sqrt(2/12) * sin(2*pi*r * s_eval2 / 12);
    end    
    SpeedSurface = (B_hat * Phi') / N;
    SpeedSurface2 = (B_hat * Phi2') / N;

    %% 5. Visualization (Same as before)
    surf(years,s_eval2, SpeedSurface2');
    shading interp; colormap jet; 
    title(strcat(cityname_s,' (',countryname_s,')'));
    set(gca,'YTick',1:12,'YtickLabel',monthseq);
    set(gca,'YLim',[0.96,12.04]);
    set(gca,'XLim',[1901,2024]);
    set(gca,'XTick',1900:20:2020); 
    view(0, -90); 
    caxis([-0.08, 0.08]);  
    axis tight;
    h1=get(gca,'position');
    h1(1)=h1(1)-0.034;
    set(gca,'position',h1);

end
colorbar('Position',[0.925,0.1,0.02,0.85]); 
fig = gcf;
set(fig, 'Units', 'pixels');
pos = get(fig, 'Position');
set(fig, 'Position', [pos(1), pos(2), 1050, 415]);
set(fig, 'PaperPositionMode', 'auto');
fname=sprintf('surf_plot_speed_robust_h_p%d',(fig_num-1)*3+2);
print(fname, '-dpng', '-r200');

% plot the bottom 2 subfigures:
for d=1:2
j=d+4+kf;
data_s=all_data(:,j);
cityname_s=cityname(j);
countryname_s=countryname(j);
%raw_data1 =reshape(all_data(:,j),12,124)';
%[K,h]=gcv_k_h_selection(raw_data1);
subplot(1,2,d);

    years = 1901:2024;
    months = 1:12;
    [N, ~] = size(years');
    M = 12;
    
    raw_data =reshape(data_s,12,124)';
    tau = linspace(0, 1, N)'; 

    %% 2. Setup Basis Functions (The "Predictors")
  
    s_eval = (1:M)';
    Phi = zeros(M, K); % 12 x K matrix
    Phi(:, 1) = 1;
    for r = 1:((K-1)/2)
        Phi(:, 2*r)     = sqrt(2/12) * cos(2*pi*r * s_eval / 12);
        Phi(:, 2*r+1)   = sqrt(2/12) * sin(2*pi*r * s_eval / 12);
    end
    
 %% 3. One-Step Estimation Loop
    % We solve the Weighted Least Squares (WLS) problem at each time point tau_0.
    
    eval_grid = tau; % Evaluate at every year
    n_eval = length(eval_grid);
    A_hat = zeros(n_eval, K); % Stores coefficients 'a' (Level)
    B_hat = zeros(n_eval, K); % Stores coefficients 'b' (Slope)
    % Pre-calculate Y_proj (N x K) outside the loop for speed
    Y_proj = raw_data * Phi;    
    for i = 1:n_eval
        tau_0 = eval_grid(i);       
        % 1. Compute Weights (N x 1 vector)
        u = (tau - tau_0) / h;
        weights = 0.75 * (1 - u.^2); % Epanechnikov
        weights(abs(u) > 1) = 0;       
        if sum(weights) < 2
            continue; 
        end       
       M_phi = Phi' * Phi;        
        % Calculate scalar moments of the weights
        diff_t = (tau - tau_0);           % (N x 1)
        w_diff = weights .* diff_t;       % (N x 1)       
        S_0 = sum(weights);               % Scalar
        S_1 = sum(w_diff);                % Scalar
        S_2 = sum(w_diff .* diff_t);      % Scalar
        % Block Matrix Construction
        LHS = [S_0 * M_phi,     S_1 * M_phi; ...
               S_1 * M_phi,     S_2 * M_phi];          
        % 3. Formulate the RHS (Vector)
        RHS_1 = Y_proj' * weights;        % (K x N) * (N x 1) -> (K x 1)
        RHS_2 = Y_proj' * w_diff;         % (K x N) * (N x 1) -> (K x 1)      
        RHS = [RHS_1; RHS_2];        
        % 4. Solve Linear System
        theta = LHS \ RHS;      
        % Extract a and b
        A_hat(i, :) = theta(1:K)';
        B_hat(i, :) = theta(K+1:end)';
    end
    
    %% 4. Reconstruct Surfaces
    % Trend Surface = A_hat * Phi'
    TrendSurface = A_hat * Phi';
    
    % Speed Surface = B_hat * Phi'
    % Remember to scale by N if you want per-year units
    M2=12;
    s_eval2 = (1:0.1:M2)';
    n3=length(s_eval2);
    Phi2 = zeros(n3, K); % 12 x K matrix
    Phi2(:, 1) = 1;
    for r = 1:((K-1)/2)
        Phi2(:, 2*r)     = sqrt(2/12) * cos(2*pi*r * s_eval2 / 12);
        Phi2(:, 2*r+1)   = sqrt(2/12) * sin(2*pi*r * s_eval2 / 12);
    end    
    SpeedSurface = (B_hat * Phi') / N;
    SpeedSurface2 = (B_hat * Phi2') / N;

    %% 5. Visualization (Same as before)
 
    surf(years,s_eval2, SpeedSurface2');
    shading interp; colormap jet; 
    title(strcat(cityname_s,' (',countryname_s,')'));
    set(gca,'YTick',1:12,'YtickLabel',monthseq);
    set(gca,'YLim',[0.96,12.04]);
    set(gca,'XLim',[1901,2024]);
    set(gca,'XTick',1900:20:2020);
    %set(gca,'XLim',[1900.0,2024]);
    view(0, -90); 
    caxis([-0.08, 0.08]);  
    axis tight;
    h1=get(gca,'position');
    h1(1)=h1(1)-0.034;
    set(gca,'position',h1);

end
fig = gcf;
set(fig, 'Units', 'pixels');
pos = get(fig, 'Position');
set(fig, 'Position', [pos(1), pos(2), 1050, 415]);
set(fig, 'PaperPositionMode', 'auto');
fname=sprintf('surf_plot_speed_robust_h_p%d',(fig_num-1)*3+3);
print(fname, '-dpng', '-r200');  


end