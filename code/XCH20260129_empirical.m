
monthseq={'JAN','FEB','MAR','APR','MAY','JUN','JUL','AUG','SEP','OCT','NOV','DEC'};
yearseq=(1901:2024)';
timeseq=linspace(1901,2025,1488);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%     Data import           %%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

countryname1='Germany';
fname=strcat('scountries_updated/',countryname1,'.xlsx');
data1=xlsread(char(fname),'C4:BEH4')'; 
[~,cityname1]=xlsread(char(fname),'B4:B4');  

countryname2='Ukraine';
fname=strcat('scountries_updated/',countryname2,'.xlsx');
data2=xlsread(char(fname),'C13:BEH13')'; 
[~,cityname2]=xlsread(char(fname),'B13:B13');  

countryname3='Russia';
fname=strcat('scountries_updated/',countryname3,'.xlsx');
data3=xlsread(char(fname),'C49:BEH49')'; 
[~,cityname3]=xlsread(char(fname),'B49:B49');  
 
countryname4='Denmark';
fname=strcat('scountries_updated/',countryname4,'.xlsx');
data4=xlsread(char(fname),'C2:BEH2')'; 
[~,cityname4]=xlsread(char(fname),'B2:B2');  

countryname5='Sweden';
fname=strcat('scountries_updated/',countryname5,'.xlsx');
data5=xlsread(char(fname),'C16:BEH16')'; 
[~,cityname5]=xlsread(char(fname),'B16:B16');  

countryname6='France';
fname=strcat('scountries_updated/',countryname6,'.xlsx');
data6=xlsread(char(fname),'C14:BEH14')'; 
[~,cityname6]=xlsread(char(fname),'B14:B14');  

countryname7='UK';
fname=strcat('scountries_updated/',countryname7,'.xlsx');
data7=xlsread(char(fname),'C2:BEH2')'; 
[~,cityname7]=xlsread(char(fname),'B2:B2');  

countryname8='Australia';
fname=strcat('scountries_updated/',countryname8,'.xlsx');
data8=xlsread(char(fname),'C3:BEH3')'; 
[~,cityname8]=xlsread(char(fname),'B3:B3');  

countryname9='Chile';
fname=strcat('scountries_updated/',countryname9,'.xlsx');
data9=xlsread(char(fname),'C12:BEH12')'; 
[~,cityname9]=xlsread(char(fname),'B12:B12');  

countryname10='New zealand';
fname=strcat('scountries_updated/',countryname10,'.xlsx');
data10=xlsread(char(fname),'C14:BEH14')'; 
[~,cityname10]=xlsread(char(fname),'B14:B14');  

countryname11='Japan';
fname=strcat('scountries_updated/',countryname11,'.xlsx');
data11=xlsread(char(fname),'C41:BEH41')'; 
[~,cityname11]=xlsread(char(fname),'B41:B41'); 
 
countryname12='Korea';
fname=strcat('scountries_updated/',countryname12,'.xlsx');
data12=xlsread(char(fname),'C14:BEH14')'; 
[~,cityname12]=xlsread(char(fname),'B14:B14');  

countryname13='Egypt';
fname=strcat('scountries_updated/',countryname13,'.xlsx');
data13=xlsread(char(fname),'C7:BEH7')'; 
[~,cityname13]=xlsread(char(fname),'B7:B7');  

countryname14='USA';
fname=strcat('scountries_updated/',countryname14,'.xlsx');
data14=xlsread(char(fname),'C10:BEH10')'; 
[~,cityname14]=xlsread(char(fname),'B10:B10'); 

countryname15='China';
fname=strcat('scountries_updated/',countryname15,'.xlsx');
data15=xlsread(char(fname),'C3:BEH3')'; 
[~,cityname15]=xlsread(char(fname),'B3:B3');  

countryname16='Canada';
fname=strcat('scountries_updated/',countryname16,'.xlsx');
data16=xlsread(char(fname),'C14:BEH14')'; 
[~,cityname16]=xlsread(char(fname),'B14:B14');  

countryname17='India';
fname=strcat('scountries_updated/',countryname17,'.xlsx');
data17=xlsread(char(fname),'C3:BEH3')'; 
[~,cityname17]=xlsread(char(fname),'B3:B3');  

countryname18='Indonesia';
fname=strcat('scountries_updated/',countryname18,'.xlsx');
data18=xlsread(char(fname),'C6:BEH6')'; 
[~,cityname18]=xlsread(char(fname),'B6:B6');  

all_data=[data1,data2,data3,data4,data5,data6,data7,data8,data9,data10,data11,data12,data13,data14,data15,data16,data17,data18];
countryname={countryname1,countryname2,countryname3,countryname4,countryname5,countryname6,countryname7,countryname8,countryname9,countryname10,countryname11,countryname12,countryname13,countryname14,countryname15,countryname16,countryname17,countryname18};
cityname=[cityname1,cityname2,cityname3,cityname4,cityname5,cityname6,cityname7,cityname8,cityname9,cityname10,cityname11,cityname12,cityname13,cityname14,cityname15,cityname16,cityname17,cityname18];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% - - -   Empirical results   - - - - %%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Generate Table 1  %%%%%%%%
Temp_diff=zeros(18,12);
for kc=1:18
    y=all_data(:,kc);
    y1=y(1:120);
    y2=y(1369:1488);
    y1_m=reshape(y1,12,10);
    y2_m=reshape(y2,12,10);
    Temp_diff(kc,:)=(mean(y2_m,2)-mean(y1_m,2))';
end
round(Temp_diff,2)
%%% End of Table 1 %%%%%%

%% Generate Figure 1 %%%%%
timeseq=linspace(1901,2025,1488);

subplot(2,1,1);
plot(timeseq,data4);
xlim([1900,2025.9]);
ylim([min(data4)-5,max(data4)+5]);
ylabel('Temperature (^oC)');
title(strcat(cityname4,' (',countryname4,')'));

subplot(2,1,2);
plot(timeseq,data8);
xlim([1900,2025.9]);
ylim([min(data8)-5,max(data8)+5]);
ylabel('Temperature (^oC)');
title(strcat(cityname8,' (',countryname8,')'));

fig = gcf;
set(fig, 'Units', 'pixels');
pos = get(fig, 'Position');
set(fig, 'Position', [pos(1), pos(2), 1050, 415]);
set(fig, 'PaperPositionMode', 'auto');
print('ts_plot1516', '-dpng', '-r200');
%%% End of Figure 1  %%%%

%% Generate Figure 2: 3d plot
subplot(1,2,1)
j=4;
y1=all_data(:,j);
y2=reshape(y1,12,124)';
ymax=max(y1)+1.5;
ymin=min(y1)-1.5 

f=surf(1:12,yearseq,y2);
xlabel('Month');
ylabel('Year');
zlabel('Temperature');
title(strcat(cityname4,' (',countryname4,')'));
axis([0,13,1900,2025,ymin,ymax])
v = [4 -7 7];
[caz,cel] = view(v);
colormap jet(50);
set(gca,'xtick',1:2:12); 
set(gca,'xticklabel',monthseq(1:2:12));
set(gca,'ytick',1900:20:2020); 
set(gca,'ztick',-5:5:25); 
h1=get(gca,'position');
h1(1)=h1(1)-0.034;
set(gca,'position',h1); 

subplot(1,2,2)
j=8;
y1=all_data(:,j);
y2=reshape(y1,12,124)';
ymax=max(y1)+1.5;
ymin=min(y1)-1.5 

f=surf(1:12,yearseq,y2);
xlabel('Month');
ylabel('Year');
zlabel('Temperature');
title(strcat(cityname8,' (',countryname8,')'));
axis([0,13,1900,2025,ymin,ymax])
v = [4 -7 7];
[caz,cel] = view(v);
colormap jet(50);
set(gca,'xtick',1:2:12); 
set(gca,'xticklabel',monthseq(1:2:12));
set(gca,'ytick',1900:20:2020); 
set(gca,'ztick',-5:5:25); 
h1=get(gca,'position');
h1(1)=h1(1)-0.034;
set(gca,'position',h1); 

colorbar('Position',[0.95,0.1,0.02,0.8]);

fig = gcf;
set(fig, 'Units', 'pixels');
pos = get(fig, 'Position');
set(fig, 'Position', [pos(1), pos(2), 1050, 415]);
set(fig, 'PaperPositionMode', 'auto');
print('surf_3d_plot1516', '-dpng', '-r200');
%%% End of Figure 2 %%%%

%%% Generate Figure 3  %%%
K=7;

years = 1901:2024;
months = 1:12;
[N, ~] = size(years');
M = 12;
tau = linspace(0, 1, N)'; 
% Setup Basis Functions (The "Predictors")   
s_eval = (1:M)';
Phi = zeros(M, K); % 12 x K matrix
Phi(:, 1) = 1;
for r = 1:((K-1)/2)
    Phi(:, 2*r)     = sqrt(2/12) * cos(2*pi*r * s_eval / 12);
    Phi(:, 2*r+1)   = sqrt(2/12) * sin(2*pi*r * s_eval / 12);
end

j=1;  %% Select Berlin
data_s=all_data(:,j);
cityname_s=cityname(j);
countryname_s=countryname(j);
raw_data =reshape(data_s,12,124)';
h=gcv_kfixed_h_selection(raw_data);
    eval_grid = tau; % Evaluate at every year
    n_eval = length(eval_grid);
    A_hat = zeros(n_eval, K); % Stores coefficients 'a' (Level)
    B_hat = zeros(n_eval, K); % Stores coefficients 'b' (Slope)
    Y_proj = raw_data * Phi;    
     
    for i = 1:n_eval
        tau_0 = eval_grid(i);       
        u = (tau - tau_0) / h;
        weights = 0.75 * (1 - u.^2); % Epanechnikov
        weights(abs(u) > 1) = 0;       
        if sum(weights) < 2
            continue; 
        end       
        M_phi = Phi' * Phi;        
        diff_t = (tau - tau_0);           % (N x 1)
        w_diff = weights .* diff_t;       % (N x 1)       
        S_0 = sum(weights);               % Scalar
        S_1 = sum(w_diff);                % Scalar
        S_2 = sum(w_diff .* diff_t);      % Scalar 
        LHS = [S_0 * M_phi,     S_1 * M_phi; ...
               S_1 * M_phi,     S_2 * M_phi];      
        RHS_1 = Y_proj' * weights;        % (K x N) * (N x 1) -> (K x 1)
        RHS_2 = Y_proj' * w_diff;         % (K x N) * (N x 1) -> (K x 1)      
        RHS = [RHS_1; RHS_2];       
        theta = LHS \ RHS;       
        A_hat(i, :) = theta(1:K)';
        B_hat(i, :) = theta(K+1:end)';
    end
    TrendSurface = A_hat * Phi';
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
    TrendSurface2 = A_hat * Phi2';
    SpeedSurface2 = (B_hat * Phi2') / N; 
    
subplot(2,2,1);
surf(s_eval2,years, TrendSurface2);
shading interp; colormap jet; 
title(strcat('(a) Fitted temperature surface (',cityname_s,')'));
xlabel('Month');
ylabel('Year');
zlabel('Temperature (^oC)');
set(gca,'XTick',1:2:12,'XtickLabel',monthseq(1:2:12));
set(gca,'XLim',[0.96,12.04]);
set(gca,'YLim',[1900,2024]);
set(gca,'YTick',1900:20:2020);  
v = [4 -7 7];
[caz,cel] = view(v);
axis tight;
h1=get(gca,'position');
h1(1)=h1(1)-0.034;
set(gca,'position',h1);
colorbar('Position',[0.475,0.6,0.01,0.225]); 

subplot(2,2,2);
s1=60;
s2=124;
plot(s_eval2,TrendSurface2(s1,:),'-b','LineWidth',2); 
hold on;
%plot(1:12,mean(raw_data(49:51,:)),'ob');
%plot(1:12,mean(raw_data(120:124,:)),'*r');
title(strcat('(b) Fitted temperature curves in 1960 and 2024 (',cityname_s,')'));
plot(s_eval2,TrendSurface2(s2,:),'--r','LineWidth',2);
set(gca,'XLim',[0.8,12.2]);
set(gca,'YLim',[min(TrendSurface2(s1,:))-2,max(TrendSurface2(s2,:))+2]);
set(gca,'XTick',1:12);
set(gca,'XtickLabel',monthseq);
ylabel('Temperature (^oC)');
xlabel('Month');
hold off;
legend('Fitted curve in 1960','Fitted curve in 2024','Location','south');

subplot(2,2,3);   
boxplot([TrendSurface2(s1,:)',TrendSurface2(s2,:)'])
ylabel('Temperature (^oC)');
title(strcat('(c) Box-plot of fitted temperature curves in 1960 and 2024 (',cityname_s,')'));
xlabel('Year');
set(gca,'XtickLabel',[s1,s2]+1900);

subplot(2,2,4);
%plot(s_eval2,-mean(TrendSurface2(47:53,:))+mean(TrendSurface2(120:124,:)),'--r');
plot(s_eval2,TrendSurface2(s2,:)-TrendSurface2(s1,:),'-r','LineWidth',2);
set(gca,'XLim',[0.8,12.2]);
set(gca,'XTick',1:12);
set(gca,'XtickLabel',monthseq);
title(strcat('(d) Temperature increments from 1960 to 2024 (',cityname_s,')'));
ylabel('Temperature Change (^oC)');
xlabel('Month');
%legend('Temperature increments from 1960 to 2024','Location','northeast');
fig = gcf;

set(fig, 'Units', 'pixels');
pos = get(fig, 'Position');
set(fig, 'Position', [pos(1), pos(2), 1200, 950]);
set(fig, 'PaperPositionMode', 'auto');
print('fitted_berlin', '-dpng', '-r200');

%% End of Figure 3 %%%

% Generate figure 4 for the paper
monthseq = {'JAN','FEB','MAR','APR','MAY','JUN','JUL','AUG','SEP','OCT','NOV','DEC'};
yearseq = 1901:2024;
n_eval2 = 100;
s_eval2 = linspace(1, 12, n_eval2)';
years_to_plot = [1930, 1970, 2000, 2024];
year_indices = years_to_plot - 1900;
K = 9;
h = 0.187;

% Load data
disp('Loading data...');
fname_berlin = 'scountries_updated/Germany.xlsx';
data_berlin = xlsread(fname_berlin, 'C4:BEH4')';
raw_berlin = reshape(data_berlin, 12, 124)';

fname_cairo = 'scountries_updated/Egypt.xlsx';
data_cairo = xlsread(fname_cairo, 'C7:BEH7')';
raw_cairo = reshape(data_cairo, 12, 124)';

fname_beijing = 'scountries_updated/China.xlsx';
data_beijing = xlsread(fname_beijing, 'C3:BEH3')';
raw_beijing = reshape(data_beijing, 12, 124)';

disp('Estimating trend surfaces...');
[~, ~, TrendSurface_berlin, SpeedSurface_berlin] = fda_smoothing_quadratic(raw_berlin, K, h, n_eval2);
disp('Berlin done');
[~, ~, TrendSurface_cairo, SpeedSurface_cairo] = fda_smoothing_quadratic(raw_cairo, K, h, n_eval2);
disp('Cairo done');
[~, ~, TrendSurface_beijing, SpeedSurface_beijing] = fda_smoothing_quadratic(raw_beijing, K, h, n_eval2);
disp('Beijing done');

% Figure 1: Seasonal curves -- 3x1 stacked layout (one city per row).

disp('Creating seasonal curves figure (3x1 layout)...');
fig1 = figure('Visible', 'on', 'Color', 'w', ...
              'Units', 'inches', 'Position', [1, 1, 7.0, 9.6], ...
              'PaperPositionMode', 'auto');

% Curated qualitative palette (4 perceptually-distinct colours).
palette = [ 0.10, 0.30, 0.70;   % deep blue   (1930)
            0.20, 0.65, 0.40;   % green       (1970)
            0.95, 0.55, 0.10;   % amber       (2000)
            0.80, 0.15, 0.20 ]; % crimson     (2024)

month_labels = {'Jan','Feb','Mar','Apr','May','Jun', ...
                'Jul','Aug','Sep','Oct','Nov','Dec'};
legend_cell  = arrayfun(@(y) sprintf('%d', y), years_to_plot, ...
                        'UniformOutput', false);

panel_data   = {TrendSurface_berlin,  TrendSurface_cairo,  TrendSurface_beijing};
panel_titles = {'Berlin (Germany)',   'Cairo (Egypt)',     'Beijing (China)'};

ax_handles = zeros(1, 3);
for p = 1:3
    ax = subplot(3, 1, p);
    ax_handles(p) = ax;
    hold(ax, 'on'); box(ax, 'on');
    set(ax, 'FontName', 'Helvetica', 'FontSize', 11, ...
            'LineWidth', 0.8, 'TickDir', 'out', ...
            'XGrid', 'on', 'YGrid', 'on', ...
            'GridColor', [0.85 0.85 0.85], 'GridAlpha', 0.6, ...
            'Layer', 'top');

    h_lines = zeros(1, 4);
    for i = 1:4
        idx = year_indices(i);
        h_lines(i) = plot(ax, s_eval2, panel_data{p}(idx, :), '-', ...
                          'Color', palette(i,:), 'LineWidth', 1.8);
    end

    set(ax, 'XLim', [0.8, 12.2], 'XTick', 1:12, ...
            'XTickLabel', month_labels, 'XTickLabelRotation', 0);
    ylabel(ax, 'Temperature (\circC)', 'FontSize', 11);
    title(ax, panel_titles{p}, 'FontSize', 12, 'FontWeight', 'bold');

    % X-label only on the bottom panel; clean look on top two.
    if p == 3
        xlabel(ax, 'Month', 'FontSize', 11);
    else
        xlabel(ax, '');
    end

    % Single legend on the top panel; placed inside in a quiet corner.
    if p == 1
        lgd = legend(h_lines, legend_cell, 'Location', 'northwest', ...
                     'Orientation', 'horizontal', 'FontSize', 10, ...
                     'Box', 'off');
        set(lgd, 'Color', 'none');
    end
end

panel_h     = 0.245;   % height of each panel
panel_gap   = 0.055;   % vertical gap between panels
panel_left  = 0.11;
panel_width = 0.84;
panel_bot   = [0.07, 0.07 + panel_h + panel_gap, ...
               0.07 + 2*(panel_h + panel_gap)];
for p = 1:3
    set(ax_handles(p), 'Position', ...
        [panel_left, panel_bot(4 - p), panel_width, panel_h]);
end

print('seasonal_curves.png', '-dpng', '-r300');
%%% End of Figure 4  %%%%


%%% Generate Figure 5 %%%
    rng(20260507, 'twister');

    % ---------------- parameters ----------------
    M       = 12;
    K_eval  = 9;
    h_eval  = 0.187;
    B_fig   = 1000;
    b_block = 10;

    % Fourier basis
    Phi_full = build_fourier_basis(M, K_eval);

    % ---------------- load data ----------------
    fprintf('Loading Berlin data from Germany.xlsx ...\n');
    X_berlin = load_city('scountries_updated/Germany.xlsx', 'Berlin');  %load_berlin();

    fprintf('Loading Beijing data from China.xlsx ...\n');
    X_beijing = load_city('scountries_updated/China.xlsx', 'Beijing');   % load_beijing();

    fprintf('Producing figures ...\n');

    make_figures( ...
        X_berlin, ...
        X_beijing, ...
        K_eval, ...
        h_eval, ...
        B_fig, ...
        Phi_full(:,1:K_eval), ...
        b_block);

 %%% End of Generate Figure 5 %%%


%%% Generate Figure 6-8 
K_rec=(1:18);
h_rec=(1:18);
for j=1:18
    fprintf('Assessing %d/18 %s ... \n',j,cityname{j});
raw_data =reshape(all_data(:,j),12,124)';
[K_rec(j),h_rec(j)]=gcv_k_h_selection(raw_data);
h_rec(j)=gcv_kfixed_h_selection(raw_data);
end
median(h_rec)
mean(h_rec)

n_eval2=200;
s_eval2 = linspace(1,12,n_eval2)';
K=7;
h=median(h_rec)*1.35


fig_num=1;
speed_figures(all_data,cityname,countryname,monthseq,K,h,fig_num)
fig_num=2;
speed_figures(all_data,cityname,countryname,monthseq,K,h,fig_num)
fig_num=3;
speed_figures(all_data,cityname,countryname,monthseq,K,h,fig_num)

%% Figure 9 robust check for a different h
K=7;
h2=0.2;
fig_num=1;
speed_figures_robust_h2(all_data,cityname,countryname,monthseq,K,h2,fig_num)
fig_num=2;
speed_figures_robust_h2(all_data,cityname,countryname,monthseq,K,h2,fig_num)
fig_num=3;
speed_figures_robust_h2(all_data,cityname,countryname,monthseq,K,h2,fig_num)

K2=9;
h=median(h_rec)*1.35
fig_num=1;
speed_figures_robust_k2(all_data,cityname,countryname,monthseq,K2,h,fig_num)
fig_num=2;
speed_figures_robust_k2(all_data,cityname,countryname,monthseq,K2,h,fig_num)
fig_num=3;
speed_figures_robust_k2(all_data,cityname,countryname,monthseq,K2,h,fig_num)




















kf=0; % To produce first 6 subfigures in one figure

for d=1:6
j=d+kf;
data_s=all_data(:,j);
cityname_s=cityname(j);
countryname_s=countryname(j);
[TrendSurface,SpeedSurface,TrendSurface2,SpeedSurface2,Ahat]=fda_smoothing_quadratic(raw_data,K2,h2,n_eval2);
     
    % Visualization  
    subplot(3,2,d);
    startyear=25;
    surf(yearseq(startyear:124),s_eval2, SpeedSurface2(startyear:124,:)');
    shading interp; colormap jet; 
    title(strcat(cityname_s,' (',countryname_s,')'));
    set(gca,'YTick',1:12,'YtickLabel',monthseq);
    set(gca,'YLim',[0.96,12.04]);
    axis tight;
    set(gca,'XLim',[1925,2024]);
    set(gca,'XTick',1900:20:2020);
    view(0, -90); 
    caxis([-0.10, 0.10]);      
    h1=get(gca,'position');
    h1(1)=h1(1)-0.034;
    set(gca,'position',h1);
end
fig = gcf;
set(fig, 'Units', 'pixels');
pos = get(fig, 'Position');
set(fig, 'Position', [pos(1), pos(2), 1550, 815]);
set(fig, 'PaperPositionMode', 'auto');




























































% Plot fitted surfaces and compare 1960 vs 2024
j=3;
data_s=all_data(:,j);
cityname_s=cityname(j);
countryname_s=countryname(j);
raw_data =reshape(data_s,12,124)';
[K,h]=gcv_k_h_selection(raw_data);
K2=9;
h2=0.2;
[TrendSurface,SpeedSurface,TrendSurface2,SpeedSurface2,A_hat]=fda_smoothing_quadratic(raw_data,K2,h2,n_eval2);
  
    subplot(2,2,1);
    surf(s_eval2,yearseq, TrendSurface2);
    shading interp; colormap jet; 
    title(strcat('(a) Fitted temperature surface (',cityname_s,')'));
    xlabel('Month');
    ylabel('Year');
    zlabel('Temperature (^oC)');
    set(gca,'XTick',1:2:12,'XtickLabel',monthseq(1:2:12));
    set(gca,'XLim',[0.96,12.04]);
    set(gca,'YLim',[1900,2024]);
    set(gca,'YTick',1900:20:2020);  
    v = [4 -7 7];
    [caz,cel] = view(v);
    axis tight;
    h1=get(gca,'position');
    h1(1)=h1(1)-0.034;
    set(gca,'position',h1);
    colorbar('Position',[0.475,0.6,0.01,0.225]); 
 %%   
   subplot(2,2,2);
   s1=60;
   s2=124;
   plot(s_eval2,TrendSurface2(s1,:),'-b','LineWidth',2); 
   hold on;
   %plot(1:12,mean(raw_data(49:51,:)),'ob');
   %plot(1:12,mean(raw_data(120:124,:)),'*r');
   title(strcat('(b) Fitted temperature curves in 1960 and 2024 (',cityname_s,')'));
   plot(s_eval2,TrendSurface2(s2,:),'--r','LineWidth',2);
   set(gca,'XLim',[0.8,12.2]);
   set(gca,'YLim',[min(TrendSurface2(s1,:))-2,max(TrendSurface2(s2,:))+2]);
   set(gca,'XTick',1:12);
   set(gca,'XtickLabel',monthseq);
   ylabel('Temperature (^oC)');
   xlabel('Month');
   hold off;
   legend('Fitted curve in 1960','Fitted curve in 2024','Location','best');
  
   subplot(2,2,3);   
   boxplot([TrendSurface2(s1,:)',TrendSurface2(s2,:)'])
   ylabel('Temperature (^oC)');
   title(strcat('(c) Box-plot of fitted temperature curves in 1960 and 2024 (',cityname_s,')'));
   xlabel('Year');
   set(gca,'XtickLabel',[s1,s2]+1900);
   
   subplot(2,2,4);
   %plot(s_eval2,-mean(TrendSurface2(47:53,:))+mean(TrendSurface2(120:124,:)),'--r');
   plot(s_eval2,TrendSurface2(s2,:)-TrendSurface2(s1,:),'-r','LineWidth',2);
   set(gca,'XLim',[0.8,12.2]);
   set(gca,'XTick',1:12);
   set(gca,'XtickLabel',monthseq);
   title(strcat('(d) Temperature increments from 1960 to 2024 (',cityname_s,')'));
   ylabel('Temperature Change (^oC)');
   xlabel('Month');
   %legend('Temperature increments from 1960 to 2024','Location','northeast');
   fig = gcf;
   set(fig, 'Units', 'pixels');
   pos = get(fig, 'Position');
   set(fig, 'Position', [pos(1), pos(2), 1100, 850]);
   set(fig, 'PaperPositionMode', 'auto');
  %print('fitted_berlin', '-dpng', '-r200');
 %%
 %%
  subplot(1,2,1);
   plot(1:12,mean(raw_data(56:64,:)),'--ob');
   title(cityname_s);
   xlim([1,12]);
   set(gca,'XTick',1:12,'XtickLabel',monthseq);
   hold on;
   plot(1:12,mean(raw_data(120:124,:)),'--*r');
   ylabel('Temperature (^oC)');
   xlabel('Month');
   hold off;
   legend('1901-1910 average','2015-2024 average','Location','south');
   subplot(1,2,2);
   diffs=-mean(raw_data(56:64,:))+mean(raw_data(120:124,:));
   plot(1:12,diffs,'--or');
   title(cityname_s);
   xlim([1,12]);
   ylabel('Temperature (^oC)');
   xlabel('Month');
   ylim([0,max(diffs)*1.1])
   set(gca,'XTick',1:12,'XtickLabel',monthseq);
   
    % uncertainty assessment

    [T, M] = size(raw_data);
    [~, K] = size(Ahat);

    %% 1. Calculate Residual Scores (Projected Errors)
     C_raw = raw_data * Phi; % Result is T x K
    % The residuals are the difference between raw scores and smoothed levels.
    resids=raw_data-Ahat*Phi';
    Resid_Scores = C_raw - Ahat; % (T x K) matrix of residuals u_t
     Resid_Scores2 = resids*Phi; 
    %% 2. Estimate Long-Run Covariance Sigma_beta (HAC Estimator)
 
    L_lag = floor(4 * (T/100)^(2/9)); % A common rule of thumb
    % Sample covariance at lag 0
    Gamma0 = (Resid_Scores' * Resid_Scores) / T;
    Sigma_beta = Gamma0; 
    % Add weighted autocovariances
    for lag = 1:L_lag
        % Calculate Gamma_k
        % sum_{t=k+1}^T u_t * u_{t-k}'
        R_current = Resid_Scores(1+lag:T, :);
        R_lagged  = Resid_Scores(1:T-lag, :);    
        Gamma_k = (R_current' * R_lagged) / T;
        % Bartlett Weight
        weight = 1 - lag / (L_lag + 1);  
        % Add to sum (Gamma_k + Gamma_k')
        Sigma_beta = Sigma_beta + weight * (Gamma_k + Gamma_k');
    end
    
    %%  3. Calculate Kernel Constants (Gaussian)
    % Standard Gaussian Kernel: K(u) = (1/sqrt(2*pi)) * exp(-u^2/2)
    % Support is technically (-inf, inf), effectively [-3, 3] or [-4, 4]
    
    % mu_2 = int u^2 K(u) du 
    % For standard normal, the second moment (variance) is 1.
    mu_2 = 1.0;          
    
    % nu_2 = int u^2 K(u)^2 du
    % Analytical value is 1 / (4 * sqrt(pi))
    nu_2 = 1 / (4 * sqrt(pi));     % approx 0.141047
    
    % The asymptotic variance scaling factor for the derivative (Slope)
    % Constant_Factor = nu_2 / (mu_2^2)
    % Since mu_2 = 1, this is simply nu_2.
    Kernel_Factor = nu_2 / (mu_2^2); % approx 0.1410

    %% 4. Compute Standard Errors for the Surface
    % Var(V_hat(tau, u)) approx [1 / (T * h^3)] * Kernel_Factor * Phi(u)' * Sigma * Phi(u)    
    SE_Speed = zeros(T, M); 
    % The term (1 / (T * h^3))
    Asymp_Rate = 1 / (T * h^3);
    % The variance part that depends on the Month u is: Phi(u)' * Sigma * Phi(u)
    % We can compute this for all months at once.
    % Let V_phi be a vector of length M where V_phi(j) = phi_j' * Sigma * phi_j    
    % Efficient computation: diag(Phi * Sigma * Phi')
    Var_Seasonal = diag(Phi * Sigma_beta * Phi'); % (M x 1)    
    % The total variance is Rate * Kernel_Factor * Var_Seasonal
    % Note: In this homoskedastic approximation, Sigma_beta is constant over time.
    % So the SE is constant over Time t, varying only over Month u.   
    for t = 1:T
        Variance_t = Asymp_Rate * Kernel_Factor * Var_Seasonal;
        SE_Speed(t, :) = sqrt(Variance_t)';
    end
    
    % Visualization of SE
    figure;
    plot(1:M, SE_Speed(1, :), '-o', 'LineWidth', 2);
    xlabel('Month'); ylabel('Standard Error');
    title('Estimated Standard Error of Warming Speed');
    grid on;
