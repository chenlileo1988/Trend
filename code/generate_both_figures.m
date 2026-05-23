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












































% Figure 2: Bootstrap confidence intervals
disp('Running bootstrap...');
B = 100;
b = 20;
T = 124;

boot_berlin_jan = zeros(B, T);
boot_berlin_jul = zeros(B, T);
boot_beijing_jan = zeros(B, T);
boot_beijing_jul = zeros(B, T);

for b_iter = 1:B
    if mod(b_iter, 20) == 0
        disp(['Bootstrap: ' num2str(b_iter) '/' num2str(B)]);
    end
    
    % Block bootstrap resample
    n_blocks = ceil(T / b);
    blocks = zeros(b, n_blocks);
    for i = 1:n_blocks
        start_idx = randi(T - b + 1);
        blocks(:, i) = start_idx:(start_idx + b - 1);
    end
    block_indices = blocks(:);
    block_indices = block_indices(1:T);
    
    raw_berlin_boot = raw_berlin(block_indices, :);
    raw_beijing_boot = raw_beijing(block_indices, :);
    
    try
        [~, ~, ~, Speed_berlin_boot] = fda_smoothing_quadratic(raw_berlin_boot, K, h, n_eval2);
        boot_berlin_jan(b_iter, :) = Speed_berlin_boot(:, 1)';
        boot_berlin_jul(b_iter, :) = Speed_berlin_boot(:, 7)';
    catch
        boot_berlin_jan(b_iter, :) = NaN(1, T);
        boot_berlin_jul(b_iter, :) = NaN(1, T);
    end
    
    try
        [~, ~, ~, Speed_beijing_boot] = fda_smoothing_quadratic(raw_beijing_boot, K, h, n_eval2);
        boot_beijing_jan(b_iter, :) = Speed_beijing_boot(:, 1)';
        boot_beijing_jul(b_iter, :) = Speed_beijing_boot(:, 7)';
    catch
        boot_beijing_jan(b_iter, :) = NaN(1, T);
        boot_beijing_jul(b_iter, :) = NaN(1, T);
    end
end

disp('Bootstrap done. Creating figure...');

% Point estimates
speed_berlin_jan = SpeedSurface_berlin(:, 1)';
speed_berlin_jul = SpeedSurface_berlin(:, 7)';
speed_beijing_jan = SpeedSurface_beijing(:, 1)';
speed_beijing_jul = SpeedSurface_beijing(:, 7)';

% Confidence intervals
berlin_jan_lower = prctile(boot_berlin_jan, 2.5, 1);
berlin_jan_upper = prctile(boot_berlin_jan, 97.5, 1);
berlin_jul_lower = prctile(boot_berlin_jul, 2.5, 1);
berlin_jul_upper = prctile(boot_berlin_jul, 97.5, 1);

beijing_jan_lower = prctile(boot_beijing_jan, 2.5, 1);
beijing_jan_upper = prctile(boot_beijing_jan, 97.5, 1);
beijing_jul_lower = prctile(boot_beijing_jul, 2.5, 1);
beijing_jul_upper = prctile(boot_beijing_jul, 97.5, 1);

fig2 = figure('Visible', 'off');

subplot(2, 2, 1);
fill([yearseq, fliplr(yearseq)], [berlin_jan_lower, fliplr(berlin_jan_upper)], [0.7, 0.7, 0.7], 'FaceAlpha', 0.5, 'EdgeColor', 'none');
hold on;
plot(yearseq, speed_berlin_jan, '-b', 'LineWidth', 2);
plot(yearseq, zeros(1, T), '--k', 'LineWidth', 1);
set(gca, 'XLim', [1900, 2025], 'YLim', [-0.05, 0.09]);
xlabel('Year');
ylabel('Warming Speed (C/year)');
title('Berlin - January (Winter)');
grid on;

subplot(2, 2, 2);
fill([yearseq, fliplr(yearseq)], [berlin_jul_lower, fliplr(berlin_jul_upper)], [0.7, 0.7, 0.7], 'FaceAlpha', 0.5, 'EdgeColor', 'none');
hold on;
plot(yearseq, speed_berlin_jul, '-r', 'LineWidth', 2);
plot(yearseq, zeros(1, T), '--k', 'LineWidth', 1);
set(gca, 'XLim', [1900, 2025], 'YLim', [-0.05, 0.09]);
xlabel('Year');
ylabel('Warming Speed (C/year)');
title('Berlin - July (Summer)');
grid on;

subplot(2, 2, 3);
fill([yearseq, fliplr(yearseq)], [beijing_jan_lower, fliplr(beijing_jan_upper)], [0.7, 0.7, 0.7], 'FaceAlpha', 0.5, 'EdgeColor', 'none');
hold on;
plot(yearseq, speed_beijing_jan, '-b', 'LineWidth', 2);
plot(yearseq, zeros(1, T), '--k', 'LineWidth', 1);
set(gca, 'XLim', [1900, 2025], 'YLim', [-0.05, 0.09]);
xlabel('Year');
ylabel('Warming Speed (C/year)');
title('Beijing - January (Winter)');
grid on;

subplot(2, 2, 4);
fill([yearseq, fliplr(yearseq)], [beijing_jul_lower, fliplr(beijing_jul_upper)], [0.7, 0.7, 0.7], 'FaceAlpha', 0.5, 'EdgeColor', 'none');
hold on;
plot(yearseq, speed_beijing_jul, '-r', 'LineWidth', 2);
plot(yearseq, zeros(1, T), '--k', 'LineWidth', 1);
set(gca, 'XLim', [1900, 2025], 'YLim', [-0.05, 0.09]);
xlabel('Year');
ylabel('Warming Speed (C/year)');
title('Beijing - July (Summer)');
grid on;

saveas(fig2, 'D:/Users/User/Desktop/6_CGV_NP2/data/ci_warming_speed.png');
close(fig2);
disp('Figure 2 saved: ci_warming_speed.png');

disp('All done!');
exit
