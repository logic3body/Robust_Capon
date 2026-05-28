function fig = plot_power_vs_epsilon(results, params, scenario_name)
% PLOT_POWER_VS_EPSILON  Plot SOI power estimate vs epsilon.
%   fig = plot_power_vs_epsilon(results, params, scenario_name)
%
%   Inputs:
%     results      - Output from run_power_vs_epsilon
%     params       - Configuration struct
%     scenario_name - String identifier for the figure

fig = figure('Visible', 'off', 'Position', [100, 100, 800, 500]);

epsilon_vec = results.epsilon_vec;
epsilon0 = results.epsilon0;

% Choose x-axis: epsilon/epsilon0 if epsilon0 > 0, else absolute epsilon
if epsilon0 > 0
    x_data = epsilon_vec / epsilon0;
    x_label_str = '\epsilon / \epsilon_0';
else
    x_data = epsilon_vec;
    x_label_str = '\epsilon';
end

% Plot curves
hold on;
plot(x_data, results.sigma2_rcb, 'b-o', 'LineWidth', 1.5, 'MarkerSize', 4, ...
    'DisplayName', 'RCB (corrected)');
plot(x_data, results.sigma2_rcb_raw, 'r--s', 'LineWidth', 1.5, 'MarkerSize', 4, ...
    'DisplayName', 'RCB (uncorrected)');

% SCB as horizontal line
yline(results.sigma2_scb, 'g-.', 'LineWidth', 1.5, 'DisplayName', ...
    sprintf('SCB (mismatched) = %.2f dB', results.sigma2_scb));
yline(results.sigma2_scb_true, 'k:', 'LineWidth', 1.5, 'DisplayName', ...
    sprintf('SCB (true) = %.2f dB', results.sigma2_scb_true));

% True power as reference
yline(results.sigma2_true, 'm--', 'LineWidth', 2, 'DisplayName', ...
    sprintf('True power = %.1f dB', results.sigma2_true));

hold off;

xlabel(x_label_str, 'FontSize', 12);
ylabel('Estimated SOI Power (dB)', 'FontSize', 12);
title(sprintf('SOI Power vs Epsilon (\\Delta=%.1f°, K=%d)', results.delta_deg, results.K_val), ...
    'FontSize', 14);
legend('Location', 'best', 'FontSize', 10);
grid on;
xlim([min(x_data), max(x_data)]);

% Save figure
if params.save_figures
    if ~exist(params.results_dir, 'dir')
        mkdir(params.results_dir);
    end
    filename = fullfile(params.results_dir, sprintf('power_vs_eps_%s.%s', ...
        scenario_name, params.fig_format));
    print(fig, filename, ['-d' params.fig_format], '-r150');
    fprintf('Saved: %s\n', filename);
end
end
