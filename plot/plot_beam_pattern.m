function fig = plot_beam_pattern(bp_results, params, scenario_name)
% PLOT_BEAM_PATTERN  Plot beam patterns for SCB vs RCB.
%   fig = plot_beam_pattern(bp_results, params, scenario_name)
%
%   Inputs:
%     bp_results   - Output from run_beam_pattern
%     params       - Configuration struct
%     scenario_name - String identifier for the figure

fig = figure('Visible', 'off', 'Position', [100, 100, 800, 500]);

theta = bp_results.theta_scan;

hold on;
plot(theta, bp_results.pattern_scb, 'b-', 'LineWidth', 1.5, 'DisplayName', 'SCB');
plot(theta, bp_results.pattern_rcb, 'r-', 'LineWidth', 1.5, 'DisplayName', 'RCB');

% Mark SOI direction
xline(bp_results.theta_soi, 'g--', 'LineWidth', 1.5, 'DisplayName', ...
    sprintf('SOI (%.0f°)', bp_results.theta_soi));

% Mark interferer directions
colors_intf = lines(length(bp_results.theta_intf));
for k = 1:length(bp_results.theta_intf)
    xline(bp_results.theta_intf(k), ':', 'Color', colors_intf(k,:), ...
        'LineWidth', 1, 'DisplayName', sprintf('Intf %d (%.0f°)', k, bp_results.theta_intf(k)));
end

hold off;

xlabel('Angle (degrees)', 'FontSize', 12);
ylabel('Beam Pattern (dB)', 'FontSize', 12);
title(sprintf('Beam Pattern (\\Delta=%.1f°, \\epsilon=%.4f)', ...
    bp_results.delta_deg, bp_results.epsilon), 'FontSize', 14);
legend('Location', 'best', 'FontSize', 9);
grid on;
xlim([-90, 90]);
ylim([-60, 5]);

% Save figure
if params.save_figures
    if ~exist(params.results_dir, 'dir')
        mkdir(params.results_dir);
    end
    filename = fullfile(params.results_dir, sprintf('beam_pattern_%s.%s', ...
        scenario_name, params.fig_format));
    print(fig, filename, ['-d' params.fig_format], '-r150');
    fprintf('Saved: %s\n', filename);
end
end
