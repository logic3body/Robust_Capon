% MAIN_SIMULATION  Run all Robust Capon Beamformer simulation scenarios.
%
% Reproduces numerical examples from the paper:
%   - SCB vs RCB power estimation under mismatch
%   - Power vs epsilon sweep
%   - Beam pattern comparison
%   - SDP vs Lagrange method comparison

close all; clear; clc;

% Suppress figure windows - save directly to files
set(groot, 'defaultFigureVisible', 'off');

% Add paths
addpath('core', 'sim', 'plot', 'utils');

% Load configuration
params = config();

% Create results directory
if ~exist(params.results_dir, 'dir')
    mkdir(params.results_dir);
end

%% =========================================================================
%  1. Verify fundamentals
%  =========================================================================
fprintf('=== Verification ===\n');

% Check epsilon0
[eps0_0, ~, ~] = compute_epsilon0(params.theta_soi, 0, params.M, params.d_over_lambda);
[eps0_2, a_true, a_bar_02] = compute_epsilon0(params.theta_soi, 0.2, params.M, params.d_over_lambda);
fprintf('epsilon0(Delta=0)     = %.6f (expected: 0)\n', eps0_0);
fprintf('epsilon0(Delta=0.2°)  = %.6f (expected: ~0.0332)\n', eps0_2);

% Verify SCB with true steering vector recovers true power
R_test = generate_covariance(params.M, params.d_over_lambda, params.theta_soi, ...
    params.soi_power_dB, params.all_intf_DOAs(1), params.intf_power_dB, params.noise_power_dB);
a_true_test = steering_vector(params.theta_soi, params.M, params.d_over_lambda);
[sigma2_scb_check, ~] = scb_power(R_test, a_true_test);
fprintf('SCB with true steering: %.2f dB (expected: ~20 dB)\n', pow2db(sigma2_scb_check));

fprintf('\n');

%% =========================================================================
%  2. Scenario A: Delta = 0 (no mismatch)
%  =========================================================================
fprintf('=== Scenario A: Delta = 0 (no mismatch) ===\n');

delta = 0;
for K = params.K_list
    fprintf('  K = %d ... ', K);
    results = run_power_vs_epsilon(params, delta, K);
    plot_power_vs_epsilon(results, params, sprintf('Delta0_K%d', K));
    close all;
    fprintf('done\n');
end

% Beam pattern for representative case (K=3, epsilon=0.1)
K_rep = 3;
eps_rep = 0.1;
fprintf('  Beam pattern: K=%d, epsilon=%.2f ... ', K_rep, eps_rep);
bp_results = run_beam_pattern(params, delta, K_rep, eps_rep);
plot_beam_pattern(bp_results, params, sprintf('Delta0_K%d_eps%.2f', K_rep, eps_rep));
close all;
fprintf('done\n');

fprintf('\n');

%% =========================================================================
%  3. Scenario B: Delta = 0.2° (with mismatch)
%  =========================================================================
fprintf('=== Scenario B: Delta = 0.2° (mismatch) ===\n');

delta = 0.2;
[epsilon0_val, ~, ~] = compute_epsilon0(params.theta_soi, delta, params.M, params.d_over_lambda);

for K = params.K_list
    fprintf('  K = %d ... ', K);
    results = run_power_vs_epsilon(params, delta, K);
    plot_power_vs_epsilon(results, params, sprintf('Delta02_K%d', K));
    close all;
    fprintf('done (epsilon0 = %.4f)\n', epsilon0_val);
end

% Beam patterns for representative cases
K_rep = 3;
eps_values = [0.5, 2.0] * epsilon0_val;
for ei = 1:length(eps_values)
    eps_rep = eps_values(ei);
    fprintf('  Beam pattern: K=%d, epsilon=%.4f (eps/eps0=%.1f) ... ', ...
        K_rep, eps_rep, eps_rep/epsilon0_val);
    bp_results = run_beam_pattern(params, delta, K_rep, eps_rep);
    plot_beam_pattern(bp_results, params, ...
        sprintf('Delta02_K%d_eps_ratio%.1f', K_rep, eps_rep/epsilon0_val));
    close all;
    fprintf('done\n');
end

fprintf('\n');

%% =========================================================================
%  4. Scenario C: SDP vs Lagrange comparison
%  =========================================================================
fprintf('=== Scenario C: SDP vs Lagrange comparison ===\n');

% Check if SeDuMi is available
if exist('sedumi', 'file') == 2
    delta = 0.2;
    K_test = 3;
    eps_test = 2 * epsilon0_val;

    fprintf('  Testing with Delta=%.1f°, K=%d, epsilon=%.4f\n', delta, K_test, eps_test);

    % Lagrange method
    R = generate_covariance(params.M, params.d_over_lambda, params.theta_soi, ...
        params.soi_power_dB, params.all_intf_DOAs(1:K_test), ...
        params.intf_power_dB, params.noise_power_dB);
    a_bar = steering_vector(params.theta_soi + delta, params.M, params.d_over_lambda);

    tic;
    [~, ~, ~, info_lag] = rcb_lagrange(R, a_bar, eps_test, params.M);
    t_lag = toc;

    tic;
    [~, ~, info_sdp] = rcb_sdp(R, a_bar, eps_test, params.M);
    t_sdp = toc;

    power_lag_dB = pow2db(real(info_lag.sigma2_hat));
    power_sdp_dB = pow2db(real(info_sdp.sigma2_hat));
    fprintf('  Lagrange: sigma2=%.6f dB, time=%.4f s\n', power_lag_dB, t_lag);
    fprintf('  SDP:      sigma2=%.6f dB, time=%.4f s\n', power_sdp_dB, t_sdp);
    fprintf('  Difference: %.2e dB\n', abs(power_lag_dB - power_sdp_dB));
else
    fprintf('  SeDuMi not found. Skipping SDP comparison.\n');
    fprintf('  To install: git clone https://github.com/SQLP/SeDuMi.git third_party/sedumi\n');
end

fprintf('\n');

%% =========================================================================
%  5. Save results
%  =========================================================================
fprintf('=== Saving results ===\n');
save(fullfile(params.results_dir, 'all_results.mat'), 'params');
fprintf('Results saved to %s/\n', params.results_dir);
fprintf('Figures saved to %s/\n', params.results_dir);

fprintf('\n=== Simulation complete ===\n');
