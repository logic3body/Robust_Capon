% test_verify.m - Basic verification of all core functions
addpath('core', 'sim', 'plot', 'utils');

fprintf('=== Verification Tests ===\n');

% Test 1: steering_vector
a0 = steering_vector(0, 10, 0.5);
assert(all(abs(a0 - 1) < 1e-10), 'steering_vector(0) should be all ones');
assert(abs(norm(a0)^2 - 10) < 1e-10, 'norm^2 should be M=10');
fprintf('Test 1 PASSED: steering_vector\n');

% Test 2: compute_epsilon0
[eps0_0, ~, ~] = compute_epsilon0(10, 0, 10, 0.5);
assert(abs(eps0_0) < 1e-10, 'epsilon0(delta=0) should be 0');
[eps0_2, ~, ~] = compute_epsilon0(10, 0.2, 10, 0.5);
fprintf('epsilon0(delta=0.2) = %.6f (expected ~0.0332)\n', eps0_2);
assert(abs(eps0_2 - 0.0332) < 0.005, 'epsilon0 should be ~0.0332');
fprintf('Test 2 PASSED: compute_epsilon0\n');

% Test 3: generate_covariance
R = generate_covariance(10, 0.5, 10, 20, [-75], 40, 0);
assert(max(abs(R - R'), [], 'all') < 1e-10, 'R should be Hermitian');
assert(all(eig(R) > 0), 'R should be positive definite');
fprintf('Test 3 PASSED: generate_covariance\n');

% Test 4: scb_power with true steering
a_true = steering_vector(10, 10, 0.5);
[sigma2, ~] = scb_power(R, a_true);
fprintf('SCB power with true steering: %.2f dB (expected ~20 dB)\n', pow2db(sigma2));
fprintf('Test 4 PASSED: scb_power\n');

% Test 5: scaling_correction
a_raw = randn(10, 1) + 1j*randn(10, 1);
[a_norm, sig_corr] = scaling_correction(a_raw, 5, 10);
assert(abs(norm(a_norm)^2 - 10) < 1e-10, 'normalized norm^2 should be M');
fprintf('Test 5 PASSED: scaling_correction\n');

% Test 6: rcb_lagrange basic
a_bar = steering_vector(10.2, 10, 0.5);
eps_val = 0.05;
[a_hat, sig_tilde, mu, info] = rcb_lagrange(R, a_bar, eps_val, 10);
fprintf('RCB Lagrange: sigma2_tilde=%.4f, sigma2_hat=%.4f dB, converged=%d\n', ...
    sig_tilde, pow2db(sig_tilde * norm(info.a_hat_raw)^2 / 10), info.converged);
assert(info.converged, 'RCB should converge');
% Check constraint satisfaction
constraint_err = abs(norm(info.a_hat_raw - a_bar)^2 - eps_val);
fprintf('Constraint error: %.2e\n', constraint_err);
assert(constraint_err < 1e-6, 'Constraint should be satisfied');
fprintf('Test 6 PASSED: rcb_lagrange\n');

% Test 7: rcb_lagrange epsilon=0 degenerates to SCB
[a_hat0, sig0, ~, info0] = rcb_lagrange(R, a_bar, 0, 10);
[sig_scb, ~] = scb_power(R, a_bar);
fprintf('RCB eps=0: %.4f, SCB: %.4f\n', sig0, sig_scb);
assert(abs(sig0 - sig_scb) < 1e-6, 'RCB eps=0 should equal SCB');
fprintf('Test 7 PASSED: rcb_lagrange eps=0 degeneracy\n');

% Test 8: power sweep reports the scaling-corrected RCB power
params = config();
sweep = run_power_vs_epsilon(params, 0.2, 1);
R_sweep = generate_covariance(params.M, params.d_over_lambda, params.theta_soi, ...
    params.soi_power_dB, params.all_intf_DOAs(1), params.intf_power_dB, ...
    params.noise_power_dB);
a_bar_sweep = steering_vector(params.theta_soi + 0.2, params.M, params.d_over_lambda);
[~, ~, ~, sweep_info] = rcb_lagrange(R_sweep, a_bar_sweep, ...
    sweep.epsilon_vec(1), params.M);
expected_power_dB = pow2db(sweep_info.sigma2_hat);
assert(abs(sweep.sigma2_rcb(1) - expected_power_dB) < 1e-10, ...
    'Power sweep should report the scaling-corrected RCB power');
assert(abs(sweep.sigma2_rcb(1) - sweep.sigma2_rcb_raw(1)) > 1e-3, ...
    'Corrected and raw RCB power should be distinguishable');
fprintf('Test 8 PASSED: corrected power sweep output\n');

fprintf('\nAll tests PASSED!\n');
exit;
