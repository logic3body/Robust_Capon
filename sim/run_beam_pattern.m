function results = run_beam_pattern(params, delta_deg, K_val, epsilon)
% RUN_BEAM_PATTERN  Compute beam patterns for SCB and RCB.
%   results = run_beam_pattern(params, delta_deg, K_val, epsilon)
%
%   Inputs:
%     params    - Configuration struct from config()
%     delta_deg - Mismatch angle in degrees
%     K_val     - Number of interferers
%     epsilon   - Specific epsilon value for RCB
%
%   Outputs:
%     results.theta_scan   - Scan angle vector (degrees)
%     results.pattern_scb  - SCB beam pattern (dB, normalized)
%     results.pattern_rcb  - RCB beam pattern (dB, normalized)
%     results.w_scb        - SCB weight vector
%     results.w_rcb        - RCB weight vector

M = params.M;
d = params.d_over_lambda;
theta_scan = params.theta_scan;

% Get interferer DOAs
theta_intf = params.all_intf_DOAs(1:K_val);

% Build covariance matrix
R = generate_covariance(M, d, params.theta_soi, params.soi_power_dB, ...
    theta_intf, params.intf_power_dB, params.noise_power_dB);

% Steering vectors
a_true = steering_vector(params.theta_soi, M, d);
a_bar  = steering_vector(params.theta_soi + delta_deg, M, d);

% SCB weights (with mismatched steering vector)
R_inv_a = R \ a_bar;
w_scb = R_inv_a / (a_bar' * R_inv_a);

% RCB solution
[a_hat, ~, ~, ~] = rcb_lagrange(R, a_bar, epsilon, M);

% RCB weights: w_rcb = R^{-1} * a_hat / (a_hat' * R^{-1} * a_hat)
R_inv_ahat = R \ a_hat;
w_rcb = R_inv_ahat / (a_hat' * R_inv_ahat);

% Compute beam patterns
n_scan = length(theta_scan);
pattern_scb = zeros(1, n_scan);
pattern_rcb = zeros(1, n_scan);

for i = 1:n_scan
    a_scan = steering_vector(theta_scan(i), M, d);
    pattern_scb(i) = abs(w_scb' * a_scan)^2;
    pattern_rcb(i) = abs(w_rcb' * a_scan)^2;
end

% Normalize to peak (0 dB reference)
max_val = max(max(pattern_scb), max(pattern_rcb));
pattern_scb_dB = 10 * log10(pattern_scb / max_val);
pattern_rcb_dB = 10 * log10(pattern_rcb / max_val);

% Pack results
results.theta_scan = theta_scan;
results.pattern_scb = pattern_scb_dB;
results.pattern_rcb = pattern_rcb_dB;
results.w_scb = w_scb;
results.w_rcb = w_rcb;
results.theta_soi = params.theta_soi;
results.theta_intf = theta_intf;
results.epsilon = epsilon;
results.delta_deg = delta_deg;
end
