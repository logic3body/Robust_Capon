function results = run_power_vs_epsilon(params, delta_deg, K_val)
% RUN_POWER_VS_EPSILON  Sweep epsilon and compute SOI power estimates.
%   results = run_power_vs_epsilon(params, delta_deg, K_val)
%
%   Inputs:
%     params    - Configuration struct from config()
%     delta_deg - Mismatch angle in degrees (0 or 0.2)
%     K_val     - Number of interferers (1 to 8)
%
%   Outputs:
%     results.epsilon_vec    - Vector of epsilon values tested
%     results.sigma2_scb     - SCB power estimate with mismatched a_bar (dB)
%     results.sigma2_scb_true - SCB power estimate with true steering (dB)
%     results.sigma2_rcb     - RCB power estimates with correction (vector, dB)
%     results.sigma2_rcb_raw - RCB power estimates without correction (vector, dB)
%     results.sigma2_true    - True SOI power (dB)
%     results.epsilon0       - Minimum epsilon
%     results.delta_deg      - Mismatch angle
%     results.K_val          - Number of interferers

M = params.M;
d = params.d_over_lambda;

% Get interferer DOAs for this K
theta_intf = params.all_intf_DOAs(1:K_val);

% Build covariance matrix
R = generate_covariance(M, d, params.theta_soi, params.soi_power_dB, ...
    theta_intf, params.intf_power_dB, params.noise_power_dB);

% True and presumed steering vectors
a_true = steering_vector(params.theta_soi, M, d);
a_bar  = steering_vector(params.theta_soi + delta_deg, M, d);

% Compute epsilon0
epsilon0 = norm(a_true - a_bar)^2;

% SCB power estimates
[sigma2_scb_bar, ~] = scb_power(R, a_bar);      % with mismatched steering
[sigma2_scb_true, ~] = scb_power(R, a_true);     % with true steering

% Epsilon sweep
if delta_deg == 0
    % When delta=0, epsilon0=0, use absolute epsilon range
    epsilon_vec = linspace(params.epsilon_abs_range(1), ...
                           params.epsilon_abs_range(2), params.epsilon_abs_npts);
    % Skip epsilon=0 (degenerate)
    epsilon_vec = epsilon_vec(epsilon_vec > 0);
else
    % Use multiples of epsilon0
    epsilon_vec = params.epsilon_factors * epsilon0;
end

n_eps = length(epsilon_vec);
sigma2_rcb = zeros(1, n_eps);
sigma2_rcb_raw = zeros(1, n_eps);

% RCB via Lagrange multiplier method
for i = 1:n_eps
    eps_i = epsilon_vec(i);
    [a_hat, sigma2_tilde, ~, ~] = rcb_lagrange(R, a_bar, eps_i, M);
    sigma2_rcb(i) = pow2db(real(sigma2_tilde * norm(a_hat)^2 / M));
    sigma2_rcb_raw(i) = pow2db(real(sigma2_tilde));
end

% Also compute RCB via SDP for verification (if solver is 'both')
sigma2_rcb_sdp = [];
if strcmp(params.solver, 'both')
    sigma2_rcb_sdp = zeros(1, n_eps);
    for i = 1:n_eps
        eps_i = epsilon_vec(i);
        [~, sigma2_tilde_sdp, ~] = rcb_sdp(R, a_bar, eps_i, M);
        sigma2_rcb_sdp(i) = pow2db(real(sigma2_tilde_sdp));
    end
end

% Pack results
results.epsilon_vec = epsilon_vec;
results.sigma2_scb = pow2db(real(sigma2_scb_bar));
results.sigma2_scb_true = pow2db(real(sigma2_scb_true));
results.sigma2_rcb = sigma2_rcb;
results.sigma2_rcb_raw = sigma2_rcb_raw;
results.sigma2_rcb_sdp = sigma2_rcb_sdp;
results.sigma2_true = params.soi_power_dB;
results.epsilon0 = epsilon0;
results.delta_deg = delta_deg;
results.K_val = K_val;
end
