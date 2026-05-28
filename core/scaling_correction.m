function [a_hat_normalized, sigma2_hat] = scaling_correction(a_hat_raw, sigma2_tilde, M)
% SCALING_CORRECTION  Remove scaling ambiguity from RCB solution.
%   [a_hat_normalized, sigma2_hat] = scaling_correction(a_hat_raw, sigma2_tilde, M)
%
%   a_hat_normalized = sqrt(M) * a_hat_raw / ||a_hat_raw||
%   sigma2_hat = sigma2_tilde * ||a_hat_raw||^2 / M
%
%   Inputs:
%     a_hat_raw     - (M x 1) unnormalized estimated steering vector
%     sigma2_tilde  - Power estimate before correction
%     M             - Number of array elements
%
%   Outputs:
%     a_hat_normalized - (M x 1) normalized steering vector
%   sigma2_hat       - Corrected power estimate

norm_a = norm(a_hat_raw);
a_hat_normalized = sqrt(M) * a_hat_raw / norm_a;
sigma2_hat = sigma2_tilde * norm_a^2 / M;
end
