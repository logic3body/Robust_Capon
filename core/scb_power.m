function [sigma2_hat, w_scb] = scb_power(R, a0)
% SCB_POWER  Standard Capon Beamformer power estimate.
%   [sigma2_hat, w_scb] = scb_power(R, a0)
%
%   sigma2_hat = 1 / (a0' * R^{-1} * a0)
%   w_scb = R^{-1} * a0 / (a0' * R^{-1} * a0)
%
%   Inputs:
%     R   - (M x M) covariance matrix
%     a0  - (M x 1) assumed steering vector
%
%   Outputs:
%     sigma2_hat - Estimated SOI power (scalar, linear)
%     w_scb      - SCB weight vector (M x 1)

R_inv_a0 = R \ a0;
sigma2_hat = 1 / real(a0' * R_inv_a0);
w_scb = R_inv_a0 * sigma2_hat;
end
