function [epsilon0, a_true, a_bar] = compute_epsilon0(theta_soi, delta_deg, M, d_over_lambda)
% COMPUTE_EPSILON0  Compute minimum epsilon containing true steering vector.
%   [epsilon0, a_true, a_bar] = compute_epsilon0(theta_soi, delta_deg, M, d_over_lambda)
%
%   epsilon0 = ||a(theta_soi) - a(theta_soi + delta)||^2
%
%   For delta=0: epsilon0=0
%   For delta=0.2 deg, M=10: epsilon0=0.0332

if nargin < 4
    d_over_lambda = 0.5;
end

a_true = steering_vector(theta_soi, M, d_over_lambda);
a_bar  = steering_vector(theta_soi + delta_deg, M, d_over_lambda);
epsilon0 = norm(a_true - a_bar)^2;
end
