function R = generate_covariance(M, d_over_lambda, theta_soi, soi_power_dB, ...
    theta_intf, intf_power_dB, noise_power_dB)
% GENERATE_COVARIANCE  Build theoretical covariance matrix.
%   R = generate_covariance(M, d_over_lambda, theta_soi, soi_power_dB,
%       theta_intf, intf_power_dB, noise_power_dB)
%
%   R = sigma_0^2 * a0*a0' + sum_k sigma_k^2 * ak*ak' + Q
%
%   Inputs:
%     M              - Number of array elements
%     d_over_lambda  - Element spacing in wavelengths
%     theta_soi      - SOI direction (degrees)
%     soi_power_dB   - SOI power (dB)
%     theta_intf     - Interferer directions (degrees), vector
%     intf_power_dB  - Interferer power (dB), scalar (all interferers same power)
%     noise_power_dB - Noise power per element (dB), 0 for Q=I

% Convert dB to linear
sigma2_soi  = db2pow(soi_power_dB);
sigma2_intf = db2pow(intf_power_dB);
sigma2_noise = db2pow(noise_power_dB);

% SOI component
a0 = steering_vector(theta_soi, M, d_over_lambda);
R = sigma2_soi * (a0 * a0');

% Interference components
K = length(theta_intf);
for k = 1:K
    ak = steering_vector(theta_intf(k), M, d_over_lambda);
    R = R + sigma2_intf * (ak * ak');
end

% Noise component
R = R + sigma2_noise * eye(M);
end
