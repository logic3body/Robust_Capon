function a = steering_vector(theta_deg, M, d_over_lambda)
% STEERING_VECTOR  Generate ULA steering vector.
%   a = steering_vector(theta_deg, M, d_over_lambda)
%
%   theta_deg     - Look direction in degrees
%   M             - Number of array elements
%   d_over_lambda - Element spacing in wavelengths (default 0.5)
%
%   Returns (M x 1) complex steering vector for half-wavelength ULA:
%   a = [1; exp(-j*2*pi*d/lambda*sin(theta)); ...; exp(-j*2*pi*(M-1)*d/lambda*sin(theta))]

if nargin < 3
    d_over_lambda = 0.5;
end

theta_rad = theta_deg * pi / 180;
n = (0:M-1)';
a = exp(-1j * 2 * pi * d_over_lambda * sin(theta_rad) * n);
end
