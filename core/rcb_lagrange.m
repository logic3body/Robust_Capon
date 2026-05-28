function [a_hat, sigma2_tilde, lambda_opt, info] = rcb_lagrange(R, a_bar, epsilon, M)
% RCB_LAGRANGE  RCB via Lagrange multiplier method (O(M^3)).
%   [a_hat, sigma2_tilde, lambda_opt, info] = rcb_lagrange(R, a_bar, epsilon, M)
%
%   Solves: min_a  a'*R^{-1}*a  s.t.  ||a - a_bar||^2 = epsilon
%
%   Inputs:
%     R       - (M x M) covariance matrix
%     a_bar   - (M x 1) presumed steering vector
%     epsilon - Uncertainty radius (scalar)
%     M       - Number of array elements (for scaling correction)
%
%   Outputs:
%     a_hat        - Estimated steering vector (after scaling correction)
%     sigma2_tilde - Estimated SOI power (before scaling correction)
%     lambda_opt   - Optimal Lagrange multiplier (mu in paper notation)
%     info         - Struct with additional information

% Eigendecomposition: R = V * D * V'
[V, D] = eig(R);
d = diag(D);  % eigenvalues in ascending order

% Transform to eigenspace
z = V' * a_bar;

% Special case: epsilon = 0 -> degenerates to SCB with a_bar
if epsilon == 0
    a_hat = a_bar;
    R_inv_a = R \ a_bar;
    sigma2_tilde = 1 / real(a_bar' * R_inv_a);
    lambda_opt = 0;
    info.a_hat_raw = a_bar;
    [a_hat, info.sigma2_hat] = scaling_correction(a_bar, sigma2_tilde, M);
    info.norm_a_hat = norm(a_bar);
    info.converged = true;
    return;
end

% Constraint equation: g(mu) = sum_i |z_i|^2 * (mu/(d_i + mu))^2 = epsilon
% g is monotonically increasing in mu, g(0)=0, g(inf)=||a_bar||^2
z_abs2 = abs(z).^2;

% Define g(mu)
g = @(mu) sum(z_abs2 .* (mu ./ (d + mu)).^2);

% Find upper bound by doubling
mu_high = 1;
while g(mu_high) < epsilon
    mu_high = mu_high * 2;
    if mu_high > 1e15
        % epsilon exceeds ||a_bar||^2, constraint is inactive
        warning('epsilon > ||a_bar||^2, using unconstrained minimum');
        break;
    end
end

% Bisection
mu_low = 0;
tol = 1e-10;
max_iter = 1000;
converged = false;

for iter = 1:max_iter
    mu_mid = (mu_low + mu_high) / 2;
    g_mid = g(mu_mid);

    if abs(g_mid - epsilon) < tol
        converged = true;
        break;
    end

    if g_mid < epsilon
        mu_low = mu_mid;
    else
        mu_high = mu_mid;
    end
end

if ~converged
    warning('Bisection did not converge after %d iterations', max_iter);
end

mu_opt = (mu_low + mu_high) / 2;
lambda_opt = mu_opt;

% Recover solution in eigenspace: x_i = z_i * d_i / (d_i + mu)
x = z .* d ./ (d + mu_opt);

% Transform back: a = V * x
a_raw = V * x;

% Compute sigma2_tilde = 1 / (a' * R^{-1} * a) = 1 / sum |x_i|^2/d_i
sigma2_tilde = 1 / real(sum(abs(x).^2 ./ d));

% Apply scaling correction
[a_hat, sigma2_hat] = scaling_correction(a_raw, sigma2_tilde, M);

% Pack info
info.a_hat_raw = a_raw;
info.sigma2_hat = sigma2_hat;
info.norm_a_hat = norm(a_raw);
info.converged = converged;
info.mu_opt = mu_opt;
info.constraint_val = g(mu_opt);
end
