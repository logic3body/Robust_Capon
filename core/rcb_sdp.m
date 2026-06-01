function [a_hat, sigma2_tilde, info] = rcb_sdp(R, a_bar, epsilon, M)
% RCB_SDP  RCB via SeDuMi using two Hermitian PSD blocks.
%   [a_hat, sigma2_tilde, info] = rcb_sdp(R, a_bar, epsilon, M)
%
%   Solves: min t  s.t.  [t, a'; a, R] >= 0,  ||a - a_bar||^2 <= epsilon
%
%   Two Hermitian PSD blocks via K.scomplex:
%     S1 = [t, a'; a, R]   (Schur complement gives t >= a'*R^{-1}*a)
%     S2 = [eps, d'; d, I]  (Schur complement gives eps >= ||d||^2)
%   with d = a - a_bar linked via equality constraints.

tic;

a_bar_r = real(a_bar);
a_bar_i = imag(a_bar);

p = M + 1;
n_psd = p^2;         % variables per Hermitian block
n_var = 2 * n_psd;

% Equality count:
%   S1 R block: M diagonal (real) + M*(M-1)/2 off-diag (complex -> 2 eq each) = M^2
%   S2(1,1) = epsilon: 1
%   S2 I block: M diagonal (real) + M*(M-1)/2 off-diag zeros (complex -> 2 eq each) = M^2
%   Linking: M complex -> 2M
n_eq = M^2 + 1 + M^2 + 2*M;

A_eq = zeros(n_eq, n_var);   % complex-valued
b_eq = zeros(n_eq, 1);
row = 1;

% === S1 R block (lower triangle, column-major) ===
% S1 is (M+1)x(M+1) Hermitian. Column-major: S1(i,j) at index (j-1)*p + i
% R block occupies rows/cols 2..p.
for j = 1:M
    for i = j:M
        idx = j * p + (i + 1);        % S1(i+1, j+1)
        if i == j
            A_eq(row, idx) = 1;
            b_eq(row) = real(R(i, i));
            row = row + 1;
        else
            % Real part
            A_eq(row, idx) = 1;
            b_eq(row) = real(R(i, j));
            row = row + 1;
            % Imaginary part: Re(-j * z) = Im(z)
            A_eq(row, idx) = -1i;
            b_eq(row) = imag(R(i, j));
            row = row + 1;
        end
    end
end

% === S2(1,1) = epsilon ===
A_eq(row, n_psd + 1) = 1;
b_eq(row) = epsilon;
row = row + 1;

% === S2 I block ===
for j = 1:M
    for i = j:M
        idx = n_psd + j * p + (i + 1);  % S2(i+1, j+1)
        if i == j
            A_eq(row, idx) = 1;
            b_eq(row) = 1;
            row = row + 1;
        else
            % Real part = 0
            A_eq(row, idx) = 1;
            b_eq(row) = 0;
            row = row + 1;
            % Imaginary part = 0
            A_eq(row, idx) = -1i;
            b_eq(row) = 0;
            row = row + 1;
        end
    end
end

% === Linking: S2(i+1,1) = S1(i+1,1) - a_bar(i) ===
for i = 1:M
    s2_idx = n_psd + (i + 1);          % S2(i+1, 1)
    s1_idx = (i + 1);                  % S1(i+1, 1)
    % Re(S2 - S1) = -Re(a_bar)
    A_eq(row, s2_idx) = 1;
    A_eq(row, s1_idx) = -1;
    b_eq(row) = -a_bar_r(i);
    row = row + 1;
    % Im(S2 - S1) = -Im(a_bar): Re(-j*(S2-S1)) = Im(S2-S1)
    A_eq(row, s2_idx) = -1i;
    A_eq(row, s1_idx) = 1i;
    b_eq(row) = -a_bar_i(i);
    row = row + 1;
end

% Objective: min t = S1(1,1)
c_obj = zeros(n_var, 1);
c_obj(1) = 1;

K.f = 0; K.l = 0; K.q = []; K.r = [];
K.s = [p, p];
K.scomplex = [1, 2];

pars.fid = 0;
pars.eps = 1e-10;

try
    [x_sol, ~, info_sedumi] = sedumi(A_eq, b_eq, c_obj, K, pars);
catch ME
    warning('SeDuMi failed: %s', ME.message);
    a_hat = a_bar; sigma2_tilde = NaN;
    info.converged = false; info.sdp_time = toc;
    info.error = ME.message;
    return;
end

S1 = reshape(x_sol(1:n_psd), [p, p]);

t_opt = real(S1(1, 1));
a_raw = S1(2:p, 1);    % complex steering vector from first column

sigma2_tilde = 1 / t_opt;

[a_hat, sigma2_hat] = scaling_correction(a_raw, sigma2_tilde, M);

info.a_hat_raw = a_raw;
info.sigma2_hat = sigma2_hat;
info.norm_a_hat = norm(a_raw);
info.converged = (info_sedumi.pinf == 0 && info_sedumi.dinf == 0);
info.sdp_time = toc;
info.sedumi_info = info_sedumi;
info.t_opt = t_opt;
end
