function [a_hat, sigma2_tilde, info] = rcb_sdp(R, a_bar, epsilon, M)
% RCB_SDP  RCB via Semidefinite Programming using SeDuMi (O(M^6)).
%   [a_hat, sigma2_tilde, info] = rcb_sdp(R, a_bar, epsilon, M)
%
%   Solves the SDP relaxation of:
%     max sigma^2  s.t.  R - sigma^2*a*a' >= 0,  ||a - a_bar||^2 <= epsilon
%
%   Inputs:  Same as rcb_lagrange
%   Outputs: Same as rcb_lagrange (minus lambda_opt)

tic;

% SDP formulation following the paper (Stoica, Li, Xie 2003):
%
% Variables: sigma2 (free), a (Mx1 complex), A (MxM Hermitian PSD)
%
% Constraints:
%   [A, a; a', 1] >= 0           (LMI1, (M+1)x(M+1), implies A >= a*a')
%   [R - sigma2*A, 0; 0, 1] >= 0 (LMI2, (M+1)x(M+1), Schur complement)
%   ||a - a_bar||^2 <= epsilon    (SOC constraint)
%
% Objective: max sigma2

% For SeDuMi, we need to express: min b'*y  s.t.  c - A*y in K
%
% Decision variables y = [sigma2; real(a); imag(a); real(vec(A)); imag(vec(A))]
% Total free variables: 1 + 2*M + 2*M^2 (but A is Hermitian so M^2 real params)

% Use a simplified approach: since A is Hermitian, represent it by M^2 real vars
% (upper triangle + diagonal)

n_free = 1;              % sigma2
n_a_real = M;            % real part of a
n_a_imag = M;            % imag part of a
% A is MxM Hermitian: M*(M+1)/2 real params for real part, M*(M+1)/2 for imag part
% But SeDuMi works with full matrix representation more easily
% We use vec representation: A has M^2 entries (complex), so 2*M^2 real vars
n_A = 2 * M^2;

n_total = n_free + n_a_real + n_a_imag + n_A;

% Number of LMI constraints:
% LMI1: [A, a; a', 1] >= 0, size (M+1)
% LMI2: [R - sigma2*A, 0; 0, 1] >= 0, size (M+1)
% Total: 2*(M+1)^2 equality constraints from the LMI matrix entries

% This is getting complex. Let's use a cleaner formulation.
% We'll use CVX-style if available, otherwise manual SeDuMi.

% Alternative: solve the equivalent problem from the paper directly
% min a'*R^{-1}*a  s.t.  ||a - a_bar||^2 <= epsilon
% This can be cast as an SDP via Schur complement:
%   min t  s.t.  [R, a; a', t] >= 0, ||a - a_bar||^2 <= epsilon
% But this gives a different formulation (minimizing rather than maximizing sigma2).

% Let's use the direct Lagrange formulation as SDP:
% The problem min a'*R^{-1}*a s.t. ||a-a_bar||^2 = epsilon
% Introduce t >= a'*R^{-1}*a, i.e., [R^{-1}, a; a', t] >= 0 (wrong direction)
% Better: [R, a; a', t] >= 0 gives t >= a'*R^{-1}*a (by Schur complement)
%
% So: min t  s.t.  [R, a; a', t] >= 0,  ||a - a_bar||^2 <= epsilon
% This is an SDP + SOC constraint.

% SeDuMi format: min b'*y  s.t.  c - A*y in K
% y = [t; real(a); imag(a)]  ->  1 + 2*M variables

n_var = 1 + 2 * M;

% Objective: min t -> b = [1; 0; ...; 0]
b = zeros(n_var, 1);
b(1) = 1;

% LMI constraint: [R, a; a', t] >= 0
% This is (M+1) x (M+1) matrix, which must be PSD
% In SeDuMi format: c_lmi - A_lmi * y >= 0 (in PSD cone)
%
% The matrix [R, a; a', t] can be written as:
%   R (constant part, top-left MxM)
%   + t * E_t  where E_t has 1 at position (M+1, M+1)
%   + real(a_i) * E_ai_r + imag(a_i) * E_ai_i
%
% So: M_lmi = R_const + y(1)*E_t + sum y(1+i)*E_ai_r + sum y(1+M+i)*E_ai_i

% Build the constant matrix (will be c in SeDuMi format)
lmi_size = M + 1;
c_lmi = zeros(lmi_size * lmi_size, 1);
% Place R into top-left MxM block
for i = 1:M
    for j = 1:M
        idx = (j-1)*lmi_size + i;  % column-major
        c_lmi(idx) = real(R(i,j));  % R is Hermitian, take real part for diagonal
    end
end
% Note: R may have complex entries. SeDuMi handles complex Hermitian matrices.
% We need to be careful about complex vs real representation.

% Actually, SeDuMi can handle complex data. Let's use complex formulation.
% SeDuMi complex SDP: the PSD cone K.s contains complex Hermitian matrices.

% Let's restart with a cleaner SeDuMi setup for complex Hermitian matrices.

% y = [t; real(a); imag(a)]  (all real variables)
% LMI matrix (complex Hermitian):
%   S = [R, a; a', t]
%
% We need: S = C_0 - sum_i y_i * A_i  (in the PSD cone)
% where C_0 is the constant part and A_i are the coefficient matrices.
%
% C_0 = [R, 0; 0, 0]  (constant part, no variables)
% A_1 (for t): [0, 0; 0, 1]  -> subtract: gives t at (M+1,M+1)
% A_{1+i} (for real(a_i)): has 1 at (i, M+1) and (M+1, i) -> real part
% A_{1+M+i} (for imag(a_i)): has j at (i, M+1) and -j at (M+1, i) -> imag part

% Build At matrices (stacked as columns for SeDuMi)
% SeDuMi expects: A = [vec(A1), vec(A2), ...] where Ai are the constraint matrices

% For complex Hermitian SDP, SeDuMi uses column-stacking of the full matrix.

C0 = zeros(lmi_size, lmi_size);
C0(1:M, 1:M) = R;

At = zeros(lmi_size * lmi_size, n_var);

% A1: coefficient of t -> position (M+1, M+1)
A1 = zeros(lmi_size, lmi_size);
A1(M+1, M+1) = 1;
At(:, 1) = A1(:);

% A_{1+i}: coefficient of real(a_i) -> positions (i, M+1) and (M+1, i)
for i = 1:M
    Ai = zeros(lmi_size, lmi_size);
    Ai(i, M+1) = 1;
    Ai(M+1, i) = 1;
    At(:, 1 + i) = Ai(:);
end

% A_{1+M+i}: coefficient of imag(a_i) -> positions (i, M+1) and (M+1, i)
for i = 1:M
    Ai = zeros(lmi_size, lmi_size);
    Ai(i, M+1) = 1j;
    Ai(M+1, i) = -1j;
    At(:, 1 + M + i) = Ai(:);
end

% SOC constraint: ||a - a_bar||^2 <= epsilon
% ||a||^2 - 2*Re(a'*a_bar) + ||a_bar||^2 <= epsilon
% This is a second-order cone constraint.
%
% In SeDuMi format: c_soc - A_soc * y in K.q (second-order cone)
% K.q = [1+2*M] for the SOC { (r, x) : ||x|| <= r }
%
% Actually, the SOC constraint ||a - a_bar||^2 <= epsilon can be written as:
% ||a - a_bar|| <= sqrt(epsilon)
%
% In SeDuMi: [sqrt(epsilon); a - a_bar] in K.q (second-order cone)
% -> c_soc - A_soc * y in K.q
%
% c_soc = [sqrt(epsilon); -a_bar]  (constant part)
% A_soc for t: [0; 0]  (no dependence on t)
% A_soc for real(a_i): [0; e_i]  (unit vector at position i+1)
% A_soc for imag(a_i): [0; j*e_i] -> but SOC requires real...
%
% Hmm, the SOC constraint with complex a is tricky. Let's use a real formulation.
%
% Write a = a_r + j*a_i. Then ||a - a_bar||^2 = ||a_r - a_bar_r||^2 + ||a_i - a_bar_i||^2
% The SOC is: [sqrt(epsilon); a_r - a_bar_r; a_i - a_bar_i] in R^{1+2M} cone

a_bar_r = real(a_bar);
a_bar_i = imag(a_bar);

% SOC dimension: 1 + 2*M
soc_dim = 1 + 2 * M;

c_soc = zeros(soc_dim, 1);
c_soc(1) = sqrt(epsilon);
c_soc(2:M+1) = -a_bar_r;
c_soc(M+2:2*M+1) = -a_bar_i;

A_soc = zeros(soc_dim, n_var);
% For t: no dependence
% For real(a_i): affects position 1+i in the SOC vector
for i = 1:M
    A_soc(1 + i, 1 + i) = 1;
end
% For imag(a_i): affects position M+1+i in the SOC vector
for i = 1:M
    A_soc(1 + M + i, 1 + M + i) = 1;
end

% Combine: SeDuMi problem min b'*y s.t. c - A*y in K
% c = [c_lmi; c_soc], A = [At_lmi; At_soc]

% SeDuMi format: A is (n_constraints x n_variables), c is (n_constraints x 1)
% For SDP block: the matrix is stored as column-vectorized
% For SOC block: stored as [r; x1; x2; ...]

% Full A matrix and c vector
c_full = [c_lmi; c_soc];
A_full = [At; A_soc];

% Cone structure
K.f = 0;       % no free variables (t is bounded below implicitly)
K.l = 0;       % no linear inequalities
K.q = soc_dim; % one SOC of dimension 1+2*M
K.s = lmi_size; % one SDP block of size M+1

% SeDuMi solves: min b'*y  s.t.  c - A*y in K
% But we need the sign convention: A*x + b >= 0 in K
% Actually SeDuMi: min b'*y  s.t.  A*y + c in K
% Let me double-check: SeDuMi solves  min b'*x  s.t.  A*x - b_hat in K
% or equivalently: A*x = b_hat + s, s in K

% Let me use the standard SeDuMi call:
% [x, y, info] = sedumi(A, b, c, K)
% min b'*x  s.t.  A*x + c in K

% We want: C0 - sum yi*Ai in PSD, and SOC constraint
% i.e., C0 - At*y in PSD  -> At*y - (-C0) in PSD  -> A = At, c = -C0(:) ... no
%
% SeDuMi: min b'*y  s.t.  A*y + c in K
% We need: C0 - At*y >= 0  ->  At*y + (-C0) <= 0 in PSD  -> wrong sign
%
% Actually: S = C0 - At*y >= 0  <=>  (-At)*y + C0 >= 0 in PSD cone
% So: A_sdp = -At, c_sdp = C0(:)

A_sdp = -At;
c_sdp = C0(:);

% SOC: sqrt(epsilon) - ||a-a_bar|| >= 0
% [sqrt(epsilon); a-a_bar] in SOC  ->  [sqrt(epsilon); 0] + [0; I]*[a_r; a_i] - [0; a_bar]
% -> A_soc*y + c_soc in SOC where c_soc = [sqrt(epsilon); -a_bar_r; -a_bar_i]
% and A_soc maps y to [0; a_r; a_i]

c_soc_full = c_soc;

% Full problem
A_full_sedumi = [A_sdp; A_soc];
c_full_sedumi = [c_sdp; c_soc_full];

% Suppress SeDuMi output
pars.fid = 0;
pars.eps = 1e-9;

% Solve
try
    [y_sol, ~, info_sedumi] = sedumi(A_full_sedumi, b, c_full_sedumi, K, pars);
catch ME
    warning('SeDuMi failed: %s. Falling back to NaN.', ME.message);
    a_hat = a_bar;
    sigma2_tilde = NaN;
    info.converged = false;
    info.sdp_time = toc;
    info.error = ME.message;
    return;
end

% Extract solution
t_opt = y_sol(1);
a_r_sol = y_sol(2:M+1);
a_i_sol = y_sol(M+2:2*M+1);
a_raw = a_r_sol + 1j * a_i_sol;

% sigma2_tilde = 1/t_opt (from the Schur complement relation)
sigma2_tilde = 1 / t_opt;

% Apply scaling correction
[a_hat, sigma2_hat] = scaling_correction(a_raw, sigma2_tilde, M);

% Pack info
info.a_hat_raw = a_raw;
info.sigma2_hat = sigma2_hat;
info.norm_a_hat = norm(a_raw);
info.converged = (info_sedumi.pinf == 0 && info_sedumi.dinf == 0);
info.sdp_time = toc;
info.sedumi_info = info_sedumi;
end
