function params = config()
% CONFIG  Return a struct with all simulation parameters for RCB.

% Array parameters
params.M = 10;                    % Number of array elements
params.d_over_lambda = 0.5;       % Element spacing (half-wavelength)

% Signal parameters
params.theta_soi = 10;            % SOI direction (degrees)
params.soi_power_dB = 20;         % SOI power (dB)
params.intf_power_dB = 40;        % Interference power (dB)
params.noise_power_dB = 0;        % Noise power per element (dB), Q=I

% Interferer DOAs (from paper, K=1..8 uses first K entries)
params.all_intf_DOAs = [-75, -60, -45, -30, -10, 25, 35, 50];
params.K_list = 1:8;              % Number of interferers to test

% Mismatch parameters
params.delta_list = [0, 0.2];     % Mismatch angles (degrees)

% Epsilon sweep
params.epsilon_factors = 0.1:0.1:3.0;  % Multipliers of epsilon0
params.epsilon_abs_range = [0, 0.5];   % Absolute range for delta=0 case
params.epsilon_abs_npts = 50;          % Number of points for delta=0 sweep

% Monte Carlo
params.n_monte_carlo = 100;

% Beam pattern
params.theta_scan = linspace(-90, 90, 361);

% Solver selection
params.solver = 'lagrange';  % 'lagrange', 'sdp', or 'both'

% Output
params.save_figures = true;
params.fig_format = 'png';
params.results_dir = 'results';
end
