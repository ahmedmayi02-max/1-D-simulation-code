%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Project: 1D Single-Phase Pressure Diffusion Simulation
% Method: Implicit Finite Difference Method (FDM)
%
% Description:
% This MATLAB script performs a one-dimensional pressure diffusion simulation 
% in a homogeneous reservoir using the implicit finite difference method. 
% The Tri-Diagonal Matrix Algorithm (TDMA) is applied to solve the pressure 
% equation with specified pressure gradient boundary conditions on both ends.
%
% name: Ahmed Hussein Othman
% Date: November 2025
% American University of Kurdistan
clear; clc; close all;

%% ------------------------------------------------------------------------
% 1. Input Data and Rock/Fluid Properties
%% ------------------------------------------------------------------------
kx   = 50;          % Permeability (md)
phi  = 0.27;        % Porosity (fraction)
mu   = 30;          % Viscosity (cp)
ct   = 1.6e-6;      % Total compressibility (1/psi)
pi   = 4500;        % Initial pressure (psi)
dt_days = 200;      % Simulation time step (days)

% Grid dimensions
nx   = 6;           % Number of grid blocks
dx   = 1000;        % Grid block length (ft)
dy   = 750;         % Grid block width (ft)
dz   = 50;          % Grid block height (ft)
Vb   = dx * dy * dz; % Block volume (ft³)

% Source terms (STB/D)
Q = [40, -150, 0, 0, 100, 0]; 

%% ------------------------------------------------------------------------
% 2. Conversion Factors and Coefficient Calculations
%% ------------------------------------------------------------------------
C = 6.33e-3;              % Field unit conversion constant
bbl_to_ft3 = 5.615;       % Conversion from STB to ft³
dt = dt_days;             % Time step in days

% Dimensionless transmissibility coefficient (implicit term)
alpha = (C * kx * dt) / (mu * phi * ct * dx^2);

% Finite Difference Coefficients
a_val = -alpha;
b_val = 1 + 2 * alpha;
c_val = -alpha;

% Source term coefficient
S_fac = (bbl_to_ft3 * dt) / (phi * ct * Vb);
S = Q' * S_fac;

%% ------------------------------------------------------------------------
% 3. Matrix Construction and Right-Hand Side (RHS)
%% ------------------------------------------------------------------------
a = zeros(nx,1);     % Sub-diagonal
b = zeros(nx,1);     % Main diagonal
c = zeros(nx,1);     % Super-diagonal
D = zeros(nx,1);     % RHS vector

P_old = pi * ones(nx,1);  % Initial pressures

% Left boundary condition: dp/dx = -0.15 psi/ft
flux_left = 2 * alpha * (0.15 * dx);

% Interior nodes (2 to nx-1)
a(2:nx-1) = a_val;
b(2:nx-1) = b_val;
c(2:nx-1) = c_val;
D(2:nx-1) = P_old(2:nx-1) + S(2:nx-1);

% Left boundary (pressure gradiant BC)
a(1) = 0;
b(1) = 1 + 2 * alpha;
c(1) = -2 * alpha;
D(1) = P_old(1) + S(1) + flux_left;

% Right boundary (no-flow BC)
a(nx) = -2 * alpha;
b(nx) = 1 + 2 * alpha;
c(nx) = 0;
D(nx) = P_old(nx) + S(nx);

%% ------------------------------------------------------------------------
% 4. Tri-Diagonal Matrix Algorithm (TDMA) 
%% ------------------------------------------------------------------------
cp = zeros(nx,1);
dp = zeros(nx,1);
P = zeros(nx,1);

% Forward elimination
cp(1) = c(1)/b(1);
dp(1) = D(1)/b(1);

for i = 2:nx
    denom = b(i) - a(i)*cp(i-1);
    if abs(denom) < 1e-10
        error('TDMA failed: near-zero denominator at node %d',i);
    end
    if i < nx
        cp(i) = c(i)/denom;
    end
    dp(i) = (D(i) - a(i)*dp(i-1)) / denom;
end

% Back substitution
P(nx) = dp(nx);
for i = nx-1:-1:1
    P(i) = dp(i) - cp(i)*P(i+1);
end

%% ------------------------------------------------------------------------
% 5. Results Table
%% ------------------------------------------------------------------------
Results = table((1:nx)', Q', P, ...
    'VariableNames', {'Block_Index','Q_STB_D','Final_Pressure_psi'});

disp('--- Final Pressure Distribution (after 200 days) ---');
disp(Results);

%% ------------------------------------------------------------------------
% 6. Plot: Pressure vs. Time
%% ------------------------------------------------------------------------
time = [0, dt];
P_plot = [P_old, P];

figure;
hold on;
title('Pressure vs. Time');
xlabel('Time (days)');
ylabel('Pressure (psi)');
grid on;

styles = {'-b','-r','-g','-k','-m','-c'};
for i = 1:nx
    plot(time, P_plot(i,:), styles{i}, 'LineWidth', 1.8, ...
        'Marker', 'o', 'MarkerFaceColor', styles{i}(2), ...
        'DisplayName', ['Block ', num2str(i), ' (Q=', num2str(Q(i)), ' STB/D)']);
end
legend('show', 'Location', 'best');
hold off;