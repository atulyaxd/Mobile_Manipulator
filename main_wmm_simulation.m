%% =========================================================
%  WHEELED MOBILE MANIPULATOR (WMM) - Reactive Control
%  Based on: Padois, Fourquet, Chiron (2006)
%  "Kinematic and dynamic model-based control of WMM:
%   a unified framework for reactive approaches"
%
%  Configuration: Unicycle platform + 2-DOF planar arm
%  (matches the paper's simulation setup, Section 4.2)
% =========================================================
clear; clc; close all;

%% --- Robot Parameters ---
params = wmm_params();

%% --- Simulation Settings ---
dt      = 0.01;          % time step [s]
T_end   = 60;            % total sim time [s]
t_vec   = 0:dt:T_end;
N       = length(t_vec);

%% --- Initial State ---
% q = [qm1; qm2; x; y; theta; phi1; phi2]
%   qm1, qm2  : arm joint angles [rad]
%   x, y      : platform position [m]
%   theta     : platform heading [rad]
%   phi1,phi2 : wheel spin angles [rad] (unicycle has 2 wheels)
q = [pi/4; pi/4; 0; 0; 0; 0; 0];   % initial configuration
dq = zeros(7,1);                     % initial velocities

%% --- Goal / Operational Trajectory ---
% Two tasks: (1) reach a pre-impact point, (2) constrained surface motion
xi_goal_1 = [-1.5; 0.5];     % target EE position [m] (free space)
xi_goal_2 = [-2.0; 0.5];     % target along surface (constrained)
mission_phase = 1;            % 1=free-space, 2=contact, 3=constrained

%% --- Obstacle Definition (discovered online, not pre-planned) ---
obstacles = [
    -0.5,  0.3;
    -0.8,  0.0;
    -1.1,  0.4;
    -1.3, -0.1;
    -0.3, -0.2;
];   % [x, y] positions

%% --- Storage ---
q_hist      = zeros(7, N);
xi_hist     = zeros(2, N);
u_hist      = zeros(3, N);   % [umobm1; umobm2; umobp]
P_hist      = zeros(1, N);
phase_hist  = zeros(1, N);
xi_ref_hist = zeros(2, N);

%% --- Contact Transition Settings (Section 4.2) ---
contact_dist_thresh = 0.12;  % [m] activate impact-reduction potential
contact_made = false;
t_contact = NaN;
F_normal_hist = zeros(1, N);

%% --- Main Simulation Loop ---
fprintf('Running WMM simulation (T=%.0fs, dt=%.3fs)...\n', T_end, dt);

for k = 1:N
    t = t_vec(k);

    % --- Forward Kinematics ---
    xi  = fwd_kinematics(q, params);          % EE position [2x1]
    J   = jacobian_wmm(q, params);            % 2x3 reduced Jacobian J_bar
    S   = motion_compat_matrix(q, params);    % 7x3 S(qp)

    % --- Mission Phase Logic ---
    dist_to_surface = norm(xi - xi_goal_1);
    if mission_phase == 1 && dist_to_surface < contact_dist_thresh && ~contact_made
        mission_phase = 2;   % activate contact-reduction potential
    end
    if mission_phase == 2 && dist_to_surface < 0.02
        contact_made = true;
        t_contact = t;
        mission_phase = 3;
    end

    % --- Operational Reference Velocity (z_dot_ref) ---
    [xi_ref, dxi_ref] = operational_trajectory(t, xi, mission_phase, ...
                          xi_goal_1, xi_goal_2, params);

    % --- Active Secondary Constraint (Section 4.1) ---
    [P, gradP, constraint_id] = active_constraint(q, xi, obstacles, ...
                                  mission_phase, params);

    % --- Kinematic Control Law (Eq. 20) ---
    u = kinematic_control(J, dxi_ref, q, P, gradP, params);

    % --- Actuator Scaling (Eq. 29) ---
    u = scale_actuators(u, J, dxi_ref, q, params);

    % --- Integrate state: q_dot = S(qp)*u ---
    dq = S * u;
    q  = q + dq * dt;
    % Wrap heading angle
    q(5) = wrapToPi(q(5));

    % --- Contact force simulation (Section 4.2) ---
    F_normal = 0;
    if contact_made && t > t_contact
        F_normal = simulate_contact_force(t, t_contact, mission_phase, params);
    end

    % --- Store ---
    q_hist(:,k)      = q;
    xi_hist(:,k)     = xi;
    u_hist(:,k)      = u;
    P_hist(k)        = P;
    phase_hist(k)    = mission_phase;
    xi_ref_hist(:,k) = xi_ref;
    F_normal_hist(k) = F_normal;
end

fprintf('Simulation complete.\n');

%% --- Plot Results ---
plot_results(t_vec, q_hist, xi_hist, u_hist, P_hist, phase_hist, ...
             xi_ref_hist, F_normal_hist, obstacles, params);
