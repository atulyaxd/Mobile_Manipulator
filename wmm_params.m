function params = wmm_params()
% WMM_PARAMS  Returns the physical parameters of the WMM.
%
% Configuration: Unicycle platform + 2-DOF planar revolute arm
% (matches the simulation in the paper, Section 4.2)
%
% State vector q = [qm1; qm2; x; y; theta; phi1; phi2]
%   qm1, qm2  - arm joint angles [rad]
%   x, y      - platform CoM position [m]
%   theta     - platform heading angle [rad]
%   phi1,phi2 - left/right wheel spin angles [rad]
%
% Control input u = [umobm1; umobm2; umobp]
%   umobm1, umobm2 - arm joint velocity inputs [rad/s]
%   umobp          - platform forward velocity input [m/s]

%% Arm geometry (2-DOF planar, all-revolute)
params.L1 = 0.4;    % link 1 length [m]
params.L2 = 0.3;    % link 2 length [m]

% Mounting offset: arm base w.r.t. platform origin
params.arm_offset_x = 0.0;    % [m]
params.arm_offset_y = 0.15;   % [m] (mounted on front of platform)

%% Unicycle platform geometry
% A unicycle has: 2 fixed wheels (left/right), 1 castor (passive)
params.wheel_radius = 0.075;    % r [m]
params.wheel_base   = 0.40;     % 2*b [m], distance between wheels

% For unicycle: degree of mobility delta_mob_p = 1 (forward only)
%               degree of steerability delta_st = 0
params.delta_mob_p = 1;
params.delta_st    = 0;
params.delta_mob_m = 2;   % arm has 2 DOF
params.delta_mob   = 3;   % total: delta_mob_m + delta_mob_p

%% Platform mass/inertia (for dynamic model, Section 3.3)
params.m_platform = 20.0;    % [kg]
params.I_platform = 1.5;     % moment of inertia about z [kg.m^2]

%% Arm mass/inertia
params.m1 = 2.0;     % link 1 mass [kg]
params.m2 = 1.5;     % link 2 mass [kg]
params.lc1 = params.L1/2;   % CoM of link 1 from joint 1 [m]
params.lc2 = params.L2/2;   % CoM of link 2 from joint 2 [m]
params.I1  = params.m1 * params.L1^2 / 12;   % [kg.m^2]
params.I2  = params.m2 * params.L2^2 / 12;

%% Control gains
params.K_task   = 2.0;    % operational task gain
params.K_null   = 0.8;    % null-space (redundancy) gain
params.K_force  = 5.0;    % force control gain (constrained phase)

%% Actuator limits (Section 4.1, Eq. 29)
params.u_max = [1.5; 1.5; 0.3];    % [rad/s; rad/s; m/s]

%% Potential function parameters (Section 4.1)
params.d_obs_activate   = 0.35;    % obstacle avoidance activation distance [m]
params.d_obs_min        = 0.10;    % minimum safe distance to obstacle [m]
params.manip_thresh     = 0.05;    % manipulability lower threshold
params.joint_lim_thresh = 0.2;     % [rad] joint limit buffer

%% Joint limits [rad]
params.qm_min = [-pi+0.1; -pi+0.1];
params.qm_max = [ pi-0.1;  pi-0.1];

%% Contact / impact reduction (Section 4.2)
params.e_restitution  = 0.2;      % restitution coefficient
params.impact_Kf      = 5.0;      % impact force gain
params.contact_normal = [1; 0];   % normal to contact surface (x-direction)

%% Dimension bookkeeping
params.nm  = 2;    % manipulator DOFs
params.mp  = 3;    % platform location params: [x, y, theta]
params.N_wheels = 2;   % number of spinning wheels (unicycle)
params.n   = 7;    % total size of q: nm + mp + N_wheels
params.ndof = params.delta_mob;   % = 3

end
