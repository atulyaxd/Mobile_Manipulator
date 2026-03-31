function [A_bar, C_bar, g_bar] = dynamic_model(q, dq, params)
% DYNAMIC_MODEL  Constraint-consistent dynamic model of the WMM.
%
% Implements Eq.(27) from the paper:
%   A_bar(q)*u_dot + C_bar(q,q_dot)*u + g_bar(q) + B_bar(q)^T*fc = Gamma_bar
%
% The "bar" (constraint-consistent) matrices are obtained by:
%   A_bar = S^T * A * S          (Eq.27, ndof x ndof)
%   C_bar = S^T * A * S_dot + S^T * C * S
%   g_bar = S^T * g(q)
%
% These matrices let us compute the torque needed to fully compensate
% the system dynamics for a desired motion (u, u_dot).
%
% Inputs:
%   q      - [7x1] configuration vector
%   dq     - [7x1] generalized velocity vector
%   params - robot parameters struct
%
% Outputs:
%   A_bar  - [3x3] constraint-consistent inertia matrix
%   C_bar  - [3x3] constraint-consistent Coriolis/centrifugal matrix
%   g_bar  - [3x1] constraint-consistent gravity vector

qm1   = q(1);
qm2   = q(2);
theta = q(5);

dqm1  = dq(1);
dqm2  = dq(2);

m1  = params.m1;   m2  = params.m2;
L1  = params.L1;   L2  = params.L2;
lc1 = params.lc1;  lc2 = params.lc2;
I1  = params.I1;   I2  = params.I2;
mp  = params.m_platform;
Ip  = params.I_platform;
g   = 9.81;   % gravity [m/s^2] -- arm is planar in vertical plane if needed
              % For horizontal planar arm: g contributions = 0
              % (paper uses planar arm; we include for generality)

%% --- Full inertia matrix A(q) [7x7] ---
% Structured as per Section 3.3 decomposition:
%   [ Am(qm)        A_p/m(q)^T  0  ]
%   [ A_p/m(q)      Ap_bar(q)   0  ]
%   [ 0             0           Iw ]
% where Iw = wheel inertia terms (small, often neglected)

% Arm inertia (2-DOF planar, standard manipulator dynamics)
% A_11: inertia seen at joint 1
A11 = I1 + I2 + m1*lc1^2 + m2*(L1^2 + lc2^2 + 2*L1*lc2*cos(qm2));
% A_12 = A_21: coupling between joints
A12 = I2 + m2*lc2^2 + m2*L1*lc2*cos(qm2);
% A_22: inertia seen at joint 2
A22 = I2 + m2*lc2^2;

Am = [A11, A12; A12, A22];   % 2x2 arm inertia matrix

% Platform inertia (unicycle treated as point mass + rotational)
% Ap = diag([mp, mp, Ip]) but in the constraint-consistent form
% for unicycle, only the forward direction matters (1-DOF)
Ap_full = diag([mp, mp, Ip]);   % 3x3 platform inertia in [x,y,theta] coords

% Cross-coupling: platform acceleration affects arm inertia
% Simplified: contribution from arm mass carried by platform
m_arm_total = m1 + m2;
A_cross = m_arm_total * eye(2,3);   % simplified coupling [2x3]

% Full A matrix (7x7) - simplified block diagonal for this configuration
A_full = blkdiag(Am, Ap_full, diag([0.01, 0.01]));  % wheel inertia ~0

%% --- Coriolis and Centrifugal matrix C(q,q_dot) [7x7] ---
% For 2-DOF arm, standard Coriolis terms:
h = -m2 * L1 * lc2 * sin(qm2);   % Coriolis coefficient

C_arm = [h*dqm2,        h*(dqm1+dqm2);
         -h*dqm1,       0             ];

% Platform Coriolis (unicycle on flat ground: centrifugal negligible)
C_full = blkdiag(C_arm, zeros(3), zeros(2));

%% --- Gravity vector g(q) [7x1] ---
% For horizontal planar arm: gravity acts perpendicular to motion -> 0
% For vertical plane arm (uncomment if needed):
% g_arm = [ (m1*lc1 + m2*L1)*g*cos(qm1) + m2*lc2*g*cos(qm1+qm2);
%            m2*lc2*g*cos(qm1+qm2) ];
g_arm = [0; 0];   % horizontal planar arm assumption
g_full = [g_arm; 0; 0; 0; 0; 0];

%% --- Compute constraint-consistent ("bar") quantities ---
% Using S(qp) from motion_compat_matrix:
S = motion_compat_matrix(q, params);

% A_bar = S^T * A * S  (ndof x ndof = 3x3)
A_bar = S' * A_full * S;

% S_dot: time derivative of S (depends on theta_dot for unicycle)
% For unicycle S: only S(3,3)=cos(theta), S(4,3)=sin(theta) depend on theta
dtheta = dq(5);
S_dot = zeros(7, 3);
S_dot(3,3) = -sin(theta) * dtheta;
S_dot(4,3) =  cos(theta) * dtheta;

% C_bar = S^T*(A*S_dot + C*S)
C_bar = S' * (A_full * S_dot + C_full * S);

% g_bar = S^T * g
g_bar = S' * g_full;

end


function Gamma_op = compute_torques(q, dq, u, du, fc, params)
% COMPUTE_TORQUES  Computes actuation torques to compensate dynamics.
%
% Implements Eq.(28):
%   Gamma_bar_op = A_bar*u_dot + C_bar*u + g_bar + B_bar^T*fc
%
% Then: Gamma_op = M_bar^+ * Gamma_bar_op
%
% This is used when torque-based (dynamic) control is needed.

[A_bar, C_bar, g_bar] = dynamic_model(q, dq, params);
B_bar = jacobian_wmm(q, params);   % reuse J_bar as B_bar (EE task)

Gamma_bar_op = A_bar*du + C_bar*u + g_bar + B_bar'*fc;

% M_bar = S^T * M (actuation distribution)
% For simplicity: assume all ndof inputs are directly actuated -> M_bar = I
Gamma_op = Gamma_bar_op;   % direct assignment (fully actuated assumption)

end
