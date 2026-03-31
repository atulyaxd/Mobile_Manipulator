function xi = fwd_kinematics(q, params)
% FWD_KINEMATICS  Computes end-effector position in world frame.
%
% Implements Eq.(5) from the paper:  xi = f(xi_p, qm)
%
% The EE position is obtained by composing:
%   1. Platform pose (x, y, theta) in world frame R
%   2. Arm base offset in platform frame Rp
%   3. 2-DOF planar arm FK in platform frame
%
% Inputs:
%   q      - [7x1] configuration vector [qm1;qm2;x;y;theta;phi1;phi2]
%   params - robot parameters struct
%
% Output:
%   xi     - [2x1] EE position in world frame [xe; ye]

qm1   = q(1);
qm2   = q(2);
x     = q(3);
y     = q(4);
theta = q(5);

L1  = params.L1;
L2  = params.L2;
ax  = params.arm_offset_x;
ay  = params.arm_offset_y;

% Rotation matrix of platform in world: R(theta)
Rth = [cos(theta), -sin(theta);
       sin(theta),  cos(theta)];

% Arm base position in world frame
p_base_world = [x; y] + Rth * [ax; ay];

% EE position in platform frame (2-DOF planar arm)
% Note: joint angles are measured in platform frame
p_EE_platform = [L1*cos(qm1) + L2*cos(qm1+qm2);
                 L1*sin(qm1) + L2*sin(qm1+qm2)];

% EE position in world frame
xi = p_base_world + Rth * p_EE_platform;

end


function J = jacobian_wmm(q, params)
% JACOBIAN_WMM  Computes the reduced Jacobian J_bar(q) of the WMM.
%
% Implements Eq.(6) combined with Eq.(18)-(19):
%   xi_dot = J_bar(q) * u
%
% where u = [umobm1; umobm2; umobp] is the control input vector.
%
% The full Jacobian J(q) relates xi_dot = J(q)*q_dot (Eq.6).
% After substituting q_dot = S(qp)*u (Eq.15), we get J_bar = J*S.
%
% For the unicycle+2DOF arm:
%   - Arm contribution: partial derivatives w.r.t. qm1, qm2
%   - Platform contribution: via the unicycle motion model
%
% Inputs:
%   q      - [7x1] configuration vector
%   params - robot parameters struct
%
% Output:
%   J      - [2x3] reduced Jacobian matrix (m=2 operational, ndof=3)

qm1   = q(1);
qm2   = q(2);
x     = q(3);
y     = q(4);
theta = q(5);

L1  = params.L1;
L2  = params.L2;
ax  = params.arm_offset_x;
ay  = params.arm_offset_y;

Rth = [cos(theta), -sin(theta);
       sin(theta),  cos(theta)];

%% --- Arm Jacobian columns (w.r.t. qm1 and qm2) ---
% d(xi)/d(qm1): both links move
d_xi_qm1 = Rth * [-L1*sin(qm1) - L2*sin(qm1+qm2);
                    L1*cos(qm1) + L2*cos(qm1+qm2)];

% d(xi)/d(qm2): only distal link moves
d_xi_qm2 = Rth * [-L2*sin(qm1+qm2);
                    L2*cos(qm1+qm2)];

%% --- Platform contribution (unicycle mobility, Eq.11) ---
% For unicycle: Sigma(beta_c) = [1; 0; 0] in the platform frame
% meaning platform moves only in its heading direction.
% The EE moves with the platform as a rigid body.
%
% d(xi)/d(platform_forward_motion):
%   = R(theta)*[1;0]  + d/d_forward( R(theta)*p_EE_platform )
%   The second term is zero (arm config unchanged by platform motion)
%   plus: the heading changes with platform rotation, but for
%   unicycle forward motion u_mobp = v (forward speed), theta_dot = 0.
%   So d(xi)/d(umobp) = R(theta)*[1;0]

% Heading derivative of arm base offset
d_xi_theta_base = [-sin(theta)*ax - cos(theta)*ay;
                    cos(theta)*ax - sin(theta)*ay];

% For unicycle S matrix: q_dot_x = cos(theta)*u_mobp
%                        q_dot_y = sin(theta)*u_mobp
%                        q_dot_theta = 0  (no rotation from forward motion alone)
% So platform column of J_bar = [cos(theta); sin(theta)]
d_xi_umobp = [cos(theta); sin(theta)];

%% --- Assemble J_bar [2 x 3] ---
% Columns: [d/d_umobm1, d/d_umobm2, d/d_umobp]
J = [d_xi_qm1, d_xi_qm2, d_xi_umobp];

end


function S = motion_compat_matrix(q, params)
% MOTION_COMPAT_MATRIX  Computes S(qp) from the paper (Eq.15).
%
% S(qp) maps control inputs u to generalized velocities q_dot:
%   q_dot = S(qp) * u
%
% For unicycle + 2-DOF arm:
%   u = [umobm1; umobm2; umobp]
%   q = [qm1; qm2; x; y; theta; phi1; phi2]
%
% From paper Eq.(15), S has the block structure:
%   [ I_nm          0           0     ]   <- arm joints
%   [ 0         R(theta)*Sigma  0     ]   <- platform location xi_p
%   [ 0         -J2^{-1}J1*Sig 0     ]   <- wheel spins phi
%   [ 0              0          I_dst ]   <- steerable (none for unicycle)
%
% Unicycle Sigma = [1; 0] (moves forward in heading direction)
% giving xi_p_dot = R(theta)*[1;0]*u_mobp = [cos;sin;0]*u_mobp

theta = q(5);
r     = params.wheel_radius;
b     = params.wheel_base / 2;   % half wheel-base

% Rotation sub-matrix for platform motion (unicycle constraint)
% q_dot_x = cos(theta)*u_mobp
% q_dot_y = sin(theta)*u_mobp
% q_dot_theta = 0   (unicycle forward motion doesn't change heading)
% (turning is handled by differential wheel speed, but here umobp is
%  the single mobility input; heading is changed via redundancy or
%  steering -- for unicycle we model it as a single-input platform)

% NOTE: For a true unicycle with differential drive, there is 1 mobility
% input (forward) and the heading evolves through wheel speed differences.
% Here we follow the paper's reduced model where u_mobp = forward speed.

% Wheel spinning: phi_dot = -J2^{-1} * J1 * Sigma * u_mobp
% For unicycle: J1 = [-sin(alpha+beta), cos(alpha+beta), b*cos(beta)]
%               For fixed wheels: alpha=0, beta=0 -> J1_row = [0, 1, b]
%               J2 = diag(r) -> scalar r per wheel
% Left wheel (alpha=pi/2):  J1_left  = [-1, 0, b] (approximately)
% Right wheel (alpha=-pi/2): J1_right = [ 1, 0, b]
% With Sigma = [1;0;0] (forward), J1*Sigma gives the non-slip phi_dot:
% phi1_dot = (1/r) * u_mobp   (forward motion spins both wheels equally)
% phi2_dot = (1/r) * u_mobp

S = zeros(params.n, params.ndof);

% Arm joint rows: identity for arm mobility inputs
S(1,1) = 1;    % qm1_dot = umobm1
S(2,2) = 1;    % qm2_dot = umobm2

% Platform location rows: unicycle constraint
S(3,3) = cos(theta);   % x_dot     = cos(theta)*umobp
S(4,3) = sin(theta);   % y_dot     = sin(theta)*umobp
S(5,3) = 0;            % theta_dot = 0 from forward motion
                        % (turning from wheel diff not modeled here)

% Wheel spin rows: rolling-without-slipping (Eq.12)
S(6,3) = 1/r;          % phi1_dot = umobp / r
S(7,3) = 1/r;          % phi2_dot = umobp / r

end
