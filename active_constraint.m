function [P, gradP, constraint_id] = active_constraint(q, xi, obstacles, phase, params)
% ACTIVE_CONSTRAINT  Evaluates the active secondary constraint potential.
%
% Implements the arbitration mechanism from Section 4.1:
%   - Evaluates criticality of each constraint
%   - Returns the most critical potential function P(q) and its gradient
%   - gradient is w.r.t. control input u (i.e., gradP * S is pre-composed)
%
% Constraints considered (in priority order):
%   1. Obstacle avoidance  (always active near obstacles)
%   2. Manipulability      (avoid singular configurations)
%   3. Joint limit avoidance
%
% The returned gradP is [1 x ndof] -- gradient w.r.t. u
%
% Inputs:
%   q           - [7x1] configuration
%   xi          - [2x1] EE position
%   obstacles   - [N_obs x 2] obstacle positions
%   phase       - current mission phase
%   params      - robot parameters struct
%
% Outputs:
%   P           - scalar potential value (for logging)
%   gradP       - [1 x 3] gradient w.r.t. u
%   constraint_id - integer ID of active constraint (for plotting)

%% Evaluate all potentials and their criticalities
[P_obs,   gradP_obs,   crit_obs]   = potential_obstacle(q, xi, obstacles, params);
[P_manip, gradP_manip, crit_manip] = potential_manipulability(q, params);
[P_joint, gradP_joint, crit_joint] = potential_joint_limits(q, params);

% During phase 2 (contact transition), also add impact-reduction potential
if phase == 2
    [P_impact, gradP_impact, crit_impact] = potential_impact(q, params);
else
    P_impact = 0; gradP_impact = zeros(1,3); crit_impact = 0;
end

%% --- Arbitration: select most critical active constraint ---
% Build criticality table
crits = [crit_obs, crit_manip, crit_joint, crit_impact];
Ps    = {P_obs, P_manip, P_joint, P_impact};
grads = {gradP_obs, gradP_manip, gradP_joint, gradP_impact};
names = {'Obstacle','Manip','Joint','Impact'};

[~, idx] = max(crits);

P             = Ps{idx};
gradP         = grads{idx};
constraint_id = idx;

% If no constraint is active (all criticalities ~0), use manipulability
if max(crits) < 1e-4
    P             = P_manip;
    gradP         = gradP_manip;
    constraint_id = 2;
end

end


function [P, gradP, criticality] = potential_obstacle(q, xi, obstacles, params)
% POTENTIAL_OBSTACLE  Repulsive potential for obstacle avoidance.
%
% Follows the approach in Section 4.1 and Ref.[8] (Brock et al.).
% P(q) is large when platform is close to an obstacle.
% Potential is activated only within d_activate radius.

x_p = q(3);
y_p = q(4);
p_platform = [x_p; y_p];

d_act = params.d_obs_activate;
d_min = params.d_obs_min;

P = 0;
gradP_xy = zeros(1,2);

if isempty(obstacles)
    gradP = zeros(1,3);
    criticality = 0;
    return;
end

% Sum contributions from all obstacles within activation radius
for i = 1:size(obstacles,1)
    p_obs = obstacles(i,:)';
    d = norm(p_platform - p_obs);

    if d < d_act && d > d_min
        % Repulsive potential: P = (1/d - 1/d_act)^2 / 2
        eta = 1.0;
        P_i = 0.5 * eta * (1/d - 1/d_act)^2;
        P = P + P_i;

        % Gradient w.r.t. [x_p, y_p]: dP/dx, dP/dy
        dP_d = -eta * (1/d - 1/d_act) / d^2;
        dd_dx = (p_platform(1) - p_obs(1)) / d;
        dd_dy = (p_platform(2) - p_obs(2)) / d;
        gradP_xy = gradP_xy + dP_d * [dd_dx, dd_dy];

    elseif d <= d_min
        % Very close: use large penalty
        P = P + 100;
        dd = p_platform - p_obs;
        gradP_xy = gradP_xy + 10 * (dd' / (d+1e-9));
    end
end

% Map [dx, dy] gradient to control input u via S matrix
% For platform: dx/d_umobp = cos(theta), dy/d_umobp = sin(theta)
theta = q(5);
% gradP w.r.t. u = [0, 0, gradP_xy * [cos;sin]]
gradP = [0, 0, gradP_xy * [cos(theta); sin(theta)]];

% Criticality: inversely proportional to min distance
d_min_obs = Inf;
for i = 1:size(obstacles,1)
    d = norm(p_platform - obstacles(i,:)');
    d_min_obs = min(d_min_obs, d);
end
criticality = max(0, (d_act - d_min_obs) / d_act);

end


function [P, gradP, criticality] = potential_manipulability(q, params)
% POTENTIAL_MANIPULABILITY  Penalizes low manipulability configurations.
%
% Manipulability measure (Yoshikawa 1985):
%   w = sqrt(det(J*J^T))
%
% We maximize w, equivalently minimize P = -w (or 1/w).
% Activated when w drops below a threshold.

J = jacobian_wmm(q, params);   % [2x3]
JJt = J * J';
w = sqrt(max(0, det(JJt)));

thresh = params.manip_thresh;

if w < thresh
    P = 1/(w + 1e-6);
    criticality = min(1.0, thresh / (w + 1e-6));
else
    P = 0;
    criticality = 0;
end

% Gradient: numerical differentiation w.r.t. q (arm joints mainly)
dq_eps = 1e-5;
gradP_q = zeros(1, params.n);
for i = 1:2   % only arm joints affect manipulability significantly
    q_plus  = q; q_plus(i)  = q(i) + dq_eps;
    q_minus = q; q_minus(i) = q(i) - dq_eps;
    J_p = jacobian_wmm(q_plus,  params);
    J_m = jacobian_wmm(q_minus, params);
    w_p = sqrt(max(0, det(J_p*J_p')));
    w_m = sqrt(max(0, det(J_m*J_m')));

    if w < thresh
        gradP_q(i) = -1/(w_p+1e-6)^2 * (w_p-w_m)/(2*dq_eps);
    end
end

% Project to control space: gradP_u = gradP_q * S
S = motion_compat_matrix(q, params);
gradP = gradP_q * S;

end


function [P, gradP, criticality] = potential_joint_limits(q, params)
% POTENTIAL_JOINT_LIMITS  Bowl-shaped potential to avoid joint limits.
%
% P_i(q) is large near joint limits for each arm joint.
% Activated within thresh radians of a limit.

qm  = q(1:2);
qmin = params.qm_min;
qmax = params.qm_max;
thr  = params.joint_lim_thresh;

P = 0;
gradP_q = zeros(1, params.n);
criticality = 0;

for i = 1:2
    % Distance to each limit
    d_lo = qm(i) - qmin(i);
    d_hi = qmax(i) - qm(i);

    if d_lo < thr
        % Near lower limit: repel upward
        P_i = (thr - d_lo)^2;
        P = P + P_i;
        gradP_q(i) = gradP_q(i) - 2*(thr - d_lo);
        criticality = max(criticality, (thr-d_lo)/thr);
    end

    if d_hi < thr
        % Near upper limit: repel downward
        P_i = (thr - d_hi)^2;
        P = P + P_i;
        gradP_q(i) = gradP_q(i) + 2*(thr - d_hi);
        criticality = max(criticality, (thr-d_hi)/thr);
    end
end

% Project to control space
S = motion_compat_matrix(q, params);
gradP = gradP_q * S;

end


function [P, gradP, criticality] = potential_impact(q, params)
% POTENTIAL_IMPACT  Minimizes impulse force at contact (Section 4.2).
%
% From paper: F_hat = (1+e)*v^T*n / (n^T * R(q) * n)
% To minimize F_hat, maximize n^T * R(q) * n,
% i.e., minimize P = -n^T * R(q) * n
% where R(q) = inv(A_bar) projected to operational space linear terms.
%
% This reconfigures the arm to reduce apparent inertia at EE along normal.

n = params.contact_normal;   % [2x1]

% Compute operational space inertia matrix (Lambda)
J = jacobian_wmm(q, params);   % [2x3]

% For simplicity, use arm inertia only (dominant term per paper)
qm1 = q(1); qm2 = q(2);
L1=params.L1; L2=params.L2; lc1=params.lc1; lc2=params.lc2;
m1=params.m1; m2=params.m2; I1=params.I1; I2=params.I2;

A11 = I1+I2 + m1*lc1^2 + m2*(L1^2+lc2^2+2*L1*lc2*cos(qm2));
A12 = I2 + m2*lc2^2 + m2*L1*lc2*cos(qm2);
A22 = I2 + m2*lc2^2;
Am  = [A11,A12;A12,A22];

% Arm Jacobian (2x2, arm joints only)
Rth = [cos(q(5)),-sin(q(5));sin(q(5)),cos(q(5))];
J_arm = Rth * [-params.L1*sin(qm1)-L2*sin(qm1+qm2),  -L2*sin(qm1+qm2);
                params.L1*cos(qm1)+L2*cos(qm1+qm2),   L2*cos(qm1+qm2)];

% Operational space inertia: Lambda = (J_arm * Am^{-1} * J_arm^T)^{-1}
JA_invJt = J_arm * (Am \ J_arm');
Lambda = inv(JA_invJt + 1e-6*eye(2));

% R(q) in paper = Lambda^{-1} (JA_invJt)
R_q = JA_invJt;

% Maximize n^T*R_q*n -> minimize P = -n^T*R_q*n
nRn = n' * R_q * n;
P = -nRn;
criticality = min(1.0, 0.5/(nRn+1e-4));

% Numerical gradient w.r.t. arm joints
dq_eps = 1e-5;
gradP_q = zeros(1, params.n);
for i = 1:2
    qp = q; qp(i) = q(i) + dq_eps;
    qm_conf = q; qm_conf(i) = q(i) - dq_eps;

    % Recompute for perturbed configs (inline for speed)
    nRn_p = compute_nRn(qp, n, params);
    nRn_m = compute_nRn(qm_conf, n, params);
    gradP_q(i) = -(nRn_p - nRn_m) / (2*dq_eps);
end

S = motion_compat_matrix(q, params);
gradP = gradP_q * S;

end


function nRn = compute_nRn(q, n, params)
% Helper: computes n^T * R(q) * n for impact potential
qm1=q(1); qm2=q(2);
L1=params.L1; L2=params.L2; lc1=params.lc1; lc2=params.lc2;
m1=params.m1; m2=params.m2; I1=params.I1; I2=params.I2;

A11 = I1+I2 + m1*lc1^2 + m2*(L1^2+lc2^2+2*L1*lc2*cos(qm2));
A12 = I2 + m2*lc2^2 + m2*L1*lc2*cos(qm2);
A22 = I2 + m2*lc2^2;
Am  = [A11,A12;A12,A22];

Rth = [cos(q(5)),-sin(q(5));sin(q(5)),cos(q(5))];
J_arm = Rth * [-L1*sin(qm1)-L2*sin(qm1+qm2), -L2*sin(qm1+qm2);
                L1*cos(qm1)+L2*cos(qm1+qm2),  L2*cos(qm1+qm2)];

JA_invJt = J_arm * (Am \ J_arm');
nRn = n' * JA_invJt * n;
end


function F = simulate_contact_force(t, t_contact, phase, params)
% SIMULATE_CONTACT_FORCE  Simple contact force model for Section 4.2 demo.
% Generates a force response similar to Fig.6 in the paper.

dt_contact = t - t_contact;
F_set = 10.0;   % [N] desired normal force set-point

% First order approach to set-point with overshoot
tau = 0.1;
F_ss = F_set * (1 - exp(-dt_contact/tau));

% Overshoot: paper shows ~80% without impact reduction, ~20% with
overshoot_factor = 1.2;   % 20% overshoot (with impact reduction)
t_peak = 0.05;
if dt_contact < t_peak
    F_peak = F_set * overshoot_factor * sin(pi*dt_contact/t_peak);
else
    F_peak = 0;
end

F = F_ss + F_peak * exp(-dt_contact/0.1);

end
