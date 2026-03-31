function u = kinematic_control(J, dxi_ref, q, P, gradP, params)
% KINEMATIC_CONTROL  Computes control input using inverse kinematics.
%
% Implements Eq.(20) from the paper:
%   u = B_bar(q)^* * z_dot + (I - B_bar(q)^* * B_bar(q)) * u0
%
% where:
%   - First term: operational task (track desired EE velocity)
%   - Second term: null-space projection for secondary constraint
%
% The null-space term u0 is chosen to minimize potential P(q):
%   u0 = -K * (grad_P(q) * S(qp))^T * (I - B_bar^* B_bar)^T
%   (Eq. just before Eq.20 in paper, Section 3.2)
%
% Inputs:
%   J       - [2x3] reduced Jacobian J_bar(q)
%   dxi_ref - [2x1] desired operational velocity
%   q       - [7x1] configuration vector
%   P       - scalar potential function value
%   gradP   - [1x3] gradient of P w.r.t. u (control-space gradient)
%   params  - robot parameters struct
%
% Output:
%   u       - [3x1] control input vector [umobm1; umobm2; umobp]

ndof = params.ndof;   % = 3

%% --- Weighted Pseudo-inverse of J_bar ---
% Paper recommends using inertia matrix A_bar as weight (Section 3.2, 3.3).
% Here we use identity weight for the kinematic controller.
% (For dynamic case, replace W with A_bar from dynamic_model.m)
W = eye(ndof);

% Weighted pseudo-inverse: J^* = W^{-1} * J^T * (J * W^{-1} * J^T)^{-1}
% (Eq. after Eq.20, see also Ref.[19] in paper)
JWJt = J * (W \ J');
% Add small damping to avoid singularities (damped least squares)
lambda_damp = 1e-4;
J_pinv = (W \ J') / (JWJt + lambda_damp * eye(size(JWJt)));

%% --- Operational task term (primary task) ---
cop = J_pinv * dxi_ref;

%% --- Null-space projector ---
% N = I - J^* * J  (projects into kernel of J_bar)
N_proj = eye(ndof) - J_pinv * J;

%% --- Secondary task: gradient descent on potential P(q) ---
% u0 chosen so that P_dot = gradP * S * (I - J^* J) * u0 <= 0
% Optimal choice: u0 = -K * (gradP * N_proj)^T
K_null = params.K_null;
u0 = -K_null * (gradP * N_proj)';

%% --- Final control input ---
cred = N_proj * u0;
u = cop + cred;

end


function [xi_ref, dxi_ref] = operational_trajectory(t, xi, phase, ...
                               xi_goal_1, xi_goal_2, params)
% OPERATIONAL_TRAJECTORY  Generates reference EE position and velocity.
%
% Implements the trapezoidal velocity profile described in Section 4.2.
% Three phases:
%   Phase 1: Free-space motion toward xi_goal_1 (approach)
%   Phase 2: Approach with impact-reduction active (slow down)
%   Phase 3: Constrained motion along surface toward xi_goal_2

K_task = params.K_task;
v_max  = params.u_max(3) * 0.8;   % max EE speed [m/s]

switch phase
    case 1  % Free-space: proportional position error -> velocity ref
        e = xi_goal_1 - xi;
        dxi_ref = K_task * e;
        % Saturate to v_max
        v_norm = norm(dxi_ref);
        if v_norm > v_max
            dxi_ref = dxi_ref * v_max / v_norm;
        end
        xi_ref = xi + dxi_ref * 0.01;   % predicted ref

    case 2  % Contact transition: reduce speed for impact mitigation
        e = xi_goal_1 - xi;
        % Scale down velocity as EE approaches surface
        d = norm(e);
        scale = min(1.0, d / params.contact_dist_thresh);
        dxi_ref = K_task * e * scale * 0.3;   % reduced speed
        xi_ref = xi + dxi_ref * 0.01;

    case 3  % Constrained motion along surface (hybrid force/velocity)
        % Tangential direction: move toward xi_goal_2
        e = xi_goal_2 - xi;
        n = params.contact_normal;         % normal [1;0]
        t_dir = [0;1] - (n'*[0;1])*n;     % tangential direction
        t_dir = t_dir / (norm(t_dir)+1e-9);
        dxi_ref = K_task * (t_dir' * e) * t_dir * 0.5;
        xi_ref = xi + dxi_ref * 0.01;

    otherwise
        dxi_ref = zeros(2,1);
        xi_ref  = xi;
end

end


function u_scaled = scale_actuators(u, J, dxi_ref, q, params)
% SCALE_ACTUATORS  Scales redundancy term to respect actuator limits.
%
% Implements the alpha_s scaling from Section 4.1 (Eq.29).
% Ensures |cop + alpha_s * cred| <= u_max for all actuators.
%
% The operational term cop must satisfy |cop| <= u_max first.
% Then alpha_s scales cred maximally without violating limits.

u_max = params.u_max;

% Decompose u into operational + redundancy parts
W = eye(params.ndof);
JWJt = J * (W \ J');
lambda_damp = 1e-4;
J_pinv = (W \ J') / (JWJt + lambda_damp * eye(size(JWJt)));

cop  = J_pinv * dxi_ref;
cred = u - cop;

% Clamp cop to limits first
cop = min(max(cop, -u_max), u_max);

% Find largest alpha_s such that |cop + alpha_s*cred| <= u_max
alpha_max = 1.0;   % upper bound (Armijo-like)

cred_norm = abs(cred);
headroom  = u_max - abs(cop);
nonzero   = cred_norm > 1e-8;

if any(nonzero)
    alpha_candidates = headroom(nonzero) ./ cred_norm(nonzero);
    alpha_s = min([alpha_candidates; alpha_max]);
    alpha_s = max(alpha_s, 0);
else
    alpha_s = 1.0;
end

u_scaled = cop + alpha_s * cred;

% Final hard clamp (safety)
u_scaled = min(max(u_scaled, -u_max), u_max);

end
