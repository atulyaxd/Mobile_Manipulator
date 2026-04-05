robot = CollaborativeMobileManipulator();

robot.Kp = eye(8) * 40.0;
robot.Ki = eye(8) * 2.0;
robot.Kd = eye(8) * 15.0;

dt = 0.01;
time = 0:dt:10;
n_steps = length(time);

q = zeros(8, 1);
q_dot = zeros(8, 1);
base_pose = zeros(3, 1); 

q_target = [2.0; 2.0; pi/4; -pi/4; pi/4; 0; pi/4; 0];
% q_target = [10,10,pi/4, -pi/4, pi/4, 0, pi/4,0];
F_ext = zeros(6, 1); 

ee_path = zeros(3, n_steps);
v_linear = zeros(3, n_steps);
v_angular = zeros(3, n_steps);
q_history = zeros(8, n_steps);
error_history = zeros(8, n_steps);

for k = 1:n_steps
    tau = robot.pid_control_loop(q, q_dot, q_target, F_ext, dt);
    
    [M, C, G] = robot.compute_dynamics(q, q_dot);
    
    q_ddot = M \ (tau - C * q_dot - G); 
    
    q_dot = q_dot + q_ddot * dt;
    q = q + q_dot * dt;
    
    v_base = (robot.R / 2) * (q_dot(1) + q_dot(2));
    w_base = (robot.R / (2 * robot.L)) * (q_dot(1) - q_dot(2));
    
    base_pose(1) = base_pose(1) + v_base * cos(base_pose(3)) * dt;
    base_pose(2) = base_pose(2) + v_base * sin(base_pose(3)) * dt;
    base_pose(3) = base_pose(3) + w_base * dt;
    
    J_full = robot.compute_full_jacobian(q);
    X_dot = J_full * q_dot;
    
    T_ee = robot.compute_fk(base_pose, q(3:8));
    
    q_history(:,k) = q;
    error_history(:, k) = q_target - q;
    ee_path(:, k) = T_ee(1:3, 4);
    v_linear(:, k) = X_dot(1:3);
    v_angular(:, k) = X_dot(4:6);
end

%% Plotting the Results
figure('Name', 'Collaborative Mobile Manipulator - PID & Kinematics', 'Position', [100, 100, 1400, 800]);

subplot(2, 2, 1);
plot(time, q_history(3, :), 'b', 'LineWidth', 1.5); hold on;
plot(time, q_history(4, :), 'r', 'LineWidth', 1.5);         
yline(q_target(3), 'b--', 'Target J1 (Arm)', 'LineWidth', 1.5);
yline(q_target(4), 'r--', 'Target J2 (Arm)', 'LineWidth', 1.5);
grid on;
title('PID Effect: Joint Step Response');
xlabel('Time (s)'); ylabel('Angle (rad)');
legend('Actual J1', 'Actual J2', 'Location', 'best');

subplot(2, 2, 2);
plot3(ee_path(1, :), ee_path(2, :), ee_path(3, :), 'LineWidth', 2, 'Color', 'k');
grid on; hold on;
plot3(ee_path(1, 1), ee_path(2, 1), ee_path(3, 1), 'go', 'MarkerSize', 8, 'MarkerFaceColor', 'g'); 
plot3(ee_path(1, end), ee_path(2, end), ee_path(3, end), 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r'); 
title('End-Effector 3D Path');
xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
legend('Trajectory', 'Start', 'End', 'Location', 'best');
view(45, 30);

subplot(2, 2, 3);
plot(time, v_linear(1, :), 'r', 'LineWidth', 1.5); hold on;
plot(time, v_linear(2, :), 'g', 'LineWidth', 1.5);
plot(time, v_linear(3, :), 'b', 'LineWidth', 1.5);
grid on;
title('End-Effector Linear Velocity');
xlabel('Time (s)'); ylabel('Velocity (m/s)');
legend('v_x', 'v_y', 'v_z', 'Location', 'best');

subplot(2, 2, 4);
plot(time, v_angular(1, :), 'r', 'LineWidth', 1.5); hold on;
plot(time, v_angular(2, :), 'g', 'LineWidth', 1.5);
plot(time, v_angular(3, :), 'b', 'LineWidth', 1.5);
grid on;
title('End-Effector Angular Velocity');
xlabel('Time (s)'); ylabel('Angular Velocity (rad/s)');
legend('\omega_x', '\omega_y', '\omega_z', 'Location', 'best');