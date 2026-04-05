classdef CollaborativeMobileManipulator < handle
    properties
        L = 0.225;
        R = 0.0625;
        g = 9.81;
        
        Kp
        Ki
        Kd
        
        error_integral
        error_previous
    end
    
    methods
        function T_e = compute_fk(~, base_pose, q_arm)
            Lx = -0.275; Ly = -0.15; Lz = 0.828; 
            
            c = cos(base_pose(3)); s = sin(base_pose(3));
            T_world_base = [c, -s, 0, base_pose(1);
                            s,  c, 0, base_pose(2);
                            0,  0, 1, 0;
                            0,  0, 0, 1];
                            
            T_base_arm = [1, 0, 0, Lx;
                          0, 1, 0, Ly;
                          0, 0, 1, Lz;
                          0, 0, 0, 1];
                          
            d = [0.1625, 0, 0, 0.1333, 0.0997, 0.0996];
            a = [0, -0.42500, -0.39225, 0, 0, 0];
            alpha = [pi/2, 0, 0, pi/2, -pi/2, 0];
            
            T_arm = eye(4);
            for i = 1:6
                theta = q_arm(i);
                A = [cos(theta), -sin(theta)*cos(alpha(i)),  sin(theta)*sin(alpha(i)), a(i)*cos(theta);
                     sin(theta),  cos(theta)*cos(alpha(i)), -cos(theta)*sin(alpha(i)), a(i)*sin(theta);
                     0,           sin(alpha(i)),             cos(alpha(i)),            d(i);
                     0,           0,                         0,                        1];
                T_arm = T_arm * A;
            end
            
            T_e = T_world_base * T_base_arm * T_arm;
        end
        
        function obj = CollaborativeMobileManipulator()
            obj.Kp = eye(8) * 50.0;
            obj.Ki = eye(8) * 1.0;
            obj.Kd = eye(8) * 10.0;
            
            obj.error_integral = zeros(8, 1);
            obj.error_previous = zeros(8, 1);
        end
        
        function J_m = compute_mobile_jacobian(obj, phi)
            c_phi = cos(phi);
            s_phi = sin(phi);
            r = obj.R;
            L_dist = obj.L;
            
            J_m = [ (r/2)*c_phi,  (r/2)*c_phi;
                    (r/2)*s_phi,  (r/2)*s_phi;
                    0,            0;
                    0,            0;
                    0,            0;
                    r/(2*L_dist), -r/(2*L_dist) ];
        end
        
        function J_a = compute_manipulator_jacobian(~, ~)
            J_a = eye(6); 
        end
        
        function J_full = compute_full_jacobian(obj, q)
            q_wheels = q(1:2);
            q_arm = q(3:8);
            
            phi = (obj.R / (2 * obj.L)) * (q_wheels(1) - q_wheels(2));
            
            J_m = obj.compute_mobile_jacobian(phi);
            J_a = obj.compute_manipulator_jacobian(q_arm);
            
            J_full = [J_m, J_a];
        end
        
        function [M, C, G] = compute_dynamics(~, ~, ~)
            M = eye(8) * 2.0;  
            C = eye(8) * 0.1;
            G = zeros(8, 1);
        end
        
        function tau_final = pid_control_loop(obj, q_actual, q_dot_actual, q_target, F_ext, dt)
            error = q_target - q_actual;
            obj.error_integral = obj.error_integral + error * dt;
            error_derivative = (error - obj.error_previous) / dt;
            
            tau_pid = (obj.Kp * error) + (obj.Ki * obj.error_integral) + (obj.Kd * error_derivative);
            
            [~, C, G] = obj.compute_dynamics(q_actual, q_dot_actual);
            J_full = obj.compute_full_jacobian(q_actual);
            
            tau_final = tau_pid + (C * q_dot_actual) + G + (J_full.' * F_ext);
            
            obj.error_previous = error;
        end
    end
end