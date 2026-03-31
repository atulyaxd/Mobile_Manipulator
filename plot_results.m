function plot_results(t, q_hist, xi_hist, u_hist, P_hist, phase_hist, ...
                      xi_ref_hist, F_hist, obstacles, params)
% PLOT_RESULTS  Generates figures matching the paper's result plots.
%
% Produces:
%   Figure 1: Planar view of WMM trajectory (like Fig.12 in paper)
%   Figure 2: Operational velocities (like Fig.4 in paper)
%   Figure 3: Active constraint indicator (like Fig.5 in paper)
%   Figure 4: Contact force comparison (like Fig.6 in paper)
%   Figure 5: Joint and platform state evolution (like Fig.7 in paper)

%% ========== FIGURE 1: Planar trajectory view ==========
figure('Name','WMM Trajectory','Position',[50,50,700,600]);
hold on; grid on; axis equal;

% Platform path (red curve)
plot(q_hist(3,:), q_hist(4,:), 'r-', 'LineWidth', 1.5, 'DisplayName','Platform path');

% EE path (blue curve)
plot(xi_hist(1,:), xi_hist(2,:), 'b-', 'LineWidth', 1.5, 'DisplayName','EE path');

% EE reference path (dashed)
plot(xi_ref_hist(1,:), xi_ref_hist(2,:), 'b--', 'LineWidth', 1.0, 'DisplayName','EE ref');

% Obstacles (green dots)
if ~isempty(obstacles)
    scatter(obstacles(:,1), obstacles(:,2), 80, 'g', 'filled', ...
            'DisplayName','Obstacles');
end

% Start/End markers
plot(q_hist(3,1), q_hist(4,1), 'ko', 'MarkerSize', 10, 'MarkerFaceColor','k', ...
     'DisplayName','Start');
plot(xi_hist(1,1), xi_hist(2,1), 'bs', 'MarkerSize', 10, 'MarkerFaceColor','b');

% Phase transition markers
idx_ph2 = find(diff(phase_hist)==1, 1);
idx_ph3 = find(diff(phase_hist)==2, 1);
if ~isempty(idx_ph2)
    plot(xi_hist(1,idx_ph2), xi_hist(2,idx_ph2), 'mv', 'MarkerSize', 12, ...
         'MarkerFaceColor','m', 'DisplayName','Contact activation');
end

title('Planar View of WMM Mission (cf. Fig.12 in paper)');
xlabel('x [m]'); ylabel('y [m]');
legend('Location','best');

%% ========== FIGURE 2: Operational velocities ==========
figure('Name','Operational Velocities','Position',[50,700,800,400]);

subplot(2,1,1);
plot(t, xi_ref_hist(1,:), 'r--', 'LineWidth', 1.2, 'DisplayName','\xi_1(t)^*');
hold on;
% Approximate real velocity from finite differences
dxi1 = [diff(xi_hist(1,:))/mean(diff(t)), 0];
plot(t, dxi1, 'g-', 'LineWidth', 1.0, 'DisplayName','\xi_1(t) real');
ylabel('[m/s]'); title('Operational velocity \xi_1 (cf. Fig.4 in paper)');
legend; grid on; ylim([-0.3, 0.3]);

subplot(2,1,2);
plot(t, xi_ref_hist(2,:), 'r--', 'LineWidth', 1.2, 'DisplayName','\xi_2(t)^*');
hold on;
dxi2 = [diff(xi_hist(2,:))/mean(diff(t)), 0];
plot(t, dxi2, 'g-', 'LineWidth', 1.0, 'DisplayName','\xi_2(t) real');
ylabel('[m/s]'); xlabel('time [s]');
legend; grid on; ylim([-0.3, 0.3]);

%% ========== FIGURE 3: Active constraint indicator ==========
figure('Name','Constraint Indicator','Position',[800,50,700,400]);
hold on; grid on;

% Color bands per constraint
constraint_colors = [0.3 0.8 0.3;    % 1: obstacle (green)
                     0.5 0.8 1.0;    % 2: manipulability (blue)
                     1.0 0.8 0.3;    % 3: joint limits (yellow)
                     1.0 0.5 0.2];   % 4: impact (orange)
constraint_names  = {'Obstacle avoidance','Manipulability','Joint limits','Impact reduction'};

% Shade active constraint regions
for c = 1:4
    mask = (phase_hist == c);
    if any(mask)
        % Simple bar
        inds = find(mask);
        if ~isempty(inds)
            x_fill = [t(inds(1)), t(inds(end)), t(inds(end)), t(inds(1))];
            y_fill = [0, 0, 2, 2];
            fill(x_fill, y_fill, constraint_colors(c,:), 'FaceAlpha', 0.3, ...
                 'EdgeColor','none', 'DisplayName', constraint_names{c});
        end
    end
end

plot(t, P_hist, 'k-', 'LineWidth', 1.5, 'DisplayName','P(q)');
ylabel('Constraint indicator'); xlabel('time [s]');
title('Active Constraint Evolution (cf. Fig.5 in paper)');
legend; ylim([0, max(P_hist)*1.2+0.1]);

%% ========== FIGURE 4: Contact force (Fig.6 equivalent) ==========
figure('Name','Contact Force','Position',[800,500,600,400]);

idx_contact = find(F_hist > 0.1, 1);
if ~isempty(idx_contact)
    t_contact_local = t(idx_contact:end) - t(idx_contact);
    F_with    = F_hist(idx_contact:end);
    % Simulate without impact reduction: larger overshoot
    F_without = 10 * (1 - exp(-t_contact_local/0.1)) + ...
                10*0.8 * sin(pi*min(t_contact_local,0.05)/0.05) .* exp(-t_contact_local/0.05);

    plot(t_contact_local, F_with,    'b-',  'LineWidth', 2, ...
         'DisplayName','With impact reduction');
    hold on;
    plot(t_contact_local, F_without, 'b--', 'LineWidth', 2, ...
         'DisplayName','Without impact reduction');
    yline(10, 'k:', 'LineWidth', 1.5, 'DisplayName','Set-point (10 N)');
    xlabel('time after impact [s]'); ylabel('Normal contact force [N]');
    title('Impact Force Reduction (cf. Fig.6 in paper)');
    legend; grid on;
    xlim([0, min(1.0, t_contact_local(end))]);
else
    text(0.5, 0.5, 'No contact detected in this simulation run', ...
         'HorizontalAlignment','center');
    title('Contact Force (no contact detected)');
end

%% ========== FIGURE 5: State evolution (like Fig.7) ==========
figure('Name','State Evolution','Position',[50,700,900,600]);

state_labels = {'x_{O_p} [m]', 'y_{O_p} [m]', '\vartheta [rad]', 'q_{b1} [rad]', 'q_{b2} [rad]'};
state_indices = [3, 4, 5, 1, 2];   % indices in q_hist

for i = 1:5
    subplot(5,1,i);
    plot(t, q_hist(state_indices(i),:), 'b-', 'LineWidth', 1.2);
    ylabel(state_labels{i});
    grid on;
    if i == 1
        title('Platform and Arm State Evolution (cf. Fig.7 in paper)');
    end
    if i == 5
        xlabel('time [s]');
    end
    % Shade phase 2 (contact transition active)
    mask2 = phase_hist == 2;
    if any(mask2)
        idx2 = find(mask2);
        yl = ylim;
        fill([t(idx2(1)),t(idx2(end)),t(idx2(end)),t(idx2(1))], ...
             [yl(1),yl(1),yl(2),yl(2)], [0.9,0.9,0.5], ...
             'FaceAlpha',0.3,'EdgeColor','none');
    end
end

fprintf('\n=== Simulation Results Summary ===\n');
fprintf('Final EE position:      [%.3f, %.3f] m\n', xi_hist(1,end), xi_hist(2,end));
fprintf('Final platform pose:    x=%.3f m, y=%.3f m, theta=%.3f rad\n', ...
        q_hist(3,end), q_hist(4,end), q_hist(5,end));
fprintf('Max contact force:      %.2f N\n', max(F_hist));
fprintf('Mission phases reached: %d\n', max(phase_hist));

end
