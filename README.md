# WMM Reactive Control - MATLAB Implementation
## Based on Padois, Fourquet, Chiron (2006)

---

## Files Overview

| File | Description | Paper Section |
|------|-------------|---------------|
| `main_wmm_simulation.m` | **Start here.** Main simulation loop | Overall |
| `wmm_params.m` | Robot physical parameters | Sec. 2.2 |
| `fwd_kinematics.m` | FK, Jacobian J_bar, S(qp) matrix | Sec. 3.1–3.2 |
| `dynamic_model.m` | A_bar, C_bar, g_bar (constraint-consistent) | Sec. 3.3 |
| `kinematic_control.m` | Control law (Eq.20), trajectory gen, actuator scaling | Sec. 3.2, 4.1 |
| `active_constraint.m` | Potential functions + arbitration mechanism | Sec. 4.1 |
| `plot_results.m` | Result visualization matching paper's figures | Sec. 4.2–4.3 |

---

## How to Run

```matlab
% In MATLAB, navigate to this folder and run:
main_wmm_simulation
```

This runs the simulation of a unicycle platform + 2-DOF planar arm
performing a mission with:
1. Free-space motion with obstacle avoidance
2. Contact transition with impact reduction
3. Constrained surface motion

---

## Key Equations Implemented

### Configuration (Sec. 2.2)
```
q = [qm1; qm2; x; y; theta; phi1; phi2]   (7x1)
```

### Kinematic model (Eq. 18)
```
z_dot = B_bar(q) * u
```
where `u = [umobm1; umobm2; umobp]` (3x1 control input)

### Control law (Eq. 20)
```
u = B_bar^* * z_dot_ref  +  (I - B_bar^* * B_bar) * u0
     \_____primary task_/    \________null space________/
```

### Dynamic model (Eq. 27)
```
A_bar * u_dot + C_bar * u + g_bar + B_bar^T * fc = Gamma_bar
```

### Actuator scaling (Sec. 4.1)
```
|cop + alpha_s * cred| <= u_max
```

### Impact reduction (Eq. in Sec. 4.2)
```
F_hat = (1+e) * v^T * n / (n^T * R(q) * n)
```
Maximize `n^T * R(q) * n` to minimize impact force.

---

## Extending the Code

### Add a new DOF to the arm
- Update `wmm_params.m`: increase `nm`, add L3, m3, etc.
- Update `fwd_kinematics.m`: extend FK and Jacobian columns
- Update `dynamic_model.m`: extend Am matrix

### Switch to dynamic (torque) control
- Use `dynamic_model.m` outputs inside the control loop
- Replace `u` (velocity) with `Gamma` (torque) using `compute_torques()`
- Change `c = u` to `c = Gamma` per Section 4.1 formulation

### Change platform type (e.g., omnidirectional)
- In `wmm_params.m`: set `delta_mob_p = 2`, `delta_st = 1`
- In `fwd_kinematics.m`: update `motion_compat_matrix` S(qp) for new wheel type
  (see paper Eq.15 and Table 1 for Swedish/omnidirectional wheel S matrices)

---

## Simulation Output (Figures)
- **Fig 1**: Planar trajectory — platform path (red) + EE path (blue)
- **Fig 2**: Operational velocities — reference vs actual (cf. paper Fig.4)
- **Fig 3**: Active constraint indicator (cf. paper Fig.5)
- **Fig 4**: Contact force with/without impact reduction (cf. paper Fig.6)
- **Fig 5**: State evolution — platform pose + arm joints (cf. paper Fig.7)
