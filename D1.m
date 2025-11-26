% Parameter mode switch
% Set to 'symbolic' for parametric equations
% Set to 'numeric' for equations with numerical values
parameter_mode = 'symbolic';

% Parameter definitions
if strcmp(parameter_mode, 'symbolic')
    % Symbolic (parametric) mode - all parameters remain symbolic
    syms g L_0 L_1 L_2 positive
    syms M_0 M_1 M_2 M_3 positive
    syms d_x d_w d_phi d_theta positive
    syms k_x k_theta positive
    syms L_x positive

    % Assign to variable names used in code
    L0 = L_0;
    L1 = L_1;
    L2 = L_2;
    m0 = M_0;
    m1 = M_1;
    m2 = M_2;
    m3 = M_3;
    dx = d_x;
    dw = d_w;
    dphi = d_phi;
    dtheta = d_theta;
    k0 = k_theta;
    kx_12 = k_x;
    Lx = L_x;

else
    % Numeric mode: use actual parameter values
    g   = 9.81;          % m/s^2  gravitational acceleration
    L0  = 30;            % m      l crane beam
    L1  = 25;            % m      l jib
    L2  = 10;            % m      l chain

    m0  = 1e4;           % kg     m crane beam
    m1  = 1e4;           % kg     m jib
    m2  = 2000;          % kg     m hoist block
    m3  = 500;           % kg     m load

    dx  = 200;           % Ns/m  damping between 1 and 2
    dw  = 2000;          % Ns/m  damping for load (all except D5.f)
    dw_D5f = 200;        % Ns/m  damping for load (problem D5.f)

    dphi = 2;            % Nms/rad  torsional damper between crane beam and jib
    k0   = 200;          % Nm/rad    torsional spring between jib and chain
    theta_ref = 0;       % rad        rest angle of spring between jib and chain
    dtheta = 10;         % Nms/rad  torsional damper between jib and chain

    kx_12 = 7000;        % N/m   spring const. (deliverables 1–2)
    kx_36 = 0;           % N/m   spring const. (deliverables 3–6)

    Lx = 12.5;           % m     unstretched length of spring
end

% Symbolic vars (generalized coordinates and time)
syms phi phi_dot phi_ddot
syms x x_dot x_ddot
syms theta theta_dot theta_ddot
syms t F_A(t)

% Define generalized coordinate vectors.
q =     [x; theta];
q_dot = [x_dot; theta_dot];
q_ddot = [x_ddot; theta_ddot];

% Position vectors of centers of mass.
r_2 = [x*cos(phi); L_0 + x*sin(phi); 0];
r_3 = [x*cos(phi)-L_2*cos(theta); L_0 + x*sin(phi)-L_2*sin(theta)];
r_4 = [L_1*cos(phi); L_0+L_1*sin(theta)];

% Velocity vectors of centers of mass.
r_2_dot = jacobian(r_2,q)*q_dot;
r_3_dot = jacobian(r_3,q)*q_dot;
r_4_dot = jacobian(r_4,q)*q_dot;

% Kinetic energy of the system.
T_hoist = 0.5*m2*(x_dot^2 + (phi_dot*x)^2);
T_jib   = 0.5*(1/12*m1*L1^2)*phi_dot^2;
T_load  = 0.5*m3*transpose(r_3_dot)*r_3_dot;
T_beam  = 0;

T = T_hoist + T_jib + T_load + T_beam;

% Potential energy of the system.
V_beam_g      = m0*g*(0.5*L0);
V_jib_g       = m1*g*(L0+0.5*L1*sin(phi));
V_hoist_g     = m2*g*(L0+x*sin(phi));
V_load_g      = m3*g*(L0+x*sin(phi)-L2*sin(theta));
V_k           = 0.5*kx_12*(x-Lx)^2;
V_torsional_k = 0.5*k0*phi^2;

% Total potential energy.
V = V_beam_g + V_jib_g + V_hoist_g + V_load_g + V_k + V_torsional_k;

fprintf('\n========================================\n');
fprintf('Total Potential Energy V:\n');
fprintf('========================================\n');
disp(V);

% Defining Qnc (generalized forces).
% In terms of x, theta, F_A and phi.
Qnc = [F_A(t) - dx * x_dot + dw * theta_dot * sin(phi-theta);
    dtheta * phi_dot - dtheta * theta_dot - dw * theta_dot * L2];

% Available degrees of freedom: x, theta.
% Computing equations of motion using Lagrange formalism.
% (Simplified and zero on the right side)

% Partial derivatives of T and V.
dT_dq_dot = jacobian(T,q_dot).';
dT_dq     = jacobian(T,q).';
dV_dq     = jacobian(V,q).';

% Time derivative of dT/dq_dot.
q_t = sym('q_t', [2,1]);
q_dot_t = sym('q_dot_t', [2,1]);

dT_dq_dot_t = subs(dT_dq_dot, [q; q_dot], [q_t; q_dot_t]);
d_dt_dT_dq_dot_t = diff(dT_dq_dot_t, t);

% Substituting back to q and q_dot.
d_dt_dT_dq_dot = subs(d_dt_dT_dq_dot_t, ...
    [q_t; q_dot_t; diff(q_t,t); diff(q_dot_t,t)], ...
    [q;   q_dot;   q_dot;      q_ddot]);

EOM = simplify(d_dt_dT_dq_dot - dT_dq + dV_dq - Qnc);

fprintf('EOMs (Question 1e)\n');
fprintf('========================================\n');
fprintf('Parameter mode: %s\n\n', parameter_mode);

fprintf('EOM for x coordinate (= 0):\n');
fprintf('========================================\n');
disp(EOM(1));
fprintf('\n');

fprintf('EOM for theta coordinate (= 0):\n');
fprintf('========================================\n');
disp(EOM(2));