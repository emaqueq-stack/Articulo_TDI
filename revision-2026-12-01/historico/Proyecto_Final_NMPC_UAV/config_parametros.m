function cfg = config_parametros()
% =========================================================================
% CONFIGURACIÓN GLOBAL DE PARÁMETROS (Versión Auditada - c_pow Invariante)
% =========================================================================

%% 1. Parámetros Físicos del Cuadricóptero (Tabla II)
cfg.m   = 0.65;       % Masa total [kg]
cfg.g   = 9.806;      % Gravedad [m/s^2]
cfg.l   = 0.232;      % Distancia del CoM al motor [m]
cfg.Ixx = 7.5e-3;     % Inercia eje x [kg*m^2]
cfg.Iyy = 7.5e-3;     % Inercia eje y [kg*m^2]
cfg.Izz = 1.3e-2;     % Inercia eje z [kg*m^2]
cfg.Jr  = 4e-4;       % Inercia del rotor [kg*m^2]
cfg.Ax  = 10e-3;      % Arrastre lineal x [N*s/m]
cfg.Ay  = 10e-3;      % Arrastre lineal y [N*s/m]
cfg.Az  = 10e-3;      % Arrastre lineal z [N*s/m]
cfg.Ar  = 10e-3;      % Arrastre rotacional [N*m*s/rad]
cfg.b   = 0.055;      % Coeficiente de empuje agrupado C_T [N/rad^2]
cfg.d_c = 0.024;      % Coeficiente de par agrupado C_M [N*m/rad^2]

%% 2. Discretización y Restricciones Físicas (Comunes a los 4 controladores)
cfg.Ts      = 0.01;   % Periodo de muestreo [s] (10 ms)
cfg.F_min   = 0.1;    % Empuje mínimo por rotor [N]
cfg.F_max   = 14.8;   % Empuje máximo por rotor [N]
cfg.ang_max = 1.0;    % Límite de roll/pitch [rad]

%% 3. Coeficiente Energético Común e Invariante (c_pow) [W / N^1.5]
% Calibrado una sola vez para la plataforma física (mismo hardware/motores)
cfg.c_pow = 32.548;

%% 4. Ganancias de Controladores de Línea Base (PID y LQR)
% PID en cascada (sintonizado para reducir SSE sin violar saturación)
cfg.pid.Kp_pos = 2.4;
cfg.pid.Kd_pos = 2.8;
cfg.pid.Kp_att = 1.2;
cfg.pid.Kd_att = 0.22;

% LQR (Sistema linealizado en punto de equilibrio hover)
A = zeros(12,12);
A(1,2)=1; A(3,4)=1; A(5,6)=1; A(7,8)=1; A(9,10)=1; A(11,12)=1;
A(2,9) = -cfg.g; A(4,7) = cfg.g;
B = zeros(12,4);
B(6,1)=1/cfg.m; B(8,2)=1/cfg.Ixx; B(10,3)=1/cfg.Iyy; B(12,4)=1/cfg.Izz;
cfg.lqr.A = A;
cfg.lqr.B = B;
cfg.lqr.Q = diag([2 1 2 1 2 1 1 0.1 1 0.1 1 0.1]);
cfg.lqr.R = diag([0.5 0.5 0.5 0.5]);
cfg.lqr.K = lqr(A, B, cfg.lqr.Q, cfg.lqr.R);

%% 5. Pesos del Controlador NMPC (Sin matriz Q_traj redundante)
cfg.nmpc.Q_nmpc = diag([10, 0.1, 10, 0.1, 10, 0.1, 100, 0.1, 100, 0.1, 500, 0.1]);
cfg.nmpc.R_nmpc = diag([10, 10, 10, 10]);

%% 6. Opciones del Solucionador IPOPT
cfg.ipopt.tol      = 1e-6;
cfg.ipopt.max_iter = 1000;
cfg.ipopt.opts     = struct('ipopt', struct('print_level', 0, ...
    'tol', cfg.ipopt.tol, ...
    'max_iter', cfg.ipopt.max_iter), ...
    'print_time', false);

%% 7. Los 7 Puntos de Prueba
cfg.puntos = [
    7,   7,  7;
    10,   5, 13;
    15,  10,  7;
    -18,  20,  3;
    30, -15,  5;
    37,  25,  7;
    50,  35, 10
    ];
cfg.tiempos_tf = [2.36, 3.37, 4.03, 5.99, 7.67, 10.56, 14.93];
end