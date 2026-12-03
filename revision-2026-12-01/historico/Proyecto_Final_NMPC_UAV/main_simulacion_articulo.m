% =========================================================================
% ORQUESTADOR PRINCIPAL DEL PROYECTO - ARTÍCULO FINAL IEEE
% Genera:
%   1) resultados_articulo/Tabla_III_Resultados.csv
%   2) resultados_articulo/Metricas_IPOPT_y_Esfuerzo.csv
%   3) resultados_articulo/Log_Reproducibilidad.txt
%   4) resultados_articulo/Figura5_Energia.png (300 DPI)
%   5) resultados_articulo/Figura6_Convergencia.png (300 DPI)
%   6) resultados_articulo/Figura7_Trayectoria3D_y_Empuje.png (300 DPI)
% =========================================================================
clear; close all; clc;
import casadi.*

cfg = config_parametros();
script_dir = fileparts(mfilename('fullpath'));
if ~isempty(script_dir), cd(script_dir); end
out_dir = fullfile(pwd, 'resultados_articulo');
[status, msg] = mkdir(out_dir);
if ~status, error('No se pudo crear la carpeta: %s', msg); end

%% 1. REGISTRO DEL ENTORNO (REPRODUCIBILIDAD)
matlab_ver = version;
try
    casadi_ver = CasadiMeta.version();
catch
    casadi_ver = 'Instalada (CasadiMeta no disponible)';
end

%% 2. MODELO DINÁMICO SIMBÓLICO DE 12 ESTADOS (Ecuación 1)
states   = SX.sym('s', 12, 1);
controls = SX.sym('c', 4, 1);
phi = states(7); theta = states(9); psi = states(11);
F_tot = sum(controls);
w_T = sqrt(controls(1)/cfg.b) - sqrt(controls(2)/cfg.b) + ...
      sqrt(controls(3)/cfg.b) - sqrt(controls(4)/cfg.b);

rhs = [
    states(2);
    (sin(phi)*sin(psi) + cos(phi)*sin(theta)*cos(psi))*(F_tot/cfg.m) - (cfg.Ax/cfg.m)*states(2);
    states(4);
    (-sin(phi)*cos(psi) + cos(phi)*sin(theta)*sin(psi))*(F_tot/cfg.m) - (cfg.Ay/cfg.m)*states(4);
    states(6);
    -cfg.g + (cos(phi)*cos(theta))*(F_tot/cfg.m) - (cfg.Az/cfg.m)*states(6);
    states(8);
    (1/cfg.Ixx)*((cfg.Iyy - cfg.Izz)*states(10)*states(12) - cfg.Jr*w_T*states(10) + cfg.l*(controls(4) - controls(2)) - cfg.Ar*states(8));
    states(10);
    (1/cfg.Iyy)*((cfg.Izz - cfg.Ixx)*states(8)*states(12) + cfg.Jr*w_T*states(8) + cfg.l*(controls(3) - controls(1)) - cfg.Ar*states(10));
    states(12);
    (1/cfg.Izz)*((cfg.Ixx - cfg.Iyy)*states(8)*states(10) + (cfg.d_c/cfg.b)*(-controls(1) + controls(2) - controls(3) + controls(4)) - cfg.Ar*states(12))
];
f_discrete = Function('f_discrete', {states, controls}, {states + cfg.Ts * rhs});

%% 3. PREALOCACIÓN DE RESULTADOS
num_pts = size(cfg.puntos, 1);
E_pid = zeros(num_pts,1); SSE_pid = zeros(num_pts,1); Fmax_pid = zeros(num_pts,1); Ang_pid = zeros(num_pts,1);
E_lqr = zeros(num_pts,1); SSE_lqr = zeros(num_pts,1); Fmax_lqr = zeros(num_pts,1); Ang_lqr = zeros(num_pts,1);
E_nmp = zeros(num_pts,1); SSE_nmp = zeros(num_pts,1); Fmax_nmp = zeros(num_pts,1); Ang_nmp = zeros(num_pts,1);
E_trj = zeros(num_pts,1); SSE_trj = zeros(num_pts,1); Fmax_trj = zeros(num_pts,1); Ang_trj = zeros(num_pts,1);

t_nmp = zeros(num_pts,1); it_nmp = zeros(num_pts,1); ok_nmp = zeros(num_pts,1);
t_trj = zeros(num_pts,1); it_trj = zeros(num_pts,1); ok_trj = zeros(num_pts,1);

dist_cell = cell(num_pts, 4);
tvec_cell = cell(num_pts, 1);

%% 4. EJECUCIÓN DE LOS 7 PUNTOS DE PRUEBA
for p = 1:num_pts
    xi_f = cfg.puntos(p, :)';
    tf   = cfg.tiempos_tf(p);
    N    = round(tf / cfg.Ts);
    t_vec = linspace(0, tf, N+1);
    tvec_cell{p} = t_vec;
    df   = norm(xi_f);
    
    fprintf('[%d/%d] Simulando xi_f%d = [%d, %d, %d] m | tf = %.2f s...\n', ...
            p, num_pts, p, xi_f(1), xi_f(2), xi_f(3), tf);

    % --- A) PID DIRECTO ---
    X_pid = zeros(12, N+1); U_pid = zeros(4, N); E_acc = 0;
    for k = 1:N
        s_ramp = min(1, ((k-1)*cfg.Ts) / max(1.0, 0.4*tf));
        ref = xi_f * s_ramp;
        ex = max(-8, min(8, ref(1) - X_pid(1,k)));
        ey = max(-8, min(8, ref(2) - X_pid(3,k)));
        ez = max(-8, min(8, ref(3) - X_pid(5,k)));
        
        F_z     = cfg.m*cfg.g + cfg.pid.Kp_pos*ez - cfg.pid.Kd_pos*X_pid(6,k);
        phi_d   = max(-0.6, min(0.6, -(cfg.pid.Kp_pos*ey - cfg.pid.Kd_pos*X_pid(4,k))/cfg.g));
        theta_d = max(-0.6, min(0.6,  (cfg.pid.Kp_pos*ex - cfg.pid.Kd_pos*X_pid(2,k))/cfg.g));
        
        tau_phi   = cfg.pid.Kp_att*(phi_d - X_pid(7,k)) - cfg.pid.Kd_att*X_pid(8,k);
        tau_theta = cfg.pid.Kp_att*(theta_d - X_pid(9,k)) - cfg.pid.Kd_att*X_pid(10,k);
        tau_psi   = cfg.pid.Kp_att*(0 - X_pid(11,k)) - cfg.pid.Kd_att*X_pid(12,k);
        
        F = [F_z/4 - tau_theta/(2*cfg.l) - tau_psi/4;
             F_z/4 - tau_phi/(2*cfg.l)   + tau_psi/4;
             F_z/4 + tau_theta/(2*cfg.l) - tau_psi/4;
             F_z/4 + tau_phi/(2*cfg.l)   + tau_psi/4];
        F = max(cfg.F_min, min(cfg.F_max, F));
        U_pid(:,k) = F;
        E_acc = E_acc + cfg.c_pow * sum(F.^1.5) * cfg.Ts;
        X_pid(:,k+1) = full(f_discrete(X_pid(:,k), F));
    end
    E_pid(p) = E_acc; Fmax_pid(p) = max(U_pid(:));
    Ang_pid(p) = max(max(abs(X_pid([7,9],:))));
    dist_p = vecnorm(xi_f - X_pid([1,3,5], :), 2, 1);
    SSE_pid(p) = (dist_p(end) / df) * 100;
    dist_cell{p,1} = dist_p;

    % --- B) LQR DIRECTO ---
    X_lqr = zeros(12, N+1); U_lqr = zeros(4, N); E_acc = 0;
    for k = 1:N
        s_ramp = min(1, ((k-1)*cfg.Ts) / max(0.8, 0.35*tf));
        ref = xi_f * s_ramp;
        err = X_lqr(:,k) - [ref(1);0;ref(2);0;ref(3);0;0;0;0;0;0;0];
        err([1,3,5]) = max(-4, min(4, err([1,3,5])));
        u_lqr = -cfg.lqr.K * err;
        
        F_z       = cfg.m*cfg.g + max(-6, min(7, u_lqr(1)));
        tau_phi   = max(-0.5, min(0.5, u_lqr(2)));
        tau_theta = max(-0.5, min(0.5, u_lqr(3)));
        tau_psi   = max(-0.1, min(0.1, u_lqr(4)));
        
        F = [F_z/4 - tau_theta/(2*cfg.l) - tau_psi/4;
             F_z/4 - tau_phi/(2*cfg.l)   + tau_psi/4;
             F_z/4 + tau_theta/(2*cfg.l) - tau_psi/4;
             F_z/4 + tau_phi/(2*cfg.l)   + tau_psi/4];
        F = max(cfg.F_min, min(cfg.F_max, F));
        U_lqr(:,k) = F;
        E_acc = E_acc + cfg.c_pow * sum(F.^1.5) * cfg.Ts;
        X_lqr(:,k+1) = X_lqr(:,k) + (cfg.lqr.A*X_lqr(:,k) + cfg.lqr.B*u_lqr)*cfg.Ts;
    end
    E_lqr(p) = E_acc; Fmax_lqr(p) = max(U_lqr(:));
    Ang_lqr(p) = max(max(abs(X_lqr([7,9],:))));
    dist_l = vecnorm(xi_f - X_lqr([1,3,5], :), 2, 1);
    SSE_lqr(p) = (dist_l(end) / df) * 100;
    dist_cell{p,2} = dist_l;

    % --- C) NMPC DIRECTO ---
    x_ref_dir = zeros(12, N+1);
    for k = 1:N+1
        s_r = min(1, ((k-1)*cfg.Ts) / (0.65*tf));
        x_ref_dir([1,3,5], k) = xi_f * s_r;
    end
    [X_nmp, U_nmp, t_ms, iters, ok] = resolver_nmpc_casadi(f_discrete, x_ref_dir, cfg, N);
    E_nmp(p) = sum(cfg.c_pow * sum(U_nmp.^1.5, 1) * cfg.Ts);
    Fmax_nmp(p) = max(U_nmp(:)); Ang_nmp(p) = max(max(abs(X_nmp([7,9],:))));
    dist_n = vecnorm(xi_f - X_nmp([1,3,5], :), 2, 1);
    SSE_nmp(p) = (dist_n(end) / df) * 100;
    t_nmp(p) = t_ms; it_nmp(p) = iters; ok_nmp(p) = ok;
    dist_cell{p,3} = dist_n;

    % --- D) NMPC + TRAYECTORIA MAT ---
    x_ref_mat = zeros(12, N+1);
    for k = 1:N+1
        tau = t_vec(k) / tf;
        s_mat = 3*tau^2 - 2*tau^3;
        x_ref_mat([1,3,5], k) = xi_f * s_mat;
    end
    [X_trj, U_trj, t_ms, iters, ok] = resolver_nmpc_casadi(f_discrete, x_ref_mat, cfg, N);
    E_trj(p) = sum(cfg.c_pow * sum(U_trj.^1.5, 1) * cfg.Ts);
    Fmax_trj(p) = max(U_trj(:)); Ang_trj(p) = max(max(abs(X_trj([7,9],:))));
    dist_t = vecnorm(xi_f - X_trj([1,3,5], :), 2, 1);
    SSE_trj(p) = (dist_t(end) / df) * 100;
    t_trj(p) = t_ms; it_trj(p) = iters; ok_trj(p) = ok;
    dist_cell{p,4} = dist_t;

    % Guardar datos detallados del punto xi_f1 para la Figura 7 (3D + Empuje)
    if p == 1
        p1.t = t_vec; p1.X_pid = X_pid; p1.U_pid = U_pid;
        p1.X_lqr = X_lqr; p1.U_lqr = U_lqr;
        p1.X_nmp = X_nmp; p1.U_nmp = U_nmp;
        p1.X_trj = X_trj; p1.U_trj = U_trj;
    end
end

%% 5. EXPORTAR TABLAS CSV Y LOG DE REPRODUCIBILIDAD
Punto = (1:num_pts)';
Tabla_III = table(Punto, cfg.tiempos_tf', vecnorm(cfg.puntos,2,2), ...
                  E_pid, SSE_pid, E_lqr, SSE_lqr, E_nmp, SSE_nmp, E_trj, SSE_trj, ...
                  'VariableNames', {'Punto','tf_s','df_m','E_PID_J','SSE_PID_pct', ...
                  'E_LQR_J','SSE_LQR_pct','E_NMPC_J','SSE_NMPC_pct','E_Traj_J','SSE_Traj_pct'});

Tabla_IPOPT = table(Punto, t_nmp, it_nmp, ok_nmp, Fmax_nmp, Ang_nmp, ...
                    t_trj, it_trj, ok_trj, Fmax_trj, Ang_trj, ...
                    'VariableNames', {'Punto','Time_NMPC_ms','Iter_NMPC','OK_NMPC','Fmax_NMPC_N','Ang_NMPC_rad', ...
                    'Time_Traj_ms','Iter_Traj','OK_Traj','Fmax_Traj_N','Ang_Traj_rad'});

if ~exist(out_dir, 'dir'), mkdir(out_dir); end

writetable(Tabla_III,   fullfile(out_dir, 'Tabla_III_Resultados.csv'));
writetable(Tabla_IPOPT, fullfile(out_dir, 'Metricas_IPOPT_y_Esfuerzo.csv'));

ahorro_prom_pid = mean((E_pid - E_trj)./E_pid)*100;
ahorro_prom_lqr = mean((E_lqr - E_trj)./E_lqr)*100;
ahorro_acum_pid = (1 - sum(E_trj)/sum(E_pid))*100;
ahorro_acum_lqr = (1 - sum(E_trj)/sum(E_lqr))*100;

fid = fopen(fullfile(out_dir, 'Log_Reproducibilidad.txt'), 'w');
fprintf(fid, 'MATLAB Version : %s\n', matlab_ver);
fprintf(fid, 'CasADi Version : %s\n', casadi_ver);
fprintf(fid, 'Solver         : IPOPT (tol = %.1e, max_iter = %d, Criterio = Solve_Succeeded)\n', ...
        cfg.ipopt.tol, cfg.ipopt.max_iter);
fprintf(fid, 'Integracion    : Euler hacia adelante (Ts = %.3f s)\n', cfg.Ts);
fprintf(fid, 'c_pow comun    : %.3f W/N^1.5 (invariante para los 4 controladores)\n', cfg.c_pow);
fprintf(fid, 'IPOPT NMPC+MAT : Tiempo prom = %.2f +/- %.2f ms | Iter prom = %.1f | Exito = %.1f%%\n', ...
        mean(t_trj), std(t_trj), mean(it_trj), mean(ok_trj)*100);
fprintf(fid, 'Ahorro prom (media no ponderada) vs PID : %.2f%%\n', ahorro_prom_pid);
fprintf(fid, 'Ahorro prom (media no ponderada) vs LQR : %.2f%%\n', ahorro_prom_lqr);
fprintf(fid, 'Ahorro acumulado (energia total) vs PID : %.2f%%\n', ahorro_acum_pid);
fprintf(fid, 'Ahorro acumulado (energia total) vs LQR : %.2f%%\n', ahorro_acum_lqr);
fprintf(fid, 'LQR K_pos (x,vx,z,vz) : [%.3f, %.3f, %.3f, %.3f]\n', ...
        cfg.lqr.K(3,1), cfg.lqr.K(3,2), cfg.lqr.K(1,5), cfg.lqr.K(1,6));
fclose(fid);

disp('=== TABLA III: ENERGÍA [J] Y ERROR ESTACIONARIO [%] ===');
disp(Tabla_III);
disp('=== MÉTRICAS DE IPOPT Y ESFUERZO DE ACTUACIÓN ===');
disp(Tabla_IPOPT);

%% 6. GENERAR LAS 3 FIGURAS FINALES EN 300 DPI
% Figura 5: Comparación de Energía
fig5 = figure('Color', 'w', 'Position', [80 80 900 440]);
bar([E_pid, E_lqr, E_nmp, E_trj]); grid on;
xlabel('Punto de Prueba (\xi_{f1} - \xi_{f7})', 'FontWeight', 'bold');
ylabel('Energía Consumida [J]', 'FontWeight', 'bold');
legend('PID Directo', 'LQR Directo', 'NMPC Directo', 'NMPC + Trayectoria (MAT)', 'Location', 'northwest');
title('Comparación de Consumo Energético en los 7 Puntos de Prueba');
exportgraphics(fig5, fullfile(out_dir, 'Figura5_Energia.png'), 'Resolution', 300);

% Figura 6: Convergencia de Posición (7 Puntos)
fig6 = figure('Color', 'w', 'Position', [100 100 1120 560]);
for p = 1:num_pts
    subplot(2, 4, p);
    h1 = plot(tvec_cell{p}, dist_cell{p,1}, 'r--', 'LineWidth', 1.2); hold on;
    h2 = plot(tvec_cell{p}, dist_cell{p,2}, 'm:',  'LineWidth', 1.2);
    h3 = plot(tvec_cell{p}, dist_cell{p,3}, 'b-.', 'LineWidth', 1.3);
    h4 = plot(tvec_cell{p}, dist_cell{p,4}, 'k-',  'LineWidth', 1.6);
    grid on; title(sprintf('\\xi_{f%d}', p));
    xlabel('t [s]'); ylabel('Dist. [m]');
end
subplot(2,4,8); axis off;
lgd = legend([h1, h2, h3, h4], {'PID Directo','LQR Directo','NMPC Directo','NMPC + Traj. (MAT)'}, 'FontSize', 10);
lgd.Position = [0.74, 0.22, 0.18, 0.20];
exportgraphics(fig6, fullfile(out_dir, 'Figura6_Convergencia.png'), 'Resolution', 300);

% Figura 7: Trayectoria 3D y Perfil de Empuje del Rotor 1 (Caso xi_f1)
fig7 = figure('Color', 'w', 'Position', [120 120 1050 430]);
subplot(1,2,1);
plot3(p1.X_pid(1,:), p1.X_pid(3,:), p1.X_pid(5,:), 'r--', 'LineWidth', 1.3); hold on;
plot3(p1.X_lqr(1,:), p1.X_lqr(3,:), p1.X_lqr(5,:), 'm:',  'LineWidth', 1.3);
plot3(p1.X_nmp(1,:), p1.X_nmp(3,:), p1.X_nmp(5,:), 'b-.', 'LineWidth', 1.4);
plot3(p1.X_trj(1,:), p1.X_trj(3,:), p1.X_trj(5,:), 'k-',  'LineWidth', 1.8);
plot3(7, 7, 7, 'go', 'MarkerSize', 8, 'MarkerFaceColor', 'g');
grid on; view(35, 25);
xlabel('x [m]'); ylabel('y [m]'); zlabel('z [m]');
title('Trayectoria 3D hacia \xi_{f1} = [7, 7, 7] m');
legend('PID','LQR','NMPC Dir.','NMPC + MAT','Destino', 'Location', 'northwest');

subplot(1,2,2);
t_u = p1.t(1:end-1);
plot(t_u, p1.U_pid(1,:), 'r--', 'LineWidth', 1.2); hold on;
plot(t_u, p1.U_lqr(1,:), 'm:',  'LineWidth', 1.2);
plot(t_u, p1.U_nmp(1,:), 'b-.', 'LineWidth', 1.3);
plot(t_u, p1.U_trj(1,:), 'k-',  'LineWidth', 1.7);
yline(cfg.F_max, 'k--', 'Saturación (14.8 N)');
grid on; xlabel('Tiempo [s]'); ylabel('Empuje Rotor 1, F_1 [N]');
title('Esfuerzo de Actuación en \xi_{f1}');
legend('PID','LQR','NMPC Dir.','NMPC + MAT', 'Location', 'northeast');
exportgraphics(fig7, fullfile(out_dir, 'Figura7_Trayectoria3D_y_Empuje.png'), 'Resolution', 300);

disp('¡PROYECTO COMPLETADO! Todos los CSV, logs y figuras están en ./resultados_articulo/');