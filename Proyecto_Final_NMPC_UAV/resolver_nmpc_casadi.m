function [X_opt, U_opt, t_ms, iters, ok] = resolver_nmpc_casadi(f_disc, x_ref, cfg, N)
% =========================================================================
% SOLVER NMPC CON CASADI + IPOPT Y MEDICIÓN DE DESEMPEÑO COMPUTACIONAL
% =========================================================================
import casadi.*

opti = Opti();
X = opti.variable(12, N+1);
U = opti.variable(4, N);

% Condición inicial en el origen
opti.subject_to(X(:,1) == zeros(12,1));

obj = 0;
Q_w = cfg.nmpc.Q_nmpc;
R_w = cfg.nmpc.R_nmpc;

for k = 1:N
    opti.subject_to(X(:,k+1) == f_disc(X(:,k), U(:,k)));
    opti.subject_to(cfg.F_min <= U(:,k) <= cfg.F_max);
    opti.subject_to(-cfg.ang_max <= X(7,k) <= cfg.ang_max);
    opti.subject_to(-cfg.ang_max <= X(9,k) <= cfg.ang_max);

    err = X(:,k) - x_ref(:,k);
    obj = obj + err' * Q_w * err + U(:,k)' * R_w * U(:,k);
end

% Arranque en caliente (Warm-Start en vuelo estacionario / hover)
opti.set_initial(U, ((cfg.m * cfg.g)/4) * ones(4, N));
opti.set_initial(X, x_ref);

opti.minimize(obj);
opti.solver('ipopt', cfg.ipopt.opts);

% Medición exacta de tiempo de cómputo e iteraciones
t_start = tic;
sol = opti.solve();
t_ms = toc(t_start) * 1000;

st = sol.stats();
iters = st.iter_count;
ok = double(strcmp(st.return_status, 'Solve_Succeeded'));

X_opt = sol.value(X);
U_opt = sol.value(U);
end