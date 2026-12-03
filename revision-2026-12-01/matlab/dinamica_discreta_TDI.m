function f_discrete = dinamica_discreta_TDI(cfg)
% Planta no lineal usada por el registro y por el cronometraje del caso 1.
import casadi.*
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
end
