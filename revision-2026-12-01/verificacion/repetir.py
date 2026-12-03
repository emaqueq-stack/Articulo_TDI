"""Repite de forma independiente el experimento MAT de los tres scripts públicos.
La columna histórica PID corresponde al PD en cascada. Las ecuaciones de estado,
las referencias y las saturaciones respetan las diferencias del código original.
Ejecute este archivo con Python 3.12 desde cualquier carpeta.
"""
import csv
import time
import os
from pathlib import Path
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"
import casadi as ca
import numpy as np
from scipy.linalg import solve_continuous_are
GRAVEDAD = 9.806
MASA = 0.65
BRAZO = 0.232
ARRASTRE = 0.01
IX = 0.0075
IY = 0.0075
IZ = 0.013
JR = 0.0004
COEF_EMPUJE = 0.055
COEF_PAR = 0.024
C_POW = 32.548
TS = 0.01
DESTINOS = [(7, 7, 7), (10, 5, 13), (15, 10, 7), (-18, 20, 3), (30, -15, 5), (37, 25, 7), (50, 35, 10)]
DURACIONES = [2.36, 3.37, 4.03, 5.99, 7.67, 10.56, 14.93]
POSICIONES = [0, 2, 4]
A = np.zeros((12, 12))
A[np.arange(0, 12, 2), np.arange(1, 12, 2)] = 1
A[1, 8] = -GRAVEDAD
A[3, 6] = GRAVEDAD
B = np.zeros((12, 4))
B[[5, 7, 9, 11], np.arange(4)] = 1 / np.array([MASA, IX, IY, IZ])
Q = np.diag([2, 1, 2, 1, 2, 1, 1, 0.1, 1, 0.1, 1, 0.1])
R = 0.5 * np.eye(4)
K = np.linalg.solve(R, B.T @ solve_continuous_are(A, B, Q, R))
EMPUJE_EQUILIBRIO = MASA * GRAVEDAD / 4 * np.ones((4, 1))

def crear_paso():
    x = ca.SX.sym('x', 12)
    empujes = ca.SX.sym('u', 4)
    phi, theta, psi = (x[6], x[8], x[10])
    v = ca.vertcat
    s = ca.DM([1, -1, 1, -1])
    pesos = ca.dot(s, ca.sqrt(empujes / COEF_EMPUJE))
    a = ca.sum1(empujes) / MASA
    derivadas = v(x[1], (ca.sin(phi) * ca.sin(psi) + ca.cos(phi) * ca.sin(theta) * ca.cos(psi)) * a - ARRASTRE / MASA * x[1], x[3], (-ca.sin(phi) * ca.cos(psi) + ca.cos(phi) * ca.sin(theta) * ca.sin(psi)) * a - ARRASTRE / MASA * x[3], x[5], -GRAVEDAD + ca.cos(phi) * ca.cos(theta) * a - ARRASTRE / MASA * x[5], x[7], ((IY - IZ) * x[9] * x[11] - JR * pesos * x[9] + BRAZO * (empujes[3] - empujes[1]) - ARRASTRE * x[7]) / IX, x[9], ((IZ - IX) * x[7] * x[11] + JR * pesos * x[7] + BRAZO * (empujes[2] - empujes[0]) - ARRASTRE * x[9]) / IY, x[11], ((IX - IY) * x[7] * x[9] - COEF_PAR / COEF_EMPUJE * ca.dot(s, empujes) - ARRASTRE * x[11]) / IZ)
    return ca.Function('php', [x, empujes], [x + TS * derivadas])
paso = crear_paso()

def simular_base(destino, N, duracion, metodo):
    """El PD usa la planta no lineal. El LQR integra A x + B v antes de saturar."""
    X = np.zeros((12, N + 1))
    U = np.zeros((4, N))
    for k in range(N):
        x = X[:, k]
        tiempo = k * TS
        if metodo == 'PID':
            referencia = destino * min(1, tiempo / max(1, 0.4 * duracion))
            ep = np.clip(referencia - x[POSICIONES], -8, 8)
            fuerza_total = MASA * GRAVEDAD + 2.4 * ep[2] - 2.8 * x[5]
            cmd = (2.4 * ep[:2] - 2.8 * x[[1, 3]]) / GRAVEDAD
            phi, theta = np.clip([-cmd[1], cmd[0]], -0.6, 0.6)
            momentos = 1.2 * (np.array([phi, theta, 0]) - x[[6, 8, 10]]) - 0.22 * x[[7, 9, 11]]
        else:
            referencia = destino * min(1, tiempo / max(0.8, 0.35 * duracion))
            error = x.copy()
            error[POSICIONES] = np.clip(error[POSICIONES] - referencia, -4, 4)
            mando_lineal = -K @ error
            fuerza_total = MASA * GRAVEDAD + np.clip(mando_lineal[0], -6, 7)
            momentos = np.clip(mando_lineal[1:], [-0.5, -0.5, -0.1], [0.5, 0.5, 0.1])
        momento_phi, q, y = momentos
        U[:, k] = np.clip(fuerza_total / 4 + np.array([-q / (2 * BRAZO) - y / 4, -momento_phi / (2 * BRAZO) + y / 4, q / (2 * BRAZO) - y / 4, momento_phi / (2 * BRAZO) + y / 4]), 0.1, 14.8)
        if metodo == 'PID':
            X[:, k + 1] = np.asarray(paso(x, U[:, k])).ravel()
        else:
            X[:, k + 1] = x + TS * (A @ x + B @ mando_lineal)
    return (X, U)

def resolver_horizonte(destino, N, duracion, metodo, medir_tiempo=False):
    """Resuelve una vez el horizonte completo y audita los estados y empujes."""
    opti = ca.Opti()
    X = opti.variable(12, N + 1)
    U = opti.variable(4, N)
    opti.subject_to(X[:, 0] == 0)
    tiempo = np.linspace(0, duracion, N + 1)
    q = tiempo / duracion
    if metodo == 'Traj':
        h = 3 * q * q - 2 * q ** 3
    else:
        h = np.minimum(1, np.arange(N + 1) * TS / (0.65 * duracion))
    referencia = np.zeros((12, N + 1))
    referencia[POSICIONES, :] = destino[:, None] * h
    pesos = [10, 0.1, 10, 0.1, 10, 0.1, 100, 0.1, 100, 0.1, 500, 0.1]
    error = X[:, :-1] - referencia[:, :-1]
    opti.minimize(ca.sum2(ca.sum1(error * (ca.diag(ca.DM(pesos)) @ error))) + 10 * ca.sumsqr(U))
    defecto = X[:, 1:] - paso.map(N)(X[:, :-1], U)
    restricciones = ca.vertcat(defecto, U, X[6, :N], X[8, :N])
    inferiores = np.r_[np.zeros(12), np.full(4, 0.1), -1, -1]
    superiores = np.r_[np.zeros(12), np.full(4, 14.8), 1, 1]
    opti.subject_to(opti.bounded(np.tile(inferiores, N), ca.vec(restricciones), np.tile(superiores, N)))
    opti.set_initial(X, referencia)
    opti.set_initial(U, np.repeat(EMPUJE_EQUILIBRIO, N, axis=1))
    opti.solver('ipopt', {'ipopt': {'tol': 1e-06, 'max_iter': 1000, 'print_level': 0, 'sb': 'yes'}, 'print_time': False})
    if medir_tiempo:
        inicio = time.perf_counter()
    sol = opti.solve()
    if medir_tiempo:
        tiempo_ms = 1000*(time.perf_counter()-inicio)
    estados = np.asarray(sol.value(X))
    fuerzas = np.asarray(sol.value(U))
    stats = sol.stats()
    residuo = float(np.max(np.abs(estados[:, 1:] - np.array(paso.map(N)(estados[:, :-1], fuerzas)))))
    violacion = float(max(0, 0.1 - np.min(fuerzas), np.max(fuerzas) - 14.8, np.max(np.abs(estados[[6, 8], :])) - 1))
    diagnostico = dict(status=stats['return_status'], iterations=stats['iter_count'], res_dynamics=residuo, bound_violation=violacion)
    if medir_tiempo:
        diagnostico['tiempo_ms'] = tiempo_ms
    return estados, fuerzas, diagnostico

RAIZ = Path(__file__).resolve().parents[1]
REFERENCIA = RAIZ / 'historico' / 'Proyecto_Final_NMPC_UAV' / 'resultados_articulo'

def leer(nombre):
    with (REFERENCIA / nombre).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def verificar():
    energia_matlab = leer('Tabla_III_Resultados.csv')
    metricas_matlab = leer('Metricas_IPOPT_y_Esfuerzo.csv')
    assert len(energia_matlab) == len(metricas_matlab) == len(DESTINOS)
    filas = []
    for indice, (destino, duracion) in enumerate(zip(DESTINOS, DURACIONES), start=1):
        ref = energia_matlab[indice-1]
        met = metricas_matlab[indice-1]
        assert int(ref['Punto']) == int(met['Punto']) == indice
        destino = np.asarray(destino)
        N = round(duracion/TS)
        for metodo in ['PID', 'LQR', 'NMPC', 'Traj']:
            diagnostico = {}
            if metodo in ('PID', 'LQR'):
                estados, fuerzas = simular_base(destino, N, duracion, metodo)
            else:
                estados, fuerzas, diagnostico = resolver_horizonte(destino, N, duracion, metodo)
            energia = float(TS*C_POW*np.sum(fuerzas**1.5))
            error = float(100*np.linalg.norm(destino-estados[POSICIONES,-1])/np.linalg.norm(destino))
            pico = float(np.max(fuerzas))
            inclinacion = float(np.max(np.abs(estados[[6,8],:])))
            registro = dict(caso=indice, metodo_CSV=metodo, E_MATLAB_J=float(ref['E_'+metodo+'_J']),
                            E_Python_J=energia, diferencia_E_J=energia-float(ref['E_'+metodo+'_J']),
                            error_MATLAB_pct=float(ref['SSE_'+metodo+'_pct']), error_Python_pct=error,
                            diferencia_error_pp=error-float(ref['SSE_'+metodo+'_pct']),
                            pico_N=pico, max_inclinacion_rad=inclinacion,
                            diferencia_pico_N=None, diferencia_inclinacion_rad=None,
                            estado_IPOPT=diagnostico.get('status'),
                            iteraciones=diagnostico.get('iterations'),
                            residuo_dinamico=diagnostico.get('res_dynamics'),
                            violacion_max=diagnostico.get('bound_violation'))
            if diagnostico:
                registro['diferencia_pico_N'] = pico-float(met['Fmax_'+metodo+'_N'])
                registro['diferencia_inclinacion_rad'] = inclinacion-float(met['Ang_'+metodo+'_rad'])
            filas.append(registro)
        print(f'Caso {indice} completo.', flush=True)
    return filas

if __name__ == '__main__':
    import argparse
    opciones = argparse.ArgumentParser(description=__doc__)
    opciones.add_argument('--salida', type=Path, default=Path('Cotejo_independiente_nuevo.csv'))
    archivo = opciones.parse_args().salida
    if archivo.exists():
        opciones.error('Elija una salida nueva para conservar la comparación anterior.')
    filas = verificar()
    with archivo.open('x', encoding='utf-8', newline='') as salida:
        tabla = csv.DictWriter(salida, fieldnames=filas[0].keys())
        tabla.writeheader()
        tabla.writerows(filas)
    print('Cotejo guardado en', archivo.resolve())
