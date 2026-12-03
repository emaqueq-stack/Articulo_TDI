"""Comprueba los siete archivos MAT, los CSV de las dos implementaciones y los ahorros."""
import argparse
import csv
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.io import loadmat

RAIZ = Path(__file__).resolve().parents[1]
PERFILES = ('Rampa', 'Cubica')
METODOS = ('PD', 'PID', 'LQR', 'Optimo')
CLAVES = set(itertools.product(range(1, 8), PERFILES, METODOS))


def leer(ruta):
    with ruta.open(encoding='utf-8-sig', newline='') as fuente:
        return list(csv.DictReader(fuente))


def resultados(ruta):
    filas = leer(ruta)
    datos = {(int(row['Caso']), row['Perfil'], row['Metodo']): row for row in filas}
    if len(filas) != len(CLAVES) or datos.keys() != CLAVES:
        raise ValueError(f'Combinaciones incompletas o duplicadas en {ruta.name}')
    return datos


def maxabs(a):
    return float(np.max(np.abs(a)))


def paso_euler(x, f, cfg):
    phi, p, theta, q, psi, r = x[6:12]
    cp, sp, ct, st, cy, sy = np.cos(phi), np.sin(phi), np.cos(theta), np.sin(theta), np.cos(psi), np.sin(psi)
    empuje = f.sum(axis=0); w = np.sqrt(f / cfg['b']); wnet = w[0] - w[1] + w[2] - w[3]
    ix, iy, iz = (cfg[k] for k in ('Ixx', 'Iyy', 'Izz'))
    dx = np.empty_like(x); dx[::2] = x[1::2]
    dx[1] = ((sp*sy + cp*st*cy)*empuje - cfg['Ax']*x[1]) / cfg['m']
    dx[3] = ((-sp*cy + cp*st*sy)*empuje - cfg['Ay']*x[3]) / cfg['m']
    dx[5] = (cp*ct*empuje - cfg['Az']*x[5]) / cfg['m'] - cfg['g']
    dx[7] = ((iy-iz)*q*r - cfg['Jr']*wnet*q + cfg['l']*(f[3]-f[1]) - cfg['Ar']*p) / ix
    dx[9] = ((iz-ix)*p*r + cfg['Jr']*wnet*p + cfg['l']*(f[2]-f[0]) - cfg['Ar']*q) / iy
    dx[11] = ((ix-iy)*p*q + cfg['d_c']/cfg['b']*(-f[0]+f[1]-f[2]+f[3]) - cfg['Ar']*r) / iz
    return x + cfg['Ts']*dx


def verificar(matlab, python):
    tabla = resultados(matlab / 'Resultados_MATLAB.csv'); otra = resultados(python / 'Resultados.csv')
    cotejo = resultados(matlab / 'Cotejo_python.csv')
    mod = loadmat(matlab / 'Modelo_hover.mat', simplify_cells=True); cfg = mod['cfg']
    np.testing.assert_allclose([mod['A'][1, 8], mod['A'][3, 6]], [cfg['g'], -cfg['g']])
    np.testing.assert_allclose(mod['M'][-1], cfg['d_c'] / cfg['b'] * np.array([-1, 1, -1, 1]))
    if np.max(np.linalg.eigvals(mod['A'] - mod['B'] @ mod['K']).real) >= 0:
        raise ValueError('El lazo linealizado no es estable.')
    ganancias = leer(matlab / 'K_LQR.csv')
    kcsv = [[float(v) for k, v in row.items() if k != 'Entrada'] for row in ganancias]
    np.testing.assert_allclose(mod['K'], kcsv, atol=1e-12)
    informe = {k: 0. for k in ('max_delta_energia_csv_J', 'max_delta_energia_cotejo_matlab_J',
                                 'max_delta_energia_reintegrada_vs_csv_J', 'max_delta_estado_entre_trazas',
                                 'max_delta_fuerza_entre_trazas_N', 'max_residuo_Euler', 'max_exceso_empuje_N',
                                 'max_exceso_angular_rad', 'max_inclinacion_rad')}
    resueltos = 0
    for c in range(1, 8):
        mat = loadmat(matlab / f'Caso_{c:02d}.mat', simplify_cells=True)
        py = loadmat(python / f'Caso_{c:02d}.mat', simplify_cells=True)
        tf = cfg['tiempos_tf'][c-1]; dt = cfg['Ts']; n = round(tf / dt)
        objetivo = np.asarray(mat['objetivo'], dtype=float)
        np.testing.assert_array_equal(objetivo, cfg['puntos'][c-1]); np.testing.assert_allclose(mat['tf_s'], tf)
        np.testing.assert_allclose(mat['t_s'], np.arange(n+1)*dt, atol=1e-13)
        np.testing.assert_allclose([mat['Ts'], mat['c_pow']], [dt, cfg['c_pow']])
        for perfil in PERFILES:
            q = mat['t_s'] / tf
            s = np.minimum(q/.65, 1) if perfil == 'Rampa' else 3*q**2-2*q**3
            np.testing.assert_allclose(mat['ref_'+perfil], objetivo[:, None]*s, atol=2e-13)
            for metodo in METODOS:
                key = (c, perfil, metodo); row, ref = tabla[key], otra[key]; suf = perfil+'_'+metodo
                x = mat['X_'+suf]; f = mat['F_'+suf]
                if x.shape != (12, n+1) or f.shape != (4, n) or not np.all(np.isfinite(x)) or not np.all(np.isfinite(f)):
                    raise ValueError(f'Traza inválida en {key}')
                np.testing.assert_allclose(x[:,0], 0, atol=1e-12)
                cambio_x = maxabs(x-py['X_'+suf]); cambio_f = maxabs(f-py['F_'+suf])
                np.testing.assert_allclose(x, py['X_'+suf], rtol=0, atol=1e-10)
                np.testing.assert_allclose(f, py['F_'+suf], rtol=0, atol=1e-10)
                e = float(cfg['c_pow']*dt*np.sum(f**1.5)); err = np.linalg.norm(x[[0,2,4],-1]-objetivo)
                ang = maxabs(x[[6,8]]); residuo = maxabs(paso_euler(x[:,:-1], f, cfg) - x[:,1:])
                exceso = max(0., cfg['F_min']-f.min(), f.max()-cfg['F_max']); exceso_ang = max(0., ang-cfg['ang_max'])
                reconstruido = {'Energia_J': e, 'Error_m': err, 'Error_pct': 100*err/np.linalg.norm(objetivo),
                                'Rapidez_m_s': np.linalg.norm(x[[1,3,5], -1]), 'Fmin_N': f.min(), 'Fmax_N': f.max(),
                                'Inclinacion_rad': ang, 'Exceso_F_N': exceso, 'Exceso_angular_rad': exceso_ang,
                                'Residuo_dinamico': residuo}
                for campo, valor in reconstruido.items():
                    np.testing.assert_allclose(valor, float(row[campo]), rtol=1e-13, atol=1e-12)
                # Reintegrar cada conjunto por separado detecta también un CSV Python desactualizado.
                e_python = float(cfg['c_pow'] * dt * np.sum(py['F_'+suf]**1.5))
                np.testing.assert_allclose(e_python, float(ref['Energia_J']), rtol=1e-13, atol=1e-12)
                for campo in ('Energia_J', 'Error_m', 'Rapidez_m_s', 'Fmax_N', 'Inclinacion_rad'):
                    registro = cotejo[key]
                    valor_matlab = float(registro[campo])
                    valor_python = float(registro[campo+'_Python'])
                    np.testing.assert_allclose(valor_matlab, float(row[campo]), rtol=1e-13, atol=1e-12)
                    # El cotejo lo escribió MATLAB antes de redondear ambos valores para el CSV.
                    tolerancia_csv = 1e-12 + 2e-14 * max(abs(valor_matlab), abs(valor_python))
                    np.testing.assert_allclose(float(registro['Dif_'+campo]), valor_matlab-valor_python,
                                               rtol=0, atol=tolerancia_csv)
                    np.testing.assert_allclose(valor_python, float(ref[campo]), rtol=1e-12, atol=1e-10)
                if int(row['Cumple_cotas']) != 1 or exceso > 1e-6 or exceso_ang > 1e-6:
                    raise ValueError(f'Incumplimiento de cotas en {key}')
                if metodo == 'Optimo':
                    if row['Estado_IPOPT'] != 'Solve_Succeeded' or row['Estado_IPOPT'] != ref['Estado_IPOPT'] or int(row['Iteraciones']) != int(ref['Iteraciones']):
                        raise ValueError(f'Revisar solución de {key}')
                    resueltos += 1
                cambios = [abs(float(row['Energia_J'])-float(ref['Energia_J'])), abs(float(cotejo[key]['Dif_Energia_J'])),
                           abs(float(row['Energia_J'])-e), cambio_x, cambio_f, residuo, exceso, exceso_ang, ang]
                for k, v in zip(informe, cambios, strict=True):
                    informe[k] = max(informe[k], float(v))
    ahorros = leer(matlab / 'Ahorros_MATLAB.csv')
    if {(f['Perfil'], f['Comparador']) for f in ahorros} != set(itertools.product(PERFILES, METODOS[:3])) or len(ahorros) != 6:
        raise ValueError('Comparaciones de ahorro incompletas o duplicadas.')
    for fila in ahorros:
        perfil = fila['Perfil']; base = fila['Comparador']
        opt = np.array([float(tabla[c, perfil, 'Optimo']['Energia_J']) for c in range(1, 8)])
        eb = np.array([float(tabla[c, perfil, base]['Energia_J']) for c in range(1, 8)])
        calculos = [100*np.mean(1-opt/eb), 100*(1-opt.sum()/eb.sum())]
        np.testing.assert_allclose(calculos, [float(fila[n]) for n in ('Ahorro_medio_pct','Ahorro_acumulado_pct')], atol=1e-12, rtol=0)
    medidas = [float(r['Tiempo_solve_ms']) for r in leer(matlab / 'Cronometro_MATLAB.csv') if r['Uso']=='Medicion']
    entorno = json.loads((matlab / 'Entorno_MATLAB.json').read_text(encoding='utf-8-sig'))
    cron = entorno['cronometro_caso1']
    np.testing.assert_allclose([len(medidas), np.mean(medidas), np.std(medidas, ddof=1)],
                               [cron['mediciones'], cron['media_ms'], cron['desviacion_muestral_ms']])
    return dict(combinaciones=len(tabla), optimizaciones_exitosas=resueltos, **informe)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--matlab', type=Path, default=RAIZ / 'resultados_matlab')
    parser.add_argument('--python', type=Path, default=RAIZ / 'resultados_python')
    args = parser.parse_args()
    print(json.dumps(verificar(args.matlab, args.python), indent=2, ensure_ascii=False))
