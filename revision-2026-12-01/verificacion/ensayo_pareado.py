"""Ensayo a duración fija con la misma planta, referencia y modelo de potencia."""
import argparse
import csv
import json
import platform
from pathlib import Path

import repetir as serie
import casadi as ca
import numpy as np
import scipy
from scipy.io import savemat
from scipy.linalg import solve_continuous_are

POS = [0, 2, 4]
VEL = [1, 3, 5]
ACT = [6, 8, 10]
TASA = [7, 9, 11]
ESTADOS = ['x', 'vx', 'y', 'vy', 'z', 'vz', 'phi', 'p', 'theta', 'q', 'psi', 'r']
VIRTUALES = ['delta_Fz', 'tau_phi', 'tau_theta', 'tau_psi']
PERFILES = ['Rampa', 'Cubica']
METODOS = ['PD', 'PID', 'LQR', 'Optimo']
MEZCLA = np.array([[1., 1., 1., 1.], [0., -serie.BRAZO, 0., serie.BRAZO],
                   [-serie.BRAZO, 0., serie.BRAZO, 0.],
                   np.array([-1., 1., -1., 1.]) * serie.COEF_PAR / serie.COEF_EMPUJE])
INV_MEZCLA = np.linalg.solve(MEZCLA, np.eye(4))
HOVER = serie.MASA * serie.GRAVEDAD
BASE = Path(__file__).resolve().parents[1]


def escribir_csv(ruta, filas):
    with ruta.open('w', encoding='utf-8', newline='') as archivo:
        tabla = csv.DictWriter(archivo, fieldnames=list(filas[0]))
        tabla.writeheader()
        tabla.writerows(filas)


def linealizar():
    x = ca.SX.sym('x', 12)
    mando = ca.SX.sym('mando', 4)
    fuerzas = ca.mtimes(INV_MEZCLA, mando + ca.DM([HOVER, 0, 0, 0]))
    rhs = (serie.paso(x, fuerzas) - x) / serie.TS
    evaluar = ca.Function('jac_cont', [x, mando], [rhs, ca.jacobian(rhs, x), ca.jacobian(rhs, mando)])
    residuo, a, b = [np.asarray(v) for v in evaluar(np.zeros(12), np.zeros(4))]
    assert np.max(np.abs(residuo)) < 1e-11
    assert np.allclose([a[1,8], a[3,6]], [serie.GRAVEDAD, -serie.GRAVEDAD])
    assert np.allclose(b, serie.B)
    assert np.allclose(MEZCLA @ INV_MEZCLA, np.eye(4))
    matriz_p = solve_continuous_are(a, b, serie.Q, serie.R)
    ganancia = np.linalg.solve(serie.R, b.T @ matriz_p)
    assert np.max(np.real(np.linalg.eigvals(a-b@ganancia))) < 0
    return a, b, ganancia


def referencia(posicion, t, duracion, perfil):
    q = t / duracion
    s = np.minimum(1, t/(.65*duracion)) if perfil == 'Rampa' else 3*q**2-2*q**3
    return posicion[:, None] * s


def simular_base(ref, metodo, ganancia):
    n = ref.shape[1]-1
    estados = np.zeros((12, n+1))
    fuerzas = np.zeros((4, n))
    integral = np.zeros(3)
    for k in range(n):
        x = estados[:, k]
        if metodo == 'LQR':
            error = x.copy()
            error[POS] = np.clip(x[POS]-ref[:, k], -4, 4)
            virtual = np.clip(-ganancia@error, [-6,-.5,-.5,-.1], [7,.5,.5,.1])
            virtual[0] += HOVER
        else:
            error = np.clip(ref[:,k]-x[POS], -8, 8)
            orden = 2.4*error - 2.8*x[VEL]
            if metodo == 'PID':
                integral = np.clip(integral+serie.TS*error, -2, 2)
                orden += .1*integral
            deseada = np.clip(np.array([-orden[1], orden[0], 0])/serie.GRAVEDAD, -.6, .6)
            virtual = np.r_[HOVER+orden[2], 1.2*(deseada-x[ACT])-.22*x[TASA]]
        fuerzas[:, k] = np.clip(INV_MEZCLA@virtual, .1, 14.8)
        estados[:, k+1] = np.asarray(serie.paso(x, fuerzas[:,k])).ravel()
    return estados, fuerzas


def metricas(x, f, objetivo):
    if not np.isfinite(x).all() or not np.isfinite(f).all():
        raise ValueError('La simulación contiene datos no finitos.')
    err = np.linalg.norm(x[POS,-1] - objetivo)
    angulo = np.max(np.abs(x[[6,8],:]))
    defecto = np.max(np.abs(x[:,1:] - np.array(serie.paso.map(f.shape[1])(x[:,:-1],f))))
    viol_f = max(0., .1-f.min(), f.max()-14.8)
    viol_ang = max(0., angulo-1.)
    assert defecto < 1e-6
    return dict(Energia_J=serie.C_POW*serie.TS*np.sum(f**1.5), Error_m=err,
                Error_pct=100*err/np.linalg.norm(objetivo), Rapidez_m_s=np.linalg.norm(x[VEL,-1]),
                Fmin_N=f.min(), Fmax_N=f.max(), Inclinacion_rad=angulo, Exceso_F_N=viol_f,
                Exceso_angular_rad=viol_ang, Residuo_dinamico=defecto,
                Cumple_cotas=int(viol_f<=1e-6 and viol_ang<=1e-6))


def ejecutar(out):
    out.mkdir(parents=True, exist_ok=False)
    a,b,k_lqr = linealizar()
    escribir_csv(out/'K_LQR.csv', [dict(Entrada=n,**dict(zip(ESTADOS,f))) for n,f in zip(VIRTUALES,k_lqr)])
    savemat(out/'Modelo_hover.mat', dict(A=a,B=b,K=k_lqr,M=MEZCLA))
    csv_hist = BASE/'historico/Proyecto_Final_NMPC_UAV/resultados_articulo'
    with (csv_hist/'Tabla_III_Resultados.csv').open(encoding='utf-8-sig') as f_hist:
        matlab = list(csv.DictReader(f_hist))
    with (csv_hist/'Metricas_IPOPT_y_Esfuerzo.csv').open(encoding='utf-8-sig') as f_hist:
        ipopt_matlab = list(csv.DictReader(f_hist))
    filas, ahorros = [], []
    for i,(pos,tf) in enumerate(zip(serie.DESTINOS,serie.DURACIONES),1):
        n = round(tf/serie.TS)
        t = np.arange(n+1)*serie.TS
        objetivo=np.asarray(pos)
        traza=dict(t_s=t,tf_s=tf,objetivo=objetivo,c_pow=serie.C_POW,Ts=serie.TS)
        for perfil, etiqueta in zip(PERFILES, ['NMPC','Traj']):
            ref = referencia(objetivo,t,tf,perfil)
            traza['ref_'+perfil] = ref
            for metodo in METODOS:
                info={}
                if metodo=='Optimo':
                    x,f,info=serie.resolver_horizonte(objetivo,n,tf,etiqueta,medir_tiempo=True)
                    assert info['status']=='Solve_Succeeded'
                    assert info['iterations']==int(ipopt_matlab[i-1]['Iter_'+etiqueta])
                else:
                    x,f=simular_base(ref,metodo,k_lqr)
                medicion=metricas(x,f,objetivo)
                if info:
                    assert abs(medicion['Energia_J']-float(matlab[i-1]['E_'+etiqueta+'_J'])) < 1e-7
                    assert abs(medicion['Error_pct']-float(matlab[i-1]['SSE_'+etiqueta+'_pct'])) < 1e-7
                traza['X_'+perfil+'_'+metodo]=x
                traza['F_'+perfil+'_'+metodo]=f
                filas.append(dict(Caso=i,Perfil=perfil,Metodo=metodo,tf_s=tf,**medicion,
                                  Estado_IPOPT=info.get('status',''),Iteraciones=info.get('iterations',''),
                                  Tiempo_solve_ms=info.get('tiempo_ms','')))
        savemat(out/f'Caso_{i:02}.mat',traza,do_compression=True)
        print(f'Destino {i}/7',flush=True)
    assert len(filas)==56
    escribir_csv(out/'Resultados.csv',filas)
    for perfil in PERFILES:
        for base in METODOS[:-1]:
            eb=np.array([v['Energia_J'] for v in filas if v['Perfil']==perfil and v['Metodo']==base])
            eo=np.array([v['Energia_J'] for v in filas if v['Perfil']==perfil and v['Metodo']=='Optimo'])
            ahorros.append(dict(Perfil=perfil,Comparador=base,Casos=len(eb),
                          Ahorro_medio_pct=100*np.mean(1-eo/eb),
                          Ahorro_acumulado_pct=100*(1-eo.sum()/eb.sum()),
                          Suma_base_J=eb.sum(),Suma_optimo_J=eo.sum()))
    escribir_csv(out/'Ahorros.csv',ahorros)
    entorno=dict(Python=platform.python_version(),CasADi=ca.__version__,NumPy=np.__version__,SciPy=scipy.__version__,
                 SO=platform.system(),Arquitectura=platform.machine(),Ts_s=serie.TS,c_pow=serie.C_POW,
                 ipopt_tol=1e-6,ipopt_max_iter=1000,condicion_inicial='origen, reposo',
                 angulos='roll y pitch comprobados también en el nodo final',hilos_BLAS_solicitados=1)
    (out/'Entorno.json').write_text(json.dumps(entorno,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--salida',required=True,type=Path,help='Carpeta nueva.')
    ejecutar(parser.parse_args().salida)
