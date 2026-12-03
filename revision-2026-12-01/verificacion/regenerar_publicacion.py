"""Regenera las tablas IV, V, VII y VIII y las cuatro figuras desde la corrida MATLAB."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MaxNLocator
from scipy.io import loadmat

from figura_comparacion import graficar as graficar_ahorro

RAIZ = Path(__file__).resolve().parents[1]
METODOS = ('PD', 'PID', 'LQR', 'Optimo')
CASOS = range(1, 8)
NOMBRES = {'PD': 'PD', 'PID': 'PID', 'LQR': 'LQR', 'Optimo': 'Optimización'}
COLORES = {'PD': '#41556a', 'PID': '#ac5a21', 'LQR': '#1c756e', 'Optimo': '#723d84'}
ESTILOS = {'PD': ':', 'PID': '--', 'LQR': '-.', 'Optimo': '-'}


def leer(ruta):
    with ruta.open(encoding='utf-8-sig', newline='') as archivo:
        return list(csv.DictReader(archivo))


def tabla(salida, archivo, macro, filas):
    cuerpo = '\n'.join(' & '.join(fila) + r' \\' for fila in filas)
    (salida / archivo).write_text('\\newcommand{\\' + macro + '}{%\n' + cuerpo + '\n}\n', encoding='utf-8')


def exportar_tablas(datos, resumen, trazas, salida):
    cubica, rampa, solver = [], [], []
    for caso, traza in trazas.items():
        meta = traza['objetivo'].astype(float)
        coords = '$(' + ', '.join(str(int(x)) for x in meta) + ')$'
        fila = [str(caso), coords, f"{traza['tf_s']:.2f}", f'{np.linalg.norm(meta):.2f}']
        for metodo in METODOS:
            registro = datos[caso, 'Cubica', metodo]
            fila.extend(f'{float(registro[campo]):.2f}' for campo in ('Energia_J', 'Error_pct'))
        cubica.append(fila)
        rampa.append([str(caso)] + [f"{float(datos[caso, 'Rampa', m]['Energia_J']):.2f}" for m in METODOS])
        fila = [str(caso)]
        for perfil in ('Rampa', 'Cubica'):
            reg = datos[caso, perfil, 'Optimo']
            ms, it, f, ang = [float(reg[c]) for c in ('Tiempo_solve_ms', 'Iteraciones', 'Fmax_N', 'Inclinacion_rad')]
            fila.extend((f'{ms:.1f}', str(int(it)), f'{f:.2f}', f'{ang:.2f}'))
        solver.append(fila)
    ahorros = []
    for metodo in METODOS[:3]:
        fila = [metodo]
        for perfil in ('Rampa', 'Cubica'):
            valores = resumen[perfil, metodo]
            fila.extend(f'{float(valores[campo]):.2f}' for campo in ('Ahorro_medio_pct', 'Ahorro_acumulado_pct'))
        ahorros.append(fila)
    tabla(salida, 'tabla_energia.tex', 'filasEnergia', cubica)
    tabla(salida, 'tabla_solucion.tex', 'filasSolucion', solver)
    tabla(salida, 'tabla_comun.tex', 'filasComun', rampa)
    tabla(salida, 'tabla_pareada.tex', 'filasPareadas', ahorros)


def estilo(metodo):
    return dict(label=NOMBRES[metodo], color=COLORES[metodo], ls=ESTILOS[metodo], lw=1.35,
                zorder={'Optimo': 3, 'LQR': 4, 'PID': 5, 'PD': 6}[metodo])


def guardar(fig, ruta):
    fig.savefig(ruta, metadata={'CreationDate': None, 'ModDate': None})
    plt.close(fig)


def figura_energia(datos, ruta):
    fig, ax = plt.subplots(figsize=(3.6, 2.22), layout='constrained')
    casos = np.array(list(CASOS))
    for i, metodo in enumerate(METODOS):
        valores = [float(datos[c, 'Cubica', metodo]['Energia_J']) / 1000 for c in casos]
        ax.bar(casos + .19 * (i - 1.5), valores, width=.17, color=COLORES[metodo],
               edgecolor=COLORES[metodo], label=NOMBRES[metodo])
    ax.set(xlabel='Destino', ylabel='Energía estimada (kJ)', xticks=casos, ylim=(0, 4.25))
    ax.grid(axis='y', color='#dce2e5', lw=.55)
    ax.set_axisbelow(True)
    ax.legend(loc='upper left', ncol=2, frameon=False, columnspacing=1.2)
    guardar(fig, ruta)


def figura_distancias(trazas, ruta):
    fig, axes = plt.subplots(2, 4, figsize=(7.0, 2.42), layout='constrained')
    for caso, traza in trazas.items():
        ax = axes.flat[caso-1]
        for metodo in METODOS:
            x = traza['X_Cubica_' + metodo]
            d = np.linalg.norm(traza['objetivo'][:, None] - x[[0, 2, 4]], axis=0)
            ax.plot(traza['t_s'], d, **estilo(metodo))
        ax.set(xlim=(0, traza['tf_s']), ylim=(0, np.linalg.norm(traza['objetivo']) * 1.07),
               title=f'Destino {caso}')
        ax.xaxis.set_major_locator(MaxNLocator(3, integer=True))
        ax.yaxis.set_major_locator(MaxNLocator(3, integer=True))
        ax.grid(axis='y', color='#dce2e5', lw=.55)
    axes.flat[-1].axis('off')
    axes.flat[-1].legend(*axes.flat[0].get_legend_handles_labels(), loc='center', frameon=False)
    fig.supxlabel('Tiempo (s)', fontsize=8)
    fig.supylabel('Distancia al destino (m)', fontsize=8)
    guardar(fig, ruta)


def figura_trayectoria(traza, ruta):
    fig = plt.figure(figsize=(3.70, 2.42))
    fig.subplots_adjust(left=.008, right=.985, top=.71, bottom=.19, wspace=.36)
    ax = fig.add_subplot(121, projection='3d')
    fuerza = fig.add_subplot(122)
    for metodo in METODOS:
        x = traza['X_Cubica_' + metodo]
        ax.plot(x[0], x[2], x[4], **estilo(metodo))
        f = traza['F_Cubica_' + metodo][0]
        fuerza.step(traza['t_s'], np.append(f, f[-1]), where='post', **estilo(metodo))
    ax.scatter(*traza['objetivo'], s=23, color='black', marker='x', lw=1.05, label='Destino')
    ax.set(xlim=(0, 8), ylim=(0, 8), zlim=(0, 8), xticks=(0, 4, 8), yticks=(0, 4, 8), zticks=(0, 4, 8))
    for axis, nombre in ((ax.xaxis, 'x'), (ax.yaxis, 'y'), (ax.zaxis, 'z')):
        axis.set_tick_params(labelsize=6, pad=-4)
        axis.labelpad = -7
        axis.set_label_text(nombre, fontsize=7)
    ax.set_box_aspect((1, 1, 1)); ax.view_init(elev=22, azim=-65)
    fuerza.set(xlabel='Tiempo (s)', ylabel='Empuje del rotor 1 (N)', xlim=(0, traza['tf_s']))
    fuerza.yaxis.set_major_locator(MaxNLocator(4, integer=True)); fuerza.xaxis.set_major_locator(MaxNLocator(3))
    fuerza.grid(axis='y', color='#dce2e5', lw=.55)
    fig.legend(*ax.get_legend_handles_labels(), loc='upper center', bbox_to_anchor=(.505, 1.01),
               ncol=3, frameon=False, columnspacing=.9, handlelength=1.7)
    guardar(fig, ruta)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--datos', type=Path, default=RAIZ / 'resultados_matlab')
    parser.add_argument('--salida', type=Path, required=True, help='Directorio de fuentes de Overleaf')
    args = parser.parse_args()
    resultados = args.datos / 'Resultados_MATLAB.csv'
    datos = {(int(f['Caso']), f['Perfil'], f['Metodo']): f for f in leer(resultados)}
    resumen = {(f['Perfil'], f['Comparador']): f for f in leer(args.datos / 'Ahorros_MATLAB.csv')}
    trazas = {c: loadmat(args.datos / f'Caso_{c:02d}.mat', simplify_cells=True) for c in CASOS}
    figuras = args.salida / 'figuras'; figuras.mkdir(parents=True, exist_ok=True)
    exportar_tablas(datos, resumen, trazas, args.salida)
    plt.rcParams.update({'font.size': 8, 'axes.titlesize': 8, 'axes.labelsize': 8, 'legend.fontsize': 7.2,
                         'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42,
                         'lines.dash_capstyle': 'round', 'axes.titlepad': 2, 'xtick.major.size': 2.5, 'ytick.major.size': 2.5})
    figura_energia(datos, figuras / 'energia.pdf')
    figura_distancias(trazas, figuras / 'convergencia.pdf')
    figura_trayectoria(trazas[1], figuras / 'trayectoria_empuje.pdf')
    graficar_ahorro(resultados, figuras / 'referencias_comunes.pdf')


if __name__ == '__main__':
    main()
