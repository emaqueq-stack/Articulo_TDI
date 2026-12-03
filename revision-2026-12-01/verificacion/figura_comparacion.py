"""Genera la figura del ensayo con referencias iguales a partir de Resultados.csv."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MaxNLocator


def graficar(origen, salida):
    with origen.open(encoding='utf-8-sig') as archivo:
        datos = {(int(r['Caso']),r['Perfil'],r['Metodo']):r for r in csv.DictReader(archivo)}
    casos=np.arange(1,8)
    def valores(perfil,metodo,columna):
        return np.array([float(datos[(i,perfil,metodo)][columna]) for i in casos])
    plt.rcParams.update({'font.size':8.6,'axes.labelsize':8.5,'legend.fontsize':8,
                         'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    fig, axes=plt.subplots(2,1,figsize=(3.7,2.95),sharex=True,layout='constrained')
    azul, ocre = '#165473','#9a562b'
    for perfil,leyenda,color,estilo,marca in [('Rampa','Rampa',ocre,'--','s'),('Cubica','Cúbica',azul,'-','o')]:
        eo=valores(perfil,'Optimo','Energia_J')
        eb=valores(perfil,'LQR','Energia_J')
        axes[0].plot(casos,100*(1-eo/eb),estilo,marker=marca,ms=3,lw=1.2,color=color,label=leyenda)
    for metodo,leyenda,color,estilo,marca in [('Optimo','Optimización',azul,'-','o'),('LQR','LQR',ocre,'--','s')]:
        axes[1].plot(casos,valores('Cubica',metodo,'Error_m'),estilo,marker=marca,ms=3,lw=1.2,color=color,label=leyenda)
    for ax in axes:
        ax.set_xticks(casos)
        ax.set_xlim(.8,7.2)
        ax.grid(axis='y',color='#d9dfe1',linewidth=.55)
        ax.yaxis.set_major_locator(MaxNLocator(4,integer=True))
        ax.tick_params(length=2.5)
    axes[0].set(ylabel='Ahorro frente\nal LQR (%)',ylim=(0,25))
    axes[0].legend(frameon=False,loc='upper right',ncol=2,columnspacing=1)
    axes[1].set(xlabel='Destino',ylabel='Error final con\nla cúbica (m)',ylim=(0,7.6))
    axes[1].legend(frameon=False,loc='upper right',ncol=2,columnspacing=1)
    salida.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(salida,metadata={'CreationDate':None,'ModDate':None})
    plt.close(fig)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--datos',required=True,type=Path)
    parser.add_argument('--salida',required=True,type=Path)
    args=parser.parse_args()
    graficar(args.datos,args.salida)
