"""Genera las tres figuras del artículo a partir de las señales incluidas en evidencia/."""
import argparse
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from matplotlib.lines import Line2D

METODOS = ['PID','LQR','NMPC','Traj']
NOMBRES = ['PD en cascada','LQR lineal','Optimización con rampa','Optimización con MAT']
COLORES = ['#9a5829','#517142','#687287','#125d89']
ESTILOS = ['--','-.',':','-']

def leer(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def guardar(fig,out,nombre):
    fig.savefig(out/(nombre+'.pdf'),bbox_inches='tight',pad_inches=.04,metadata={'Creator':'Matplotlib','CreationDate':None,'ModDate':None})
    plt.close(fig)

def graficar(fuente,out):
    out.mkdir(parents=True,exist_ok=True)
    datos=leer(fuente/'resumen_vuelos.csv')
    destinos=leer(fuente/'comparacion_ECC.csv')
    plt.rcParams.update({'font.size':8.3,'axes.spines.top':False,'axes.spines.right':False,'axes.labelsize':8.3,
                         'xtick.labelsize':7.6,'ytick.labelsize':7.6,'axes.linewidth':.6,'axes.axisbelow':True,'pdf.fonttype':42,
                         'legend.fontsize':7.4,'lines.linewidth':1.5})
    grupos=np.arange(1,8)
    fig,ax=plt.subplots(figsize=(4.4,2.6),layout='constrained')
    for j,(m,n,c) in enumerate(zip(METODOS,NOMBRES,COLORES)):
        vals=[float(v['E_escala_J'])/1000 for v in datos if v['metodo']==m]
        ax.bar(grupos+(j-1.5)*.19,vals,width=.18,color=c,label=n)
    ax.legend(frameon=False,loc='upper left');ax.grid(axis='y',alpha=.23)
    ax.set(xticks=grupos,xlabel='Destino',ylabel='Energía estimada (kJ)')
    guardar(fig,out,'energia')

    fig,axs=plt.subplots(2,4,figsize=(6.95,3.04),layout='constrained')
    for k,(d,ax) in enumerate(zip(destinos,axs.ravel()),1):
        objetivo=np.array([float(d['destino_'+v+'_m']) for v in 'xyz'])
        for m,n,c,ls in zip(METODOS,NOMBRES,COLORES,ESTILOS):
            x=np.genfromtxt(fuente/'trazas'/f'caso_{k:02}'/(m+'.csv'),names=True,delimiter=',')
            pos=np.column_stack([x[h] for h in ('x','y','z')])
            ax.plot(x['t_s'],np.linalg.norm(objetivo-pos,axis=1),color=c,ls=ls)
        ax.set(title=f'Caso {k}',xlim=(0,float(x['t_s'][-1])),ylim=(0,None))
        ax.title.set_fontsize(8.2);ax.grid(alpha=.22);ax.xaxis.set_major_locator(MaxNLocator(nbins=4,integer=True));ax.yaxis.set_major_locator(MaxNLocator(nbins=3,integer=True))
        if k in (1,5):ax.set_ylabel('Distancia (m)')
        if k>=5:ax.set_xlabel('Tiempo (s)')
    axs[1,3].axis('off')
    axs[1,3].legend(handles=[Line2D([],[],color=c,ls=ls,label=n) for n,c,ls in zip(NOMBRES,COLORES,ESTILOS)],loc='center left',frameon=False,fontsize=7)
    guardar(fig,out,'convergencia')

    fig=plt.figure(figsize=(4.35,1.85),layout='constrained')
    ax1=fig.add_subplot(1,2,1,projection='3d');ax2=fig.add_subplot(1,2,2)
    for m,n,c,ls in zip(METODOS,NOMBRES,COLORES,ESTILOS):
        x=np.genfromtxt(fuente/'trazas/caso_01'/(m+'.csv'),names=True,delimiter=',')
        ax1.plot(x['x'],x['y'],x['z'],color=c,ls=ls,label=n)
        ax2.plot(x['t_s'][:-1],x['F1_N'][:-1],color=c,ls=ls,label=n)
    ax1.scatter([7],[7],[7],s=26,facecolor='white',edgecolor='black',zorder=8)
    ax1.set(xlabel='x',ylabel='y',zlabel='z')
    ax1.view_init(22,-58);ax1.set_box_aspect((1,1,1))
    ax1.tick_params(labelsize=6.9,pad=0)
    for axis in [ax1.xaxis,ax1.yaxis,ax1.zaxis]:
        axis.set_major_locator(MaxNLocator(nbins=3,integer=True));axis.labelpad=-1
    ax2.set(xlabel='Tiempo (s)',ylabel='Empuje (N)',ylim=(0,None));ax2.grid(alpha=.23)
    ax2.xaxis.set_major_locator(MaxNLocator(nbins=3));ax2.yaxis.set_major_locator(MaxNLocator(nbins=3))
    ax2.legend(['PD','LQR','Rampa','MAT'],frameon=False,loc='upper right',fontsize=7.1,ncol=2,columnspacing=.6,handlelength=1.5,labelspacing=.05,borderpad=.15)
    guardar(fig,out,'trayectoria_empuje')

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__);cli.add_argument('--datos',type=Path,required=True);cli.add_argument('--salida',type=Path,required=True)
    args=cli.parse_args();graficar(args.datos,args.salida)
