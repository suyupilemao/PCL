"""Run next to K2.dat, K3.dat and K4.dat; pass the Drude-K-test directory as argument."""
import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parent
bath=Path(sys.argv[1]) if len(sys.argv)>1 else root.parents[1]
plt.rcParams.update({'font.family':'serif','font.size':9,'text.usetex':True,
                     'text.latex.preamble':r'\usepackage{amsmath,amssymb,bm}',
                     'axes.linewidth':1.,'legend.frameon':False,
                     'xtick.direction':'in','ytick.direction':'in',
                     'xtick.top':True,'ytick.right':True,
                     'xtick.major.size':3,'ytick.major.size':3,
                     'xtick.major.width':.8,'ytick.major.width':.8})
fig,(a,b)=plt.subplots(1,2,figsize=(6.65,2.36))
fig.subplots_adjust(left=.082,right=.987,bottom=.205,top=.95,wspace=.33)
w=np.linspace(-10,10,4001)
styles=[dict(color='#3A65E7',lw=1.0,zorder=1),dict(color='#1BB9BE',lw=1.0,ls='--',zorder=3),
        dict(color='#D80707',lw=.65,zorder=2,linestyle='-',marker='.',markersize=3.0)]
for k,style in zip((2,3,4),styles):
    eta=np.loadtxt(bath/f'K{k}/etal.dat',dtype=complex)
    gamma=np.loadtxt(bath/f'K{k}/expn.dat',dtype=complex)
    cw=(eta[:,None]/(gamma[:,None]-1j*w)).sum(axis=0).real
    data=np.loadtxt(root/f'K{k}.dat')
    t=data[:,0]
    assert len(t)==40001 and t[-1]==50 and np.isfinite(data).all()
    a.plot(w,cw,markevery=(40,170),label=rf'$K={k}$',**style)
    b.plot(t,data[:,1]-data[:,7],markevery=(400,1550),**style)
a.set(xlim=(-10,10),xlabel=r'$\omega$ in $\epsilon_{\rm S}$',ylabel=r'$C(\omega)$')
b.set(xlim=(0,50),xlabel=r'$t$ in $\epsilon_{\rm S}^{-1}$',ylabel=r'$\bar{\sigma}_z(t)$')
a.legend(loc='lower right', bbox_to_anchor=(.95,.5),handlelength=.9)
for ax,label in zip((a,b),('(a)','(b)')):
    ax.text(.02,.98,label,transform=ax.transAxes,ha='left',va='top')
for ext in ('pdf','png'):
    fig.savefig(root/f'fig_sm_K.{ext}',dpi=300)
