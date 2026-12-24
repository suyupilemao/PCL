from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import rc, rcParams

root = Path(__file__).resolve().parent
rc('font', **{'family': 'sans-serif', 'sans-serif': ['ptmr8t']})
rc('text', usetex=True)
plt.rc('font', family='serif')
rcParams.update({'axes.linewidth':1., 'xtick.major.size':3, 'xtick.minor.size':1,
                 'ytick.major.size':3,'ytick.minor.size':1,
                 'xtick.major.width':.8,'xtick.minor.width':.8,
                 'ytick.major.width':.8,'ytick.minor.width':.8,
                 'text.latex.preamble':r'\usepackage{amsmath,amssymb,bm}\usepackage[T1]{fontenc}\usepackage{newtxtext}\usepackage{newtxmath}'})
plt.rcParams['figure.figsize'] = np.array([1,.9])*246/72
fontsize=12
plt.rc('font',size=fontsize)
plt.rc('axes',titlesize=fontsize,labelsize=fontsize)
plt.rc('xtick',labelsize=fontsize)
plt.rc('ytick',labelsize=fontsize)
plt.rc('legend',fontsize=fontsize)
fig, axes = plt.subplots(2,2)
positions=[(.01,.125,.5,.5),(.71,.125,.5,.5),
           (.01,-.575,.5,.5),(.71,-.575,.5,.5)]
panels=[axes[0,0],axes[1,0],axes[0,1],axes[1,1]]
colors=['#3553FBDF','#ED4407','#238679']
labels=['PCL','CL (linearized)',r'CL ($\hat\sigma_x$)']

def entropy(filename):
    a=np.loadtxt(root/filename)
    rho=(a[:,1::2]+1j*a[:,2::2]).reshape(-1,2,2)
    if not np.isfinite(a).all():
        raise ValueError(f'Nonfinite state in {filename}')
    p=np.linalg.eigvalsh(rho)
    print(filename,'min eigenvalue',p.min(),
          'trace drift',abs(p.sum(axis=1)-1).max())
    if p.min() < -1e-9 or p.max() > 1+1e-9:
        raise ValueError(f'Unphysical density matrix in {filename}')
    p=np.clip(p,0,1)
    # The continuous extension of p*log(p) equals zero at p=0.
    logp=np.zeros_like(p)
    np.log(p,out=logp,where=p>0)
    return a[:,0],-(p*logp).sum(axis=1)/np.log(2)

for i,(ax,lam,position) in enumerate(zip(panels,(.1,.5,1.,1.5),positions)):
    ax.set_position(position)
    files=[f'pcl-lambda{lam}-dt0.00125.dat',f'cl-lambda{lam}.dat',f'clx-lambda{lam}.dat']
    xmax=50 if lam==1.5 else 20
    ymax=.85 if lam==.1 else 1.15
    for j,(filename,color,label) in enumerate(zip(files,colors,labels)):
        t,sv=entropy(filename)
        print('visible entropy maximum',lam,label,sv[t<=xmax].max())
        ax.plot(t,sv,label=label,color=color,linewidth=1.2,
                linestyle='-',alpha=.8 if j==1 else 1)
    ax.set_xlim((-2,50) if lam==1.5 else (-1,21))
    ax.set_ylim(-.05,ymax)
    if lam == 1.5:
        ax.set_xticks([0,20,40,50])
    ax.tick_params(axis='both',which='both',direction='in',top=True,right=True)
    ax.set_xlabel(r'$t$ in $\epsilon_{\rm S}^{-1}$',labelpad=-.5)
    ax.set_ylabel(r'$S_{\rm vN}(t)/\ln 2$',labelpad=2)
    ax.legend(loc='lower right',frameon=False,handlelength=1.4,fontsize=8.5,
              labelspacing=.35,handletextpad=.5)
    ax.text(.4,.88,rf'\boldmath$\lambda={lam}$',transform=ax.transAxes,
            ha='left',va='center',fontsize=fontsize)
    ax.text(.01,.92,rf'\textbf{{({chr(97+i)})}}',transform=ax.transAxes,
            ha='left',va='center',fontsize=fontsize)
for ext in ('pdf','png'):
    fig.savefig(root/f'fig3.{ext}',bbox_inches='tight',pad_inches=.05,dpi=300)
