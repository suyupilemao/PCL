from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import rc, rcParams

root = Path(__file__).resolve().parent

def load_density(filename):
    data = np.loadtxt(root / filename)
    rho = (data[:, 1::2] + 1j*data[:, 2::2]).reshape(-1, 2, 2)
    if not np.isfinite(data).all():
        raise ValueError(f'Nonfinite values in {filename}')
    trace_error = np.max(np.abs(np.trace(rho, axis1=1, axis2=2)-1))
    hermiticity_error = np.max(np.abs(rho - rho.conj().transpose(0,2,1)))
    print(filename, 'trace error', trace_error, 'Hermiticity error', hermiticity_error,
          'minimum eigenvalue', np.linalg.eigvalsh(rho).min())
    return data[:, 0], rho

rc('font', **{'family': 'sans-serif', 'sans-serif': ['ptmr8t']})
rc('text', usetex=True)
plt.rc('font', family='serif')
rcParams['axes.linewidth'] = 1.
rcParams['xtick.major.size'] = 3
rcParams['xtick.minor.size'] = 1
rcParams['ytick.major.size'] = 3
rcParams['ytick.minor.size'] = 1
rcParams['xtick.major.width'] = .8
rcParams['xtick.minor.width'] = .8
rcParams['ytick.major.width'] = .8
rcParams['ytick.minor.width'] = .8
rcParams['text.latex.preamble'] = (r'\usepackage{amsmath,amssymb,bm}'
    r'\usepackage[T1]{fontenc}\usepackage{newtxtext}\usepackage{newtxmath}')
plt.rcParams['figure.figsize'] = np.array([1, .9])*246/72
fontsize = 12
plt.rc('font', size=fontsize)
for kind in ('axes', 'xtick', 'ytick', 'legend'):
    if kind == 'axes':
        plt.rc(kind, titlesize=fontsize, labelsize=fontsize)
    elif kind == 'legend':
        plt.rc(kind, fontsize=fontsize)
    else:
        plt.rc(kind, labelsize=fontsize)

fig, axes = plt.subplots(2, sharey=False, sharex=False)
axes[0].set_position([.01, .125, .5, .5])
axes[1].set_position([.71, .125, .5, .5])
for axis in axes:
    axis.tick_params(axis='both', direction='in', which='both', top=True, right=True)

# epsilon=alpha=1, lambda=0.8, K=2.
# PCL: Hs=sigma_z, S=sigma_plus, per-index L=6,
# g=exp[-0.8^2*2.0724695473205292/2]=0.5152050742552514.
# CL (linearized): Hs=sigma_z+sigma_x, Q=-0.8*sigma_y.
# CL (sigma_x): Hs=sigma_z, Q=0.8*sigma_x.
curves = [
    ('pcl.dat', 'PCL', dict(color='#3553FBDF', linewidth=1.2)),
    ('cl_linearized.dat', 'CL (linearized)', dict(color='#ED4407', linewidth=1.2, alpha=.7)),
    ('cl_sigma_x.dat', r'CL ($\hat\sigma_x$)', dict(color='#238679', linewidth=1.2, linestyle='-')),
]
unit = np.pi/np.sqrt(2)
for filename, label, style in curves:
    t, rho = load_density(filename)
    sx = (rho[:,0,1]+rho[:,1,0]).real
    sy = (1j*(rho[:,0,1]-rho[:,1,0])).real
    sz = (rho[:,0,0]-rho[:,1,1]).real
    radius = np.sqrt(sx*sx+sy*sy+sz*sz)
    axes[0].plot(t/unit, sz, label=label, **style)
    axes[1].plot(t/unit, radius, **style)

axes[0].set_ylim(-.8, 1.2)
axes[1].set_ylim(-.05, 1.1)
for axis in axes:
    axis.set_xlim(-.2, 10.2)
    axis.set_xticks([0,5,10])
    axis.set_xticks([1,2,3,4,6,7,8,9], minor=True)
    axis.set_xlabel(r'$t$ in $\pi / \sqrt{\epsilon_{\rm S}^2+\alpha^2}$')
axes[0].legend(frameon=False, loc='upper right', fontsize=8.5, handlelength=1.4,
               handletextpad=.5, labelspacing=.35)
axes[0].set_ylabel(r'$\bar\sigma_z(t)$', labelpad=1.5)
axes[1].set_ylabel(r'$|{\bar{\bm\sigma}(t)}|$', labelpad=1.5)
axes[0].text(0,1.02,r'\textbf{(a)}',fontsize=fontsize)
axes[1].text(0,.98,r'\textbf{(b)}',fontsize=fontsize)
for extension in ('pdf','png'):
    fig.savefig(root / f'fig2.{extension}', bbox_inches='tight', pad_inches=.05, dpi=300)
