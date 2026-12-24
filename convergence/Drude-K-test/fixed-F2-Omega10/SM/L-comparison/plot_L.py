from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
root = Path(__file__).resolve().parent
rhot_l = {}
for l in (2, 4, 6, 8):
    data = np.loadtxt(root / f'L{l}-0.00125.dat')
    t = data[:, 0]
    rhot_l[l] = data[:, 1::2].reshape(-1, 2, 2)

from matplotlib import rc
from matplotlib import rcParams

rc('font', **{'family': 'sans-serif', 'sans-serif': ['ptmr8t']})
rc('text', usetex=True)
plt.rc('font', family='serif')
rcParams['axes.linewidth'] = 1.
rcParams['xtick.major.size'] = 5-2
rcParams['xtick.minor.size'] = 3-2
rcParams['ytick.major.size'] = 5-2
rcParams['ytick.minor.size'] = 3-2
rcParams['xtick.major.width'] = 1.-0.2
rcParams['xtick.minor.width'] = 1.-0.2
rcParams['ytick.major.width'] = 1.-0.2
rcParams['ytick.minor.width'] = 1.-0.2
# rcParams['text.latex.preamble'] = r'\usepackage{amsmath, amssymb, bm}\usepackage[T1]{fontenc}\usepackage{newtxtext}\usepackage{newtxmath}'
rcParams['text.latex.preamble'] = r'\usepackage{amsmath, amssymb, bm}'

plt.rcParams['figure.figsize'] = np.array([0.9, 0.9]) * 246 / 72

fontsize = 9
plt.rc('font', size=fontsize)  # controls default text size
plt.rc('axes', titlesize=fontsize)  # fontsize of the title
plt.rc('axes', labelsize=fontsize)  # fontsize of the x and y labels
plt.rc('xtick', labelsize=fontsize)  # fontsize of the x tick labels
plt.rc('ytick', labelsize=fontsize)  # fontsize of the y tick labels
plt.rc('legend', fontsize=fontsize)  # fontsize of the legend

f, axes = plt.subplots(1, sharey=False, sharex=True)
# n_x = np.shape(axes)[0]
# n_y = np.shape(axes)[1]

axes.set_position([0.01, 0.125, 0.8, 0.6 ])
# axes[1].set_position([0.01, 0.125-0.4, 0.6, 0.4 ])


# axes[0].set_position([0.0, 0.1, 0.8, 0.6 ])
# axes[1].set_position([0.45, 0.41, 0.32, 0.25 ])

axes.xaxis.set_tick_params(direction='in',
                                which='both',
                                left=True,
                                right=True)
axes.yaxis.set_tick_params(direction='in',
                                which='both',
                                bottom=True,
                                top=True)

colors = ["#3A65E7", "#1BB9BEFF", "#D80707", "#EB9494"]
colors1 = ["#E74C3A", "#54A435FF", "#328798", "#1C35F6"]
# colors = ['#1f77b4', '#ff7f0e', '#2ca02c']
# colors = ['#4C78A8', '#F58518', '#54A24B']
# colors = ['#4CC9F0', '#F72585', '#FFD60A']

axes.plot(t, rhot_l[2][:, 0, 0] - rhot_l[2][:, 1, 1], label=r'$L = 2$', linewidth=1.0, color=colors[0])
axes.plot(t, rhot_l[4][:, 0, 0] - rhot_l[4][:, 1, 1], label=r'$L = 4$', linewidth=1.0, color=colors[1])
axes.plot(t, rhot_l[6][:, 0, 0] - rhot_l[6][:, 1, 1], label=r'$L = 6$', linewidth=1.0, color=colors[2])
axes.plot(t, rhot_l[8][:, 0, 0] - rhot_l[8][:, 1, 1], label=r'$L = 8$', linewidth=1.0, color=colors[3], ls='--')


axes.set_xlim(-1, 51)
# axes.set_ylim(-0.04, 0.56)

axes.legend(frameon=False, loc='lower right',handlelength = 0.9, ncols=1, columnspacing=0.8, bbox_to_anchor=(0.95, 0.5))


axes.set_xlabel(r'$t$ in $\epsilon_{\rm S}^{-1}$')
axes.set_ylabel(r'$\bar\sigma_z(t)$')



plt.savefig(root / 'fig_s1_fixed_g.pdf', bbox_inches='tight',
    pad_inches = 0.05)

plt.savefig(root / 'fig_s1_fixed_g.png', dpi=300, bbox_inches='tight', pad_inches=0.05)
