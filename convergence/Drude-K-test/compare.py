from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from itertools import combinations
root=Path(__file__).resolve().parent
fig,ax=plt.subplots(1,3,figsize=(12,3.4),layout='constrained')
w=np.linspace(-10,10,10000)
exact=w/(1+w*w)/(-np.expm1(-w/2))
ax[0].plot(w,exact,color='k',lw=2,label='Drude')
pop={}
for k in (2,3,4):
    d=root/f'K{k}'
    eta=np.loadtxt(d/'etal.dat',dtype=complex)
    gamma=np.loadtxt(d/'expn.dat',dtype=complex)
    fit=(eta[:,None]/(gamma[:,None]-1j*w)).sum(axis=0).real
    err=abs(fit-exact)
    ax[0].plot(w,fit,'--',label=f'K={k}')
    ax[1].semilogy(w,np.maximum(err,1e-16),label=f'K={k}')
    a=np.loadtxt(d/'full.dat')
    t=a[:,0]
    assert t[-1]==100 and np.isfinite(a).all()
    z=pop[k]=a[:,1]-a[:,7]
    ax[2].plot(t,z,label=f'K={k}')
    print(k,'z(100)',z[-1],'max trace drift',abs(a[:,1]+a[:,7]-1).max())
for i,j in combinations(pop,2):
    diff=abs(pop[i]-pop[j]); idx=diff.argmax()
    print(i,j,'max |delta z|',diff[idx],'at',t[idx])
ax[0].set(xlabel='Frequency',ylabel='Bath spectrum')
ax[1].set(xlabel='Frequency',ylabel='Absolute spectral error')
ax[2].set(xlabel='Time',ylabel=r'$\langle\sigma_z\rangle$',xlim=(0,25))
for a in ax:a.legend(frameon=False)
fig.savefig(root/'Drude-K-comparison.pdf')
