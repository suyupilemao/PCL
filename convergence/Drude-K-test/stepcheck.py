from pathlib import Path
from itertools import combinations
import numpy as np
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
fig,(ax,bx)=plt.subplots(1,2,figsize=(9,3.2),layout='constrained')
fine={};coarse={}
for k in (2,3,4):
    a=np.loadtxt(root/f'K{k}/full.dat'); b=np.loadtxt(root/f'K{k}/full-fine.dat')
    assert len(b)==80001 and b[-1,0]==100 and np.array_equal(a[:,0],b[::2,0]) and np.isfinite(b).all()
    z=fine[k]=b[:,1]-b[:,7];zc=coarse[k]=a[:,1]-a[:,7]; diff=abs(z[::2]-zc)
    print(f'K={k}: max population step error {max(diff):.12g}, t={a[diff.argmax(),0]}')
    ax.plot(b[:,0],z,label=f'K={k}')
    bx.semilogy(a[:,0],np.where(diff>0,diff,np.nan),label=f'K={k}')
for i,j in combinations(fine,2):
    diff=abs(fine[i]-fine[j]); print(i,j,'max coarse',max(abs(coarse[i]-coarse[j])),'max fine',max(diff),'time',b[diff.argmax(),0])
ax.set(xlabel='Time',ylabel=r'$\langle\sigma_z\rangle$',xlim=(0,100))
bx.set(xlabel='Time',ylabel='Absolute change on halving time step')
for axis in (ax,bx):axis.legend(frameon=False)
fig.savefig(root/'time-step-check.pdf')
