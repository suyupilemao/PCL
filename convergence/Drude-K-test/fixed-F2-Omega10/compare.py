from pathlib import Path
import numpy as np
from itertools import combinations
root=Path(__file__).resolve().parent
project=root.parent
def read(path,rows=None):
    a=np.loadtxt(path,max_rows=rows)
    return a[:,1]-a[:,7]
fixed={}; original={}
for k in (2,3,4):
    fixed[k]=read(root/f'K{k}-0.00125.dat')
    original[k]=read(project/f'K{k}/full-fine.dat',4001)
    print(k,max(abs(fixed[k][::2]-read(root/f'K{k}-0.0025.dat'))))
for i,j in combinations(fixed,2):
    print(i,j,max(abs(original[i]-original[j])),max(abs(fixed[i]-fixed[j])))
