"""Generate Drude coefficients and coarse trajectories for the pole-dependent prefactor."""
import os
import subprocess
import sys
from pathlib import Path

os.environ.setdefault('MPLBACKEND','Agg')
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
project = root.parent
sys.path.insert(0, str(project))
source = (project/'decompose_drude.py').read_text()
setting = '[1],  # npsd'
if source.count(setting) != 1:
    raise RuntimeError('Check the npsd setting in decompose_drude.py before running.')
for k in (2,3,4):
    directory = root/f'K{k}'
    directory.mkdir(exist_ok=True)
    os.chdir(directory)
    plt.close('all')
    exec(compile(source.replace(setting, f'[{k-1}],  # npsd'), str(project/'decompose_drude.py'), 'exec'), {})
    subprocess.run(['julia',str(project/'main.jl'),str(directory),'6','0.0025','100','full.dat'],check=True)
subprocess.run([sys.executable,str(root/'compare.py')],check=True)
