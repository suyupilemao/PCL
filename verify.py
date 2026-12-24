"""Check the stored two-level trajectories. Optionally compare fresh Julia runs."""
from pathlib import Path
import argparse
import numpy as np

root = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--runs", type=Path, help="directory containing fig2/ and fig3/ reruns")
args = parser.parse_args()
tol = 1e-9
count = 0
compared = 0
max_trace = max_herm = max_delta = 0.
min_eig = np.inf
files = [root / "figures/fig2" / name for name in
         ("pcl.dat", "cl_linearized.dat", "cl_sigma_x.dat")]
for lam in ("0.1", "0.5", "1.0", "1.5"):
    for name in (f"cl-lambda{lam}.dat", f"clx-lambda{lam}.dat",
                 f"pcl-lambda{lam}-dt0.00125.dat", f"pcl-lambda{lam}-dt0.0025.dat"):
        files.append(root / "figures/fig3" / name)
drude = root / "convergence/Drude-K-test"
for k in (2, 3, 4):
    for name in ("population.dat", "full.dat", "full-fine.dat"):
        files.append(drude / f"K{k}" / name)
files.append(drude / "K4/half-step.dat")
files.extend(sorted((drude / "fixed-F2-Omega10").rglob("*.dat")))
for path in files:
    data = np.loadtxt(path)
    if data.ndim != 2 or data.shape[1] != 9 or not np.isfinite(data).all():
        raise ValueError(f"Expected 9 finite columns in {path}")
    t = data[:, 0]
    if t[0] != 0 or len(t) < 2 or t[1] <= 0 or not np.allclose(np.diff(t), t[1], rtol=0, atol=1e-11):
        raise ValueError(f"Invalid time grid in {path}")
    if root / "figures" in path.parents:
        dt, tf = (0.01, 100) if path.name.startswith("cl") else (
            0.0025 if "dt0.0025" in path.name else 0.00125, 50)
        if abs(t[1]-dt) > 1e-12 or abs(t[-1]-tf) > 1e-10:
            raise ValueError(f"Unexpected time range in {path}")
    rho = (data[:, 1::2] + 1j*data[:, 2::2]).reshape(-1, 2, 2)
    np.testing.assert_allclose(rho[0], np.diag([1, 0]), atol=tol, rtol=0)
    trace = abs(rho.trace(axis1=1, axis2=2) - 1).max()
    herm = abs(rho - rho.conj().transpose(0, 2, 1)).max()
    eig = np.linalg.eigvalsh(rho).min()
    if max(trace, herm, -eig) > tol:
        raise ValueError(f"{path}: trace drift {trace}, Hermiticity error {herm}, min eigenvalue {eig}")
    max_trace, max_herm, min_eig = max(max_trace, trace), max(max_herm, herm), min(min_eig, eig)
    count += 1
    if args.runs and path.name.startswith("pcl"):
        fresh = np.loadtxt(args.runs / path.parent.name / path.name)
        np.testing.assert_allclose(fresh, data, rtol=0, atol=1e-10)
        max_delta = max(max_delta, abs(fresh-data).max())
        compared += 1
print(f"{count} trajectories | max trace drift {max_trace:.3g} | "
      f"max Hermiticity error {max_herm:.3g} | min eigenvalue {min_eig:.3g}")
if args.runs:
    print(f"{compared} Julia reruns | max absolute difference {max_delta:.3g}")
