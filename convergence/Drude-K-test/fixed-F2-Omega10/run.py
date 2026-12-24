"""Repeat the short fixed-variance runs with the same solver as Figures 2 and 3."""
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent
solver = root.parents[2] / "src" / "pcl_fixed_g.jl"
julia = sys.argv[1] if len(sys.argv) > 1 else "julia"
for k in (2, 3, 4):
    for dt in ("0.0025", "0.00125"):
        subprocess.run([julia, solver, root.parent / f"K{k}", "6", dt, "5",
                        root / f"K{k}-{dt}.dat"], check=True)
