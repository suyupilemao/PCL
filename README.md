# Phase-coupled Caldeira–Leggett model

Numerical companion to *The Phase-Coupled Caldeira-Leggett Model: Non-Markovian Open Quantum Dynamics beyond Linear Dissipation*.

The Julia solver propagates a two-level system coupled to a Drude bath through phase factors. The repository includes the reduced density matrices for the phase-coupled model (PCL) and two linear Caldeira–Leggett (CL) references. You can inspect the data and redraw all four figures without running a dynamics solver.

| [Figure 2 · Population difference and Bloch vector length](figures/fig2/fig2.pdf) | [Figure 3 · von Neumann entropy in bits](figures/fig3/fig3.pdf) |
| --- | --- |
| ![PCL and two CL reference curves at coupling 0.8](figures/fig2/fig2.png) | ![Entropy traces for four coupling strengths](figures/fig3/fig3.png) |

## Check the data

Run commands from the repository root. The data check needs only NumPy. The remaining Python dependencies support plotting, bath decomposition and CL input generation.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python verify.py
```

The check covers 46 trajectories, including the coarse time grids. It tests the time grid, finite entries, initial state, unit trace, Hermiticity and nonnegative eigenvalues within numerical tolerance. The archived data give a maximum trace drift of 1.64e-14 and a maximum Hermiticity error of 3.44e-15.

## Redraw the figures

The plotting scripts use Matplotlib with LaTeX. Install a TeX distribution with `latex`, `dvipng`, AMS packages, `bm`, `newtxtext` and `newtxmath`. These commands overwrite the PDF and PNG files next to each script. The original figures are also available through the links above and below.

```bash
python figures/fig2/plot_fig2.py
python figures/fig3/plot_fig3.py
sm=convergence/Drude-K-test/fixed-F2-Omega10/SM
python "$sm/plot_sm.py"
python "$sm/L-comparison/plot_L.py"
```

## Recompute the PCL trajectories

Julia requires only the standard library. The commands below keep the archived data intact and compare the nine new trajectories against them. Omitting the output directories replaces the PCL data in the figure folders.

```bash
julia figures/fig2/run_pcl.jl runs/fig2
julia figures/fig3/run_pcl.jl runs/fig3
python verify.py --runs runs
```

| Dataset | Phase coupling λ | Bath poles K | Cutoff L per pole | Time step | Final time |
| --- | --- | --- | --- | --- | --- |
| [Figure 2](figures/fig2/) | 0.8 | 2 | 6 | 0.00125 | 50 |
| [Figure 3](figures/fig3/) | 0.1, 0.5, 1.0, 1.5 | 2 | 8 | 0.00125 and 0.0025 | 50 |
| [Pole comparison](convergence/Drude-K-test/fixed-F2-Omega10/SM/fig_sm_K.pdf) | 0.8 | 2, 3, 4 | 6 | 0.00125 | 50 |
| [Cutoff comparison](convergence/Drude-K-test/fixed-F2-Omega10/SM/L-comparison/fig_s1_fixed_g.pdf) | 0.8 | 2 | 2, 4, 6, 8 | 0.00125 and 0.0025 | 50 |

[The solver](src/pcl_fixed_g.jl) uses fourth-order Runge–Kutta integration. Each occupation index runs independently from 0 through L. Figure 3 and the cutoff comparison use the finer grid for plotting. For example, to rerun the K = 3 pole comparison, supply the coefficient directory, L, time step, final time and output filename.

```bash
mkdir -p runs
julia src/pcl_fixed_g.jl convergence/Drude-K-test/K3 6 0.00125 50 runs/K3.dat
```

## Model and data conventions

The initial state is $|0\rangle\langle0|$. We use $\hbar=1$, $H_{\mathrm S}=\epsilon_{\mathrm S}\sigma_z$, $S=\alpha\sigma_+$ and $J(\omega)=\xi\omega/(\omega^2+\gamma^2)$, with $\epsilon_{\mathrm S}=\alpha=\gamma=\xi=1$ and $k_{\mathrm B}T=2$.

For the main and supplementary figures, the phase average is $g=\exp[-\lambda^2\langle F^2\rangle/2]$. The variance is fixed at 2.0724695473205292 using a frequency cutoff of 10. Thus $g$ stays fixed when varying K at a given λ and changes when varying λ.

Each trajectory is a whitespace-delimited table without a header. The first column is time in inverse system-energy units. The remaining columns store the real and imaginary parts of each matrix element in row order. Figure 2 divides time by $\pi/\sqrt{2}$ for display.

```python
import numpy as np

a = np.loadtxt("figures/fig2/pcl.dat")
t = a[:, 0]
rho = (a[:, 1::2] + 1j * a[:, 2::2]).reshape(-1, 2, 2)
sigma_z = (rho[:, 0, 0] - rho[:, 1, 1]).real
```

The three coefficient files are separate from the trajectories. `expn.dat` contains decay rates, while `etal.dat` and `etar.dat` hold the left and right coefficients, one complex number per pole.

## Linear reference models

The CL trajectories use a time step of 0.01 through time 100. Figure 2 uses `cl_linearized.dat` and `cl_sigma_x.dat`. Figure 3 uses `cl-lambda*.dat` and `clx-lambda*.dat`, respectively.

| Reference | System Hamiltonian | Coupling operator in the driver | External MOSCAL executable |
| --- | --- | --- | --- |
| [Linearized CL](cl/linearized/) | $\sigma_z+\sigma_x$ | $-\lambda\sigma_y$ | `bose_2.out` |
| [Transverse CL](cl/sigma_x/) | $\sigma_z$ | $\lambda\sigma_x$ | `bose_m1.out` |

Generate the ten JSON inputs without either executable.

```bash
(cd cl/linearized && python run.py --inputs-only)
(cd cl/sigma_x && python run.py --inputs-only)
```

To rerun CL dynamics, supply the matching MOSCAL executable in each driver directory and omit `--inputs-only`. These platform-specific executables are external dependencies. The drivers write `prop-rho-eq.dat-*` in their working directories and leave the archived figure data untouched.

## Convergence diagnostics

[Drude-K-test](convergence/Drude-K-test/) also contains a separate calculation in which the phase average uses the real part of the sum of the fitted coefficients. In this calculation changing K changes both the bath fit and the phase average. Use [fixed-F2-Omega10](convergence/Drude-K-test/fixed-F2-Omega10/) to isolate the effect of changing the fit at fixed variance.

```bash
d=convergence/Drude-K-test
python "$d/compare.py"
python "$d/stepcheck.py"
python "$d/fixed-F2-Omega10/compare.py"
```

The first two scripts compare the bath fits and the coarse and fine time grids through time 100. The last compares both phase-average prescriptions through time 5. The optional `reproduce.py` regenerates the K-dependent coefficients and coarse runs. The nested `fixed-F2-Omega10/run.py` regenerates the short fixed-variance runs. Both write into their corresponding data directories.

Tested with Julia 1.12.5, Python 3.9.24, NumPy 1.26.4 and Matplotlib 3.9.2. All nine main-figure PCL trajectories and all four plotted PNGs matched the archived files byte for byte in this environment. The CL input generation was tested separately using the stored CL trajectories for plotting.
