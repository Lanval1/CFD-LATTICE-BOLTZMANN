# Lattice-Boltzmann CFD solver

A compact D2Q9 lattice-Boltzmann solver in Python and NumPy. It solves three flows:

- **A stenosed channel.** This is a 2-D, Newtonian analogue of the cardiovascular CFD–FSI work in my [MEng thesis](https://github.com/YOUR-USERNAME/meng-thesis-cfd-fsi).
- **A NACA 0012 aerofoil** at a chosen angle of attack.
- **A circular cylinder**, used to validate the solver against the known vortex-shedding frequency.

The same solver runs live in the browser on my personal website.

| Stenosis (Re ≈ 370) | Cylinder wake (Re ≈ 144) |
|---|---|
| ![stenosis](figures/stenosis.png) | ![cylinder](figures/cylinder.png) |

## Method

The lattice-Boltzmann method evolves particle distribution functions $f_i(\mathbf{x}, t)$ along nine discrete velocities $\mathbf{e}_i$. It uses a single-relaxation-time (BGK) collision:

$$
f_i(\mathbf{x} + \mathbf{e}_i \Delta t,\, t + \Delta t) = f_i(\mathbf{x}, t) - \frac{1}{\tau}\Big[f_i(\mathbf{x}, t) - f_i^{\mathrm{eq}}(\rho, \mathbf{u})\Big]
$$

$$
f_i^{\mathrm{eq}} = w_i\,\rho\left[1 + 3\,\mathbf{e}_i\!\cdot\!\mathbf{u} + \tfrac{9}{2}(\mathbf{e}_i\!\cdot\!\mathbf{u})^2 - \tfrac{3}{2}\,\mathbf{u}^2\right]
$$

The kinematic viscosity follows from the relaxation time, $\nu = c_s^2(\tau - \tfrac12)$ with $c_s^2 = \tfrac13$. In the Chapman–Enskog limit this recovers the weakly compressible Navier–Stokes equations.

| Component | Choice |
|---|---|
| Lattice | D2Q9, weights 4/9, 1/9, 1/36 |
| Collision | BGK, $\omega = 1/\tau = 1/(3\nu + 0.5)$ |
| Walls | Half-way bounce-back on a solid mask |
| Inlet | Equilibrium at $u_0$ |
| Outlet | Zero-gradient copy |
| Geometry | Stenosis is a Gaussian narrowing; aerofoil uses the NACA 4-digit thickness formula rotated to the angle of attack |

The Mach number stays below about 0.25 ($u_0 \le 0.09$ in lattice units, $c_s \approx 0.577$), so compressibility error stays small. For the stenosis case, use $u_0 = 0.05$: the jet through the throat accelerates to about 2.6 $u_0$.

## Validation: Strouhal number

`validate_strouhal.py` sets up flow past a cylinder at Re = 100 with 10 % blockage. It records the cross-stream velocity in the wake and takes the dominant shedding frequency from an FFT.

| Quantity | This solver | Reference |
|---|---|---|
| Strouhal number $St = fD/U$ | 0.187 | 0.164, unconfined cylinder (Williamson, 1996) |

The 14 % difference has two expected causes:

- **Confinement.** The lateral boundaries are periodic, so the cylinder sits in an array spaced one domain height apart, which acts like blockage. Blockage raises $St$ above the unconfined value.
- **Resolution.** The run uses only 16 cells across the diameter. A finer grid and a larger domain move the result towards the reference.

## Run it

```bash
git clone https://github.com/YOUR-USERNAME/cfd-lattice-boltzmann.git
cd cfd-lattice-boltzmann
pip install -r requirements.txt
cd src
python lbm.py --case stenosis --u0 0.05 --steps 6000 --out ../figures
python lbm.py --case naca0012 --aoa 8 --steps 5000 --out ../figures
python lbm.py --case cylinder --steps 5000 --out ../figures
python validate_strouhal.py          # about 4 minutes on a laptop CPU
```

## Limits and next steps

- This is 2-D and Newtonian. The thesis model is 3-D, uses a shear-thinning blood model and couples the flow to deforming tissue. A natural next step is to add a power-law or Carreau viscosity, with $\tau$ varying per cell.
- Moving walls (for example the immersed-boundary method) would bring the fluid–structure coupling into this solver.

## References

- Krüger, T. et al. (2017). *The Lattice Boltzmann Method: Principles and Practice*. Springer.
- Williamson, C. H. K. (1996). Vortex dynamics in the cylinder wake. *Annual Review of Fluid Mechanics*, 28, 477–539.

## Licence

MIT. See [LICENSE](LICENSE).
