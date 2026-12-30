# A TreePM/MFM Cosmological Hydrodynamics Code with GPU Acceleration

## Overview

This document describes a cosmological hydrodynamics code written in C++17, using OpenMP for CPU multithreading and GPU target offloading. It combines a hybrid TreePM gravity solver with a Meshless Finite Mass (MFM) hydrodynamics scheme. The code supports flat $\Lambda$CDM and Einstein-de Sitter cosmologies, hierarchical individual particle timesteps, tabulated radiative cooling, and subgrid models for star formation and feedback. This document outlines the software architecture, numerical methods, configuration, and tests.

## 1. Introduction

The code has been developed as a testbed for evaluating alternative algorithms on heterogeneous hardware. We use a TreePM gravity split using a Barnes–Hut LBVH tree—a flat, cache-coherent tree structure (Lauterbach et al. 2009; Karras 2012)—combined with the MFM hydrodynamics scheme of Hopkins (2015). The code supports GPU execution of the LBVH construction and short-range TreePM gravity kernel via OpenMP, enabling portability across vendor GPU backends, as well as concurrent CPU hydrodynamics and GPU gravity execution.

## 2. Code Architecture

### 2.1 Language and Dependencies

The code is written in C++17 and relies on the following libraries:

- **OpenMP 5.0+**: CPU thread parallelism and GPU offload.
- **FFTW3** (Frigo & Johnson 2005): 3D real-to-complex FFTs for the Particle-Mesh solver and cosmological initial conditions.
- **Eigen 3** (Guennebaud et al. 2010): linear algebra for matrix inversion and vector operations used in gradient estimation and reconstruction.
- **HDF5 / H5Cpp** (The HDF Group): snapshot I/O in a custom HDF5 schema, as well as reading of glass initial condition files and cooling tables.

### 2.2 Memory Layout

Particle data are stored in Structure-of-Arrays (SoA) layout, with each particle species held in a separate container. This layout favors SIMD vectorization of inner loops and GPU memory coalescing. Each species carries additional fields specific to its type.

### 2.3 Parallelism Model

Shared-memory parallelism is obtained via OpenMP, using dynamic scheduling for irregular neighbor-search kernels and static scheduling for regular loops. When compiled with GPU support, the short-range tree gravity traversal offloads via OpenMP target directives. Unified mixed-species particle arrays and the LBVH are kept resident in device memory, executing full GPU LBVH construction and traversal. GPU gravity and CPU hydrodynamics are run in parallel. The code can also be compiled without GPU support.

### 2.4 Control Flow

The main loop has the following structure:

```
while (a < a_end) {
    1. Sync clocks & process Saitoh-Makino / feedback wake-ups
    2. Kick 1 (half-step gravity + Hubble drag + provisional hydro kick + adiabatic expansion cooling)
    3. Drift (full-step comoving position update)
    4. Advance clock & update cosmology (a, H)
    5. Update softening & rebuild LBVH tree(s)
    6. Compute long-range PM gravity
    7. Compute gas density, smoothing lengths h, and B matrices (and DM density/h when adaptive DM softening is enabled)
    8. Compute MFM hydro (midpoint primitive prediction, gradients, Riemann fluxes,
    metal diffusion) & short-range TreePM gravity (overlapped on GPU)
    9. Kick 2 (replace provisional hydro kick with pairwise impulses + Hubble drag + half-step gravity + DEF/entropy arbitration + metal diffusion)
    10. Apply radiative cooling
    11. Evaluate stellar feedback / metal enrichment & stochastic star formation
    12. Assign new particle timesteps
    13. Output snapshots / diagnostics
}
```

This corresponds to the Kick-Drift-Kick (KDK) operator-split scheme described in Section 11.

## 3. Cosmological Framework

### 3.1 Supported Cosmologies

The code supports two background cosmologies (as well as a non-expanding static box):

**Einstein-de Sitter (EdS):** $\Omega_m = 1$, $\Omega_\Lambda = 0$. The scale factor evolves as

$$a(t) = t^{2/3}, \qquad H(t) = \frac{2}{3t}$$

in internal code time units.

**Flat $\Lambda$CDM:** Default parameters $\Omega_m = 0.3$, $\Omega_\Lambda = 0.7$, $\Omega_b = 0.045$, $h_{100} = 0.7$. The exact solution for the scale factor in a flat universe with matter and cosmological constant is

$$a(t) = \left(\frac{\Omega_m}{\Omega_\Lambda}\right)^{1/3} \sinh^{2/3}\!\left(\frac{3}{2} H_0 \sqrt{\Omega_\Lambda}\; t\right),$$

which the code evaluates analytically for the time-to-scale-factor mapping. The Hubble parameter as a function of scale factor is

$$H(a) = H_0 \sqrt{\Omega_m a^{-3} + \Omega_\Lambda},$$

evaluated every timestep for Hubble-drag and cosmological expansion-cooling terms.

### 3.2 Comoving Coordinates

All positions are stored in comoving coordinates $\mathbf{x} = \mathbf{r}/a$, and velocities are stored as comoving velocities $\mathbf{v} = \dot{\mathbf{x}}$. During each drift step, positions are updated in comoving space. Across any half-step kick spanning $[t_0, t_1]$, the Hubble drag term

$$\left.\dot{\mathbf{v}}\right\vert{}_{\mathrm{drag}} = -2H(a)\,\mathbf{v}$$

is integrated analytically by scaling comoving velocities by $[a(t_0) / a(t_1)]^2$, using the exact background solution $a(t)$ from Section 3.1.

### 3.3 Internal Unit System and Physical Conversions

Internally, the simulation evolves in normalized code units anchored to a unit cube of side length $L^\mathrm{code} = 1$, mass $M^\mathrm{code} = 1$ (fixing the mean comoving matter density to $\bar{\rho}_m^\mathrm{code} = 1$), and code Hubble constant $H_0^\mathrm{code} = \frac{2}{3}\Omega_m^{-1/2}$. Under this normalization, the gravitational constant in code units is fixed to $G = 1/(6\pi)$.

To interface with physical quantities (such as the initial power spectrum, radiative cooling tables, temperature floor, and snapshot metadata), the user specifies the physical cube side length at $a=1$ via the configuration parameter $L_\mathrm{box}$. This defines the physical equivalence of $1.0$ code unit:

| Quantity | Physical equivalence of $1.0$ code unit                                                                         |
| -------- | --------------------------------------------------------------------------------------------------------------- |
| Length   | $U_L = L_\mathrm{box}$ (comoving Mpc, i.e., physical Mpc at $a=1$)                                              |
| Time     | $U_t = H_0^\mathrm{code} / H_0^\mathrm{phys}$ (Gyr)                                                             |
| Mass     | $U_M = \rho_{\mathrm{crit},0}\,\Omega_m\,L_\mathrm{box}^3$ ($M_\odot$)                                          |
| Velocity | $U_v = U_L / U_t = 150\, h_{100}\sqrt{\Omega_m}\,(L_\mathrm{box}/\mathrm{Mpc})\;\mathrm{km\,s^{-1}}$ (comoving) |

where $\rho_{\mathrm{crit},0} = 3 H_0^2 / (8\pi G) \approx 2.775 \times 10^{11}\,h_{100}^2\;M_\odot\,\mathrm{Mpc}^{-3}$ is the present-day critical density. Physical temperatures are recovered from the comoving code specific internal energy $u_\mathrm{code}$ via

$$T = a^2\, u_\mathrm{code}\, U_v^2\, (\gamma - 1)\,\frac{\mu\, m_p}{k_B},$$

where $\mu = 1.22$ is the mean molecular weight for a neutral primordial H/He plasma (76% H, 24% He), $m_p$ is the proton mass, and $k_B$ is the Boltzmann constant.

## 4. Initial Conditions

The code is capable of generating initial conditions for cosmological simulations and some typical tests. This section details how the cosmological initial conditions are generated.

### 4.1 Power Spectrum

Initial density perturbations are drawn from a Gaussian random field with power spectrum

$$P(k) = A_s\, k^{n_s}\, T^2(k),$$

where $T(k)$ is the BBKS transfer function (Bardeen et al. 1986)

$$T(q) = \frac{\ln(1+2.34q)}{2.34q}\left[1 + 3.89q + (16.1q)^2 + (5.46q)^3 + (6.71q)^4\right]^{-1/4},$$

with $q = k / (\Gamma\, h\,\mathrm{Mpc}^{-1})$ and shape parameter $\Gamma = \Omega_m h_{100}$. The amplitude $A_s$ is determined by normalizing to $\sigma_8$:

$$\sigma_8^2 = \frac{1}{2\pi^2}\int_0^\infty P(k)\, W^2(kR_8)\, k^2\, dk, \qquad R_8 = 8\,h^{-1}\,\mathrm{Mpc},$$

where $W(x) = 3(\sin x - x\cos x)/x^3$ is the spherical top-hat window function.

### 4.2 First- and Second-Order Growth Factors

The linear growth suppression factor relative to an Einstein–de Sitter universe is evaluated using the Carroll, Press & Turner (1992) fitting formula:

$$g(\Omega_m, \Omega_\Lambda) \approx \frac{5\Omega_m}{2}\left[\Omega_m^{4/7} - \Omega_\Lambda + \left(1+\frac{\Omega_m}{2}\right)\left(1+\frac{\Omega_\Lambda}{70}\right)\right]^{-1}.$$

From the Friedmann equation, the dimensionless Hubble parameter $E^2(a) \equiv H^2(a)/H_0^2 = \Omega_{m,0} a^{-3} + \Omega_{k,0} a^{-2} + \Omega_{\Lambda,0}$ (with $\Omega_{k,0} = 1 - \Omega_{m,0} - \Omega_{\Lambda,0}$), giving the epoch-dependent density parameters $\Omega_m(a) = \Omega_{m,0} a^{-3} / E^2(a)$ and $\Omega_\Lambda(a) = \Omega_{\Lambda,0} / E^2(a)$. Evaluating $g$ at $a = a_\mathrm{start}$ and $a = 1$ yields the normalized linear growth factor $D_1(a)$ and, via the Bouchet et al. (1995) fit, the second-order growth factor $D_2(a)$:

$$D_1(a) = a\,\frac{g(\Omega_m(a), \Omega_\Lambda(a))}{g(\Omega_{m,0}, \Omega_{\Lambda,0})}, \qquad D_2(a) = \frac{3}{7}\,D_1^2(a)\,\Omega_m(a)^{-1/143}.$$

The corresponding first and second-order logarithmic growth rates $f_n \equiv d\ln D_n / d\ln a$ are approximated as (Peebles 1980; Bouchet et al. 1995)

$$f_1(a) \approx \Omega_m(a)^{0.55}, \qquad f_2(a) \approx 2\,\Omega_m(a)^{6/11}.$$

### 4.3 Second-Order Lagrangian Perturbation Theory (2LPT)

Particle positions and velocities are initialized using Second-Order Lagrangian Perturbation Theory (2LPT; Bouchet et al. 1995; Crocce, Pueblas & Scoccimarro 2006). Given an unperturbed Lagrangian coordinate $\mathbf{q}$, the comoving position and peculiar velocity at scale factor $a$ are

$$\mathbf{x}(\mathbf{q}, a) = \mathbf{q} + D_1(a)\,\mathbf{\psi}^{(1)}(\mathbf{q}) + D_2(a)\,\mathbf{\psi}^{(2)}(\mathbf{q}),$$

$$\mathbf{v}(\mathbf{q}, a) = H(a)\,\left[f_1(a)\,D_1(a)\,\mathbf{\psi}^{(1)}(\mathbf{q}) + f_2(a)\,D_2(a)\,\mathbf{\psi}^{(2)}(\mathbf{q})\right],$$

where the first and second-order spatial displacement fields derive from scalar potentials via $\mathbf{\psi}^{(1)} = -\nabla_{\mathbf{q}}\phi^{(1)}$ and $\mathbf{\psi}^{(2)} = -\nabla_{\mathbf{q}}\phi^{(2)}$.

The first-order potential satisfies $\nabla_{\mathbf{q}}^2 \phi^{(1)}(\mathbf{q}) = \delta_{1,0}(\mathbf{q})$ ($\tilde{\phi}^{(1)}(\mathbf{k}) = -\tilde{\delta}_{1,0}(\mathbf{k})/k^2$), where $\delta_{1,0}$ is the linear density contrast linearly extrapolated to $z = 0$. The second-order potential satisfies the Poisson equation $\nabla_{\mathbf{q}}^2 \phi^{(2)}(\mathbf{q}) = s_2(\mathbf{q})$, sourced by the quadratic Hessian invariant of $\phi^{(1)}$:

$$s_2(\mathbf{q}) = \left(\phi^{(1)}_{,xx}\phi^{(1)}_{,yy} + \phi^{(1)}_{,xx}\phi^{(1)}_{,zz} + \phi^{(1)}_{,yy}\phi^{(1)}_{,zz}\right) - \left([\phi^{(1)}_{,xy}]^2 + [\phi^{(1)}_{,xz}]^2 + [\phi^{(1)}_{,yz}]^2\right),$$

where $\phi^{(1)}_{,\alpha\beta} \equiv \partial^2 \phi^{(1)} / \partial q_\alpha \partial q_\beta$.

**Spectral pipeline.** First, a Gaussian white-noise field is generated in real space on the $M^3$ mesh, transformed to Fourier space via an FFT, normalized by $1/M^3$, and scaled by $\sqrt{P(k)}$ to form $\tilde{\delta}_{1,0}(\mathbf{k})$, and divided by $-k²$ (with the $\mathbf{k}=0$ mode zeroed) to obtain $\tilde{\phi}^{(1)}(\mathbf{k})$. Modes on the Nyquist planes (the highest-frequency grid boundaries) are zeroed so that spatial derivatives preserve conjugate symmetry, $\tilde{f}(-\mathbf{k}) = \tilde{f}^*(\mathbf{k})$, ensuring real inverse transforms.

Next, the six symmetric Hessian components $-k_\alpha k_\beta \tilde{\phi}^{(1)}(\mathbf{k})$ are transformed to real space to form $s_2(\mathbf{q})$. Because multiplying two fields creates sum frequencies above the grid limit that would otherwise wrap around onto lower frequencies (*quadratic aliasing*), the Hessian modes are embedded into a temporary, zero-padded mesh $3/2$ times larger per axis (*Orszag $3/2$ de-aliasing*). After accumulating $s_2(\mathbf{q})$ on this finer grid and transforming back, only the original $M^3$ frequency band is retained—discarding the outer padding band—to solve $\tilde{\phi}^{(2)}(\mathbf{k}) = -\tilde{s}_2(\mathbf{k})/k^2$.

Finally, the first and second-order potentials are combined into total displacement and velocity potentials,

$$\tilde{\phi}_\mathrm{disp}(\mathbf{k}) = \frac{D_1 \tilde{\phi}^{(1)}(\mathbf{k}) + D_2 \tilde{\phi}^{(2)}(\mathbf{k})}{W_\mathrm{CIC}(\mathbf{k})}, \qquad \tilde{\phi}_\mathrm{vel}(\mathbf{k}) = \frac{f_1 D_1 \tilde{\phi}^{(1)}(\mathbf{k}) + f_2 D_2 \tilde{\phi}^{(2)}(\mathbf{k})}{W_\mathrm{CIC}(\mathbf{k})},$$

applying the CIC interpolation deconvolution ($W_\mathrm{CIC} = \mathrm{sinc}^2$ per axis) after $s_2(\mathbf{q})$ is formed. Finally, multiplying by $-i\mathbf{k}$ and inverse-transforming yields the six real-space displacement and velocity-displacement grids, which are trilinearly interpolated (CIC) to the unperturbed particle coordinates.

## 5. Gravity Solver

### 5.1 TreePM Force Split

The total gravitational force on particle $i$ is split into a long-range PM component and a short-range PP component:

$$\mathbf{F}_i = \mathbf{F}_i^\mathrm{PM,long} + \mathbf{F}_i^\mathrm{Tree,short}.$$

The split is defined by a scale radius $r_s = N_\mathrm{smooth}\,\Delta x$, where $\Delta x = 1/N_\mathrm{grid}$ is the PM cell size in code units and $N_\mathrm{smooth} = 1.25$ by default. The short-range tree solver corrects for the under-resolved near-field that the PM mesh misses, acting within a cutoff radius $r_\mathrm{cut} = 4.5\,r_s$.

### 5.2 Particle-Mesh Solver

**Mass assignment.** Cloud-In-Cell (CIC) interpolation assigns each particle's mass to the nearest $2^3 = 8$ cell-centered grid nodes, producing a density field $\rho(\mathbf{x})$ on the PM grid.

**Poisson equation.** The long-range gravitational potential is solved in Fourier space via

$$\hat{\phi}(\mathbf{k}) = -\frac{4\pi G\,\hat{\rho}(\mathbf{k})}{k^2}\,\frac{\exp(-k^2 r_s^2)}{W_{\mathrm{CIC}}^2(\mathbf{k})},$$

where the standard $-4\pi G / k^2$ Poisson Green's function is modified by two factors:

* **Long-range Gaussian split:** $\exp(-k^2 r_s^2)$ damps modes below the split scale $r_s$, handing off short-range interactions to the PP solver.
* **CIC deconvolution:** dividing by $W_{\mathrm{CIC}}^2(\mathbf{k})$—where $W_{\mathrm{CIC}}(\mathbf{k}) = \prod_{\alpha \in \{x,y,z\}} \mathrm{sinc}^2(k_\alpha \Delta x / 2)$—compensates for the smoothing introduced by both the CIC mass assignment and the subsequent CIC force interpolation.

The $\mathbf{k} = \mathbf{0}$ mode is set to zero (periodic boundaries, zero mean field).

**Force from potential.** The comoving acceleration is obtained by differentiating the potential in real space using a 4-point central-difference stencil with $O(\Delta x^4)$ accuracy, scaled by $a^{-3}$:

$$\mathbf{g}(\mathbf{x}_i) = -\frac{1}{a^3\,\Delta x}\left[\frac{2}{3}\left(\phi_{+1}-\phi_{-1}\right) - \frac{1}{12}\left(\phi_{+2}-\phi_{-2}\right)\right]\hat{\mathbf{e}},$$

applied independently along each axis. The acceleration is then interpolated back to particle positions using the cached CIC weights.

**Sub-stepped PM cadence.** Because the Gaussian-smoothed long-range field varies on much longer timescales than the short-range PP forces, the PM solver is not evaluated on every micro-step when individual particle timesteps are enabled. Instead, the PM grid is updated only on integer timestamps aligned with $\Delta t_{\mathrm{PM}} = \mathrm{TIMEBASE} / 2^{\texttt{pm\_max\_bin\_depth}}$, refreshing the cached long-range acceleration $\mathbf{a}_{\mathrm{PM}}$ for all particles. On intermediate micro-steps, the PM calculation is skipped and active particles are seeded with their cached $\mathbf{a}_{\mathrm{PM}}$.

### 5.3 Short-Range Tree Force

The short-range tree force provides the near-field gravity missing from the PM mesh. For each leaf-level particle pair $(i, j)$ with $r_{ij} < r_\mathrm{cut}$, the direct particle–particle (PP) force is

$$\mathbf{F}_{ij}^\mathrm{PP} = -G_\mathrm{com}\, m_i m_j\, \frac{\partial \phi_\mathrm{soft}(r, \varepsilon)}{\partial r}\, f_\mathrm{taper}(r)\,\hat{\mathbf{r}}_{ij},$$

where $G_\mathrm{com} = G / a^3$, $\phi_\mathrm{soft}(r, \varepsilon)$ is the unit-mass softened gravitational potential kernel (equal to $-1/r$ for $r \ge \varepsilon$, Section 5.4), and the complementary error-function force taper is

$$f_\mathrm{taper}(r) = \mathrm{erfc}\!\left(\frac{r}{2r_s}\right) + \frac{r}{\sqrt{\pi}\,r_s}\exp\!\left(-\frac{r^2}{4r_s^2}\right).$$

This splitting is the exact real-space counterpart to the Gaussian-smoothed PM Green's function, ensuring that the long-range and short-range components sum smoothly to the full softened $1/r^2$ force.

When an internal tree node satisfies the Barnes–Hut opening criterion (Section 6.2), its contribution is evaluated as a single monopole of mass $M_\mathrm{node}$ at its center of mass $\mathbf{r}_\mathrm{cm}$:

$$\mathbf{F}_{i,\mathrm{node}} = -G_\mathrm{com}\, m_i M_\mathrm{node}\, \frac{f_\mathrm{taper}(r)}{r^2}\,\hat{\mathbf{r}},$$

where $r = |\mathbf{x}_i - \mathbf{r}_\mathrm{cm}| < r_\mathrm{cut}$. Because the node is guaranteed to lie outside the softening kernel, the unsoftened $1/r^2$ force with the PM taper is exact.

### 5.4 Gravitational Softening

The force is softened to suppress two-body scattering at scales below the mean inter-particle spacing. The base comoving softening length is

$$\varepsilon_\mathrm{base} = f_\varepsilon\,\bar{d},$$

where $\bar{d} = 1 / N_\mathrm{part,1D}$ is the mean inter-particle spacing in code units and $f_\varepsilon = 0.033$. For scale factors $a > a_\mathrm{cap}$ (configurable), the comoving softening is scaled as $\varepsilon(a) = \varepsilon_\mathrm{base}(a_\mathrm{cap}/a)$ so that the physical softening remains constant, following the convention of Springel (2005).

The softened gravitational potential uses the $1h$-support cubic-spline kernel derivative (Price & Monaghan 2007):

$$\frac{\partial \phi(r, \varepsilon)}{\partial r} = \frac{1}{\varepsilon^2} \begin{cases} \frac{32}{3}q - \frac{192}{5}q^3 + 32q^4, & 0 \le q < \frac{1}{2}, \\ -\frac{1}{15q^2} + \frac{64}{3}q - 48q^2 + \frac{192}{5}q^3 - \frac{32}{3}q^4, & \frac{1}{2} \le q < 1, \\ \frac{1}{q^2}, & q \ge 1, \end{cases}$$

where $q = r/\varepsilon$.

#### Adaptive softening

Adaptive gravitational softening can be enabled independently for gas and dark matter, while star particles always use the fixed base softening $\varepsilon(a)$. For dark matter, a species-specific LBVH search solves the same cubic-spline neighbor equation as gas (Section 7.1) via Newton-Raphson iteration with bisection fallback to obtain $h_i$ and $\rho_i$. For any adaptive species, each particle's softening length is set to

$$\varepsilon_i = \mathrm{clamp}(h_i,\; \varepsilon_{\min},\; \varepsilon_{\max}),$$

where $\varepsilon_{\min} = \varepsilon(a)$ and $\varepsilon_{\max} = r_\mathrm{cut}$ when the PM solver is active (unbounded otherwise). Whenever at least one particle in an interacting pair uses adaptive softening, the softened potential derivative is symmetrized as $\frac{1}{2}[\phi'(r, \varepsilon_i) + \phi'(r, \varepsilon_j)]$.

To conserve energy when softening lengths vary in space and time, we include the Price & Monaghan (2007) $\nabla h$ correction term for particles with $\varepsilon_{\min} < h_i < \varepsilon_{\max}$. In a first pass, each adaptive particle accumulates

$$\xi_i = \frac{m_i h_i}{3\rho_i\Omega_i}\sum_j m_j \frac{\partial\phi(r_{ij}, h_i)}{\partial h_i}\,\mathrm{erfc}\!\left(\frac{r_{ij}}{2r_s}\right)$$

over all neighboring particles (of any species) within $h_i$, where

$$\Omega_i = 1 + \frac{h_i}{3\rho_i}\sum_j m_j \frac{\partial W(r_{ij}, h_i)}{\partial h_i}$$

is the standard $\nabla h$ correction factor, and $W(r, h)$ is the normalized $1h$-support 3D cubic-spline smoothing kernel defined in Section 7.1 (the smeared mass-density profile whose Poisson solution yields $\phi_\mathrm{soft}$). In the force pass, the symmetric correction acceleration

$$\mathbf{a}_i^\mathrm{corr} = -\frac{G_\mathrm{com}}{2 m_i} \sum_j \left(m_i \xi_i \frac{\partial W(r_{ij}, \varepsilon_i)}{\partial r} + m_j \xi_j \frac{\partial W(r_{ij}, \varepsilon_j)}{\partial r}\right)\hat{\mathbf{r}}_{ij}$$

is applied to same-species pairs (gas–gas and DM–DM).

## 6. LBVH Tree

### 6.1 Construction Algorithm

Short-range TreePM gravity and hydrodynamic neighbor searches use a Linear Bounding Volume Hierarchy (LBVH) built with the Karras (2012) algorithm. Construction proceeds in five stages:

1. **Morton encoding.** Each particle's 3D periodic position is mapped to a 63-bit Morton (Z-order curve) key by interleaving 21-bit fixed-point representations of the three coordinates:

$$z_i = \mathrm{morton3D}(x_i^{(1)}, x_i^{(2)}, x_i^{(3)}) \in [0, 2^{63}).$$

2. **Sorting.** Particles are sorted by Morton key, bringing spatially proximate particles into contiguous memory order.

3. **Topology construction.** The binary tree topology is constructed in $O(N)$ using the parallel algorithm of Karras (2012): each internal node $k$ determines its range $[i, j]$ of Morton keys via longest-common-prefix queries and assigns left/right child and parent pointers without locks.

4. **Bounding-box aggregation.** Axis-aligned bounding boxes (AABBs) are propagated bottom-up from leaves (padded by $h_i$ for gas trees) to the root.

5. **Center-of-mass aggregation.** Total mass $M$, center-of-mass $\mathbf{r}_\mathrm{cm}$, and maximum softening length $\varepsilon_{\max}$ are accumulated bottom-up alongside the AABBs for Barnes–Hut monopole evaluation and softening safety.

### 6.2 Tree Traversal

During short-range neighbor searches, the tree traversal uses a fixed-size per-thread private stack (size 128) and an exact periodic minimum-distance AABB test. Two traversal modes are supported:

* **Exact range search** (hydrodynamics, DM density/$h$, and adaptive softening $\xi_i$): prunes nodes outside the search radius and visits all intersecting leaves directly.

* **Barnes–Hut tree walk** (short-range TreePM gravity): prunes nodes outside $r_\mathrm{cut}$, and approximates an internal node of maximum AABB side length $s$ as a monopole if both

  $$\frac{s}{d} < \theta \qquad \text{and} \qquad d_\mathrm{box} > \max(\varepsilon_i,\; \varepsilon_{\max,\mathrm{node}}),$$

  where $d$ is the periodic distance to $\mathbf{r}_\mathrm{cm}$, $d_\mathrm{box}$ is the minimum periodic distance to the node's AABB, and $\theta$ is the opening angle. Setting $\theta = 0$ disables monopole approximations and recovers exact PP.

## 7. Hydrodynamics: Meshless Finite Mass

The hydrodynamics solver implements the Meshless Finite Mass (MFM) method of Hopkins (2015). MFM is a Lagrangian scheme that evolves the fluid equations without a fixed mesh, inheriting SPH's Galilean invariance and adaptive resolution while achieving second-order accuracy in smooth flows and accurately capturing shocks via a Riemann solver.

### 7.1 Kernel and Density Estimation

The 3D cubic-spline kernel with $1h$ compact support is

$$W(r, h) = \frac{8}{\pi h^3} \begin{cases} 1 - 6\left(\frac{r}{h}\right)^2 + 6\left(\frac{r}{h}\right)^3, & 0 \leq \frac{r}{h} < \frac{1}{2}, \\ 2\left(1-\frac{r}{h}\right)^3, & \frac{1}{2} \leq \frac{r}{h} < 1, \\ 0, & \frac{r}{h} \geq 1. \end{cases}$$

The smoothing length $h_i$ for particle $i$ is determined by requiring the kernel-weighted neighbor count to match a target $N_\mathrm{ngb} = 32$:

$$N_\mathrm{eff}(h_i) = \frac{4\pi}{3} h_i^3 \sum_j W(r_{ij}, h_i) = N_\mathrm{ngb}.$$

This implicit equation is solved by Newton-Raphson iteration with geometric bisection fallback and a per-thread neighbor cache to minimize tree traversals. The particle density is then $\rho_i = m_i \sum_j W(r_{ij}, h_i)$. After updating $h_i$, the gas LBVH bounding boxes are refreshed.

### 7.2 Gradient Estimation

For each particle $i$, the volume-weighted least-squares gradient matrix is constructed as

$$E_{\alpha\beta}^{(i)} = \sum_{j \neq i} V_j \left(x_j^\alpha - x_i^\alpha\right)\left(x_j^\beta - x_i^\beta\right) W(r_{ij}, h_i),$$

where $V_j = m_j/\rho_j$ is the effective particle volume. The inverse $\mathbf{B}_i = \mathbf{E}_i^{-1}$ is computed directly for each $3\times 3$ matrix, and its condition number is evaluated as $\kappa_i = \frac{1}{3}\|\mathbf{E}_i\|_F\|\mathbf{B}_i\|_F$. If $\mathbf{E}_i$ is singular or $\kappa_i$ exceeds the maximum allowed condition number (default $5.0$), particle $i$ is flagged as ill-conditioned and face reconstructions involving particle $i$ drop to piecewise-constant states (Section 7.4). For well-conditioned particles, the gradient of any primitive scalar $\phi \in \{\rho, P, v_x, v_y, v_z\}$ at particle $i$ is

$$(\nabla\phi)_i = \mathbf{B}_i \sum_{j \neq i} V_j (\phi_j - \phi_i)\, \mathbf{x}_{ij}\, W(r_{ij}, h_i),$$

where $\mathbf{x}_{ij} = \mathbf{x}_j - \mathbf{x}_i$.

### 7.3 Slope Limiting

Gradients are limited using a Barth-Jespersen (1989) slope limiter adapted for particle methods. For density and pressure, the limiter coefficient $\alpha_i \in [0, 1]$ bounds the maximum and minimum extrapolated face differences against the neighborhood extrema scaled by $\beta \in [\beta_{\min}, \beta_{\max}] = [1.0, 2.0]$:

$$\beta = \max\!\left(\beta_{\min},\; \beta_{\max}\,\min\!\left(1, \frac{\kappa_\mathrm{crit}}{\kappa_i}\right)\right),$$

providing stronger limiting in poorly-conditioned regions and less dissipation where $\mathbf{E}_i$ is well-conditioned. Velocity gradients are limited isotropically using the magnitude of the extrapolated velocity difference vector.

At each face, a secondary pairwise limiter is applied to $\rho$ and $P$ to guarantee monotonicity across the interface, while velocity reconstruction uses a Galilean- and rotationally-invariant limiter based on projecting velocities onto the face normal $\hat{\mathbf{n}}$.

### 7.4 Face Reconstruction and Area Vector

The effective face between particles $i$ and $j$ is located at the smoothing-length-weighted midpoint

$$\mathbf{x}_f = \mathbf{x}_i + \frac{h_i}{h_i + h_j}\,\mathbf{x}_{ij}.$$

The effective MFM face area vector (pointing from $i$ to $j$) is

$$\mathbf{A}_{ij} = V_i V_j W(r_{ij}, h_i)\,\mathbf{B}_i\mathbf{x}_{ij} + V_i V_j W(r_{ij}, h_j)\,\mathbf{B}_j\mathbf{x}_{ij}.$$

If $\mathbf{A}_{ij}\cdot\mathbf{x}_{ij} < 0$ or either particle is ill-conditioned, the solver falls back to zeroth-order (piecewise-constant) reconstruction using the $\nabla h$-corrected SPH-like area vector

$$\mathbf{A}_{ij}^\mathrm{SPH} = -\left(\frac{V_i^2}{\Omega_i}\, \frac{\partial W_i}{\partial r} + \frac{V_j^2}{\Omega_j}\, \frac{\partial W_j}{\partial r}\right) \frac{\mathbf{x}_{ij}}{r_{ij}}.$$

Otherwise, left and right states at the face are obtained by linear extrapolation from $i$ and $j$ to $\mathbf{x}_f$ using the limited gradients and pairwise limiter.

### 7.5 Riemann Solver

#### HLLC Solver

The HLLC solver (Toro et al. 1994) is used at each face in the frame moving at velocity $\mathbf{v}_f = \mathbf{v}_i + \frac{h_i}{h_i+h_j}(\mathbf{v}_j - \mathbf{v}_i)$. The solver first computes Roe-averaged Einfeldt (1988) wave speed bounds:

$$S_L = \min(v_{n,L} - c_L,\; v_\mathrm{Roe} - c_\mathrm{Roe}), \qquad S_R = \max(v_{n,R} + c_R,\; v_\mathrm{Roe} + c_\mathrm{Roe}).$$

If $S_L \ge S_R$ or the resulting star-region pressure is non-positive ($P^* \le 0$), the solver falls back to simple Davis bounds $S_L = \min(v_{n,L} - c_L, v_{n,R} - c_R)$ and $S_R = \max(v_{n,L} + c_L, v_{n,R} + c_R)$. In the subsonic regime ($S_L < 0 < S_R$), the contact wave speed and interface pressure are

$$S^* = \frac{P_R - P_L + \rho_L v_{n,L}(S_L - v_{n,L}) - \rho_R v_{n,R}(S_R - v_{n,R})}{\rho_L(S_L - v_{n,L}) - \rho_R(S_R - v_{n,R})},$$

$$P^* = P_L + \rho_L(S_L - v_{n,L})(S^* - v_{n,L}).$$

#### Exact Riemann Solver

An exact Riemann solver following Toro (2009, Chapter 4) is available as a runtime configuration option. It iterates Newton-Raphson on the pressure equation

$$f(P^*) = f_L(P^*, \mathbf{U}_L) + f_R(P^*, \mathbf{U}_R) + (v_{n,R} - v_{n,L}) = 0,$$

handling shock, rarefaction, and vacuum branches separately to a relative tolerance of $10^{-6}$ (maximum 100 iterations). If either solver fails on reconstructed states, the code retries the exact solver using first-order (cell-center) states; if that also fails, a zero-flux fallback is applied and logged.

### 7.6 Conservation Equations

Because MFM has zero mass flux across the moving face, each face interaction yields a momentum flux $\mathbf{F}_{ij}^\mathrm{mom} = P^*\mathbf{A}_{ij}$ and a total energy flux $\dot{E}_{ij} = P^*\,\mathbf{v}^*_\mathrm{lab}\cdot\mathbf{A}_{ij}$, where $\mathbf{v}^*_\mathrm{lab} = \mathbf{v}_f + S^*\hat{\mathbf{n}}$ is the lab-frame contact velocity. The resulting rates of change for particle $i$ are

$$\frac{d(m_i \mathbf{v}_i)}{dt} = -\sum_j P^*_{ij}\,\mathbf{A}_{ij} + m_i \mathbf{a}_i^\mathrm{grav},$$

$$\frac{d(m_i E_i)}{dt} = -\sum_j P^*_{ij}\,\mathbf{v}^*_{\mathrm{lab},ij}\cdot\mathbf{A}_{ij} + m_i \mathbf{a}_i^\mathrm{grav}\cdot\mathbf{v}_i,$$

with the corresponding internal energy work rate $\dot{u}_i = -\frac{1}{m_i}\sum_j P^*_{ij}(\mathbf{v}^*_{\mathrm{lab},ij} - \mathbf{v}_i)\cdot\mathbf{A}_{ij}$. By construction, $\mathbf{A}_{ij} = -\mathbf{A}_{ji}$, guaranteeing exact antisymmetry. In these expressions, face reconstructions and the particle-frame work velocity $\mathbf{v}_i$ use midpoint-predicted states (Section 11.1). Pairwise impulses are integrated over the elapsed shared interval $\Delta t_\mathrm{int} = t_\mathrm{curr} - \max(t_{\mathrm{start},i}, t_{\mathrm{start},j})$ (which reduces to $\min(\Delta t_i, \Delta t_j)$ on aligned block steps while remaining exact across mid-step wake-ups), maintaining exact momentum and energy conservation under individual particle timesteps.

### 7.7 Equation of State

The gas obeys an ideal-gas equation of state:

$$P_i = (\gamma - 1)\,\rho_i\, u_i, \qquad \gamma = 5/3.$$

The sound speed is $c_i = \sqrt{\gamma P_i/\rho_i}$. The entropic function $A_i = P_i / \rho_i^\gamma$ is stored alongside $u_i$ and $E_i$ as an auxiliary thermodynamic variable.

### 7.8 Subgrid Turbulent Metal Diffusion

Because MFM has zero mass flux across particle faces, metals injected into gas particles do not mix unless an explicit subgrid diffusion operator is included. The code implements isotropic turbulent metal diffusion using the trace-free Smagorinsky model of Shen, Wadsley & Stinson (2010) and Hopkins et al. (2018, Appendix F3), discretized on the MFM faces via a direct two-point flux approximation (see Hopkins 2017).

From each well-conditioned particle's velocity gradients, we construct the trace-free (the sum of its diagonal elements is zero) symmetric shear tensor

$$S_{\alpha\beta} = \frac{1}{2}\left(\frac{\partial v_\alpha}{\partial x_\beta} + \frac{\partial v_\beta}{\partial x_\alpha}\right) - \frac{1}{3}\delta_{\alpha\beta}(\nabla\cdot\mathbf{v}),$$

($\delta_{\alpha\beta}$ is the Kronecker delta—a shorthand for the $3 \times 3$ identity matrix) and define the Smagorinsky eddy-diffusion coefficient

$$D_i = C_\mathrm{diff}\, |S_i|\, \tilde{h}_i^2, \qquad |S_i| = \sqrt{2\sum_{\alpha,\beta} S_{\alpha\beta}^2}, \qquad \tilde{h}_i = \left(\frac{m_i}{\rho_i}\right)^{1/3},$$

with default constant $C_\mathrm{diff} = 0.05$ ($D_i = 0$ for ill-conditioned particles). Because $S_{\alpha\beta}$ is trace-free, pure Hubble expansion produces zero artificial diffusion.

Treating metallicity $Z$ as an isotropic passive scalar governed by $\partial(\rho Z)/\partial t = \nabla\cdot(D\rho\nabla Z)$, the MFM face flux is discretized with a direct two-point approximation of the gradient along $\mathbf{x}_{ij}$, $(\nabla Z)_{ij}\cdot\mathbf{A}_{ij} \approx (Z_j - Z_i)(\mathbf{A}_{ij}\cdot\mathbf{x}_{ij})/r_{ij}^2$. Across each active face $(i, j)$, the conservative metal-mass impulse transferred from $j$ to $i$ over the shared interaction interval $\Delta t_\mathrm{int}$ (Section 7.6) is therefore

$$\Delta M_{Z,ij} = D_{ij}\,\bar{\rho}_{ij}\,\frac{\max(0,\; \mathbf{A}_{ij}\cdot\mathbf{x}_{ij})}{r_{ij}^2}\,(Z_j - Z_i)\,\Delta t_\mathrm{int},$$

where $\mathbf{A}_{ij}$ is the effective face area vector (Section 7.4), $D_{ij} = \frac{2 D_i D_j}{D_i + D_j}$ is the harmonic-mean diffusivity, $\bar{\rho}_{ij} = \frac{1}{2}(\rho_i + \rho_j)$, and the $\max(0,\cdot)$ guard prevents anti-diffusion on inverted faces. To prevent numerical overshooting without imposing an explicit diffusion timestep limiter, each pairwise transfer is capped at

$$|\Delta M_{Z,ij}| \le 0.25\,\frac{m_i m_j}{m_i + m_j}\,|Z_j - Z_i|.$$

Adding $+\Delta M_{Z,ij}$ to particle $i$ and $-\Delta M_{Z,ij}$ to particle $j$ conserves total metal mass to machine precision. Accumulated impulses are applied to $Z_i$ during Kick 2 and clamped to $[0, 1]$.

## 8. Thermodynamics and Dual-Energy Formalism

### 8.1 Energy Arbitration

In cosmological simulations spanning many orders of magnitude in temperature, the internal energy $u$ can be a tiny fraction of the total energy $E$, leading to catastrophic cancellation when computing $u = E - \frac{1}{2}v^2$ in cold, high-Mach-number flows. Following Bryan et al. (1995) and Steinborn et al. (2016), we implement a Dual Energy Formalism (DEF) with an optional entropy switch.

Because hydrodynamic Riemann fluxes are applied in Kick 2 (Section 11.1), Kick 1 applies adiabatic cosmological expansion cooling directly to $u_i$ and sets $E_i = u_i + KE_\mathrm{spec}$ without performing a total-energy subtraction. During Kick 2, after backing out Kick 1's provisional hydrodynamic kinetic-energy offset from $E_i$ and adding the pairwise-conserved energy impulse, the solver arbitrates between the conserved internal energy $u_\mathrm{cons} = E_i - KE_\mathrm{spec}$ and the explicitly integrated internal energy $u_\mathrm{raw}$ using the specific kinetic energy $KE_\mathrm{spec}$ and the local gravitational work scale $\Delta E_\mathrm{grav} = |\mathbf{a}_\mathrm{grav}| h_i$:

1. **Conservative regime (hot/shocked):** If $u_\mathrm{raw} > \alpha_\mathrm{DEF}\,(KE_\mathrm{spec} + \Delta E_\mathrm{grav})$ (default $\alpha_\mathrm{DEF} = 10^{-3}$) and $u_\mathrm{cons} > 0$, set $u_i = u_\mathrm{cons}$.
2. **Entropy fallback (optional, cold/smooth):** Otherwise, if $\alpha_\mathrm{kin} > 0$ and $u_\mathrm{raw} < \alpha_\mathrm{kin}\,(\max_{j\in\mathcal{N}(i)} KE_{\mathrm{rel},ij} + u_\mathrm{raw})$, or if $\alpha_\mathrm{grav} > 0$ and $u_\mathrm{raw} < \alpha_\mathrm{grav}\,\Delta E_\mathrm{grav}$, recover $u_i$ adiabatically from the stored entropic function $A_i$ (including half-step cosmological expansion cooling),

$$u_i = \frac{A_i\,\rho_i^{\gamma - 1}}{\gamma - 1}\left(\frac{a(t_0)}{a(t_1)}\right)^{3\gamma - 1},$$

and resynchronize $E_i = u_i + KE_\mathrm{spec}$. Here $KE_{\mathrm{rel},ij} = \frac{1}{2}|\mathbf{v}_{\mathrm{pred},j} - \mathbf{v}_{\mathrm{pred},i}|^2$ is evaluated from time-synchronized midpoint-predicted velocities. Both $\alpha_\mathrm{kin}$ and $\alpha_\mathrm{grav}$ default to $0$ (disabled in standard simulations, and enabled for ultra-cold smooth-infall tests such as the pre-caustic Zel'dovich pancake).

3. **DEF regime (intermediate):** Otherwise, retain the Galilean-invariant explicitly integrated internal energy $u_i = u_\mathrm{raw}$ and resynchronize $E_i = u_i + KE_\mathrm{spec}$.

### 8.2 Cosmological Adiabatic Cooling

Gas in an expanding universe undergoes adiabatic $P\,dV$ cooling. Because the code evolves comoving specific internal energy $u_\mathrm{code} = u_\mathrm{phys}/a^2$, each half-step kick spanning $[t_0, t_1]$ applies the exact discrete expansion factor

$$u_i \leftarrow u_i \left(\frac{a(t_0)}{a(t_1)}\right)^{3\gamma - 1},$$

which combines physical adiabatic cooling ($a^{-3(\gamma-1)}$) and comoving energy scaling ($a^{-2}$).

### 8.3 Thermodynamic Floors and Effective Equation of State (eEOS)

All gas particles are bounded below by a baseline physical temperature floor $T_\mathrm{floor}$ (default $2.73\;\mathrm{K}$), corresponding to specific internal energy $u_\mathrm{CMB}(a)$. In cosmological simulations where the Jeans mass of cold, dense interstellar gas falls below the mass resolution limit, radiative cooling can also trigger artificial numerical fragmentation. Following Schaye & Dalla Vecchia (2008), we optionally enforce a polytropic effective equation of state (eEOS) for dense gas:

$$T_\mathrm{eos}(n_H) = T_{\mathrm{eos},0}\left(\frac{n_H}{n_{H,*}}\right)^{\gamma_\mathrm{eff} - 1}, \qquad u_\mathrm{eos}(\rho, a) = \frac{k_B T_\mathrm{eos}(n_H)}{(\gamma - 1)\,\mu_\mathrm{eos}\, m_p\, U_v^2\, a^2},$$

with corresponding comoving pressure $P_\mathrm{eos} = (\gamma - 1)\rho\, u_\mathrm{eos}$ and default parameters $\gamma_\mathrm{eff} = 4/3$ (maintaining a constant Jeans mass independent of density), $T_{\mathrm{eos},0} = 10^4\;\mathrm{K}$, $\mu_\mathrm{eos} = 1.2285$, and physical hydrogen number density threshold $n_{H,*} = 0.1\;\mathrm{cm}^{-3}$. To prevent the eEOS from affecting the high-redshift intergalactic medium, it is only active where the gas also exceeds a cosmological overdensity threshold $\rho/\bar{\rho}_\mathrm{gas} \ge \delta_*$ (default $\delta_* = 55.0$).

Rather than acting solely as a momentum-flux pressure override, the combined floor

$$u_\mathrm{floor,eff}(\rho, a) = \max\!\left(u_\mathrm{CMB}(a),\; u_\mathrm{eos}(\rho, a)\right)$$

is enforced as a true thermodynamic lower bound ($u_i \ge u_\mathrm{floor,eff}$) during initialization, midpoint primitive prediction, thermodynamic kicks, implicit radiative cooling (Section 9.2), and stellar mass-return mixing (Section 10.3), as well as on reconstructed and first-order fallback Riemann face pressures. This keeps $u_i$, $P_i = (\gamma - 1)\rho_i u_i$, $A_i$, Riemann $P\,dV$ work, and CFL sound speeds mutually consistent while allowing shock- or supernova-heated gas ($u_i > u_\mathrm{eos}$) to evolve freely above the polytrope. Any subgrid thermal energy added when gas settles onto the floor is tracked in the global energy budget.

## 9. Radiative Cooling

### 9.1 Tabulated UV-Background Cooling

The cooling model reads pre-computed Grackle-format HDF5 tables (Smith et al. 2017) for the Haardt & Madau (2012; HM2012) UV background, storing primordial and metal cooling and heating rates on a 3D grid over hydrogen number density $\log_{10} n_H\;(\mathrm{cm}^{-3})$, redshift $z$, and temperature $\log_{10} T\;(\mathrm{K})$.

At runtime, the rates are evaluated by trilinear interpolation in $(z,\,\log_{10} n_H,\,\log_{10} T)$ and combined according to local metallicity as

$$\Lambda_\mathrm{tot} = \Lambda_\mathrm{prim} + \frac{Z}{Z_\odot}\,\Lambda_\mathrm{metal}, \qquad \Gamma_\mathrm{tot} = \Gamma_\mathrm{prim} + \frac{Z}{Z_\odot}\,\Gamma_\mathrm{metal},$$

with $Z_\odot = 0.02$.

### 9.2 Implicit Cooling Integration

In physical CGS units, the specific internal energy evolves due to radiative cooling and photoheating as

$$\frac{du}{dt} = \frac{n_H^2}{\rho}\left[\Gamma_\mathrm{tot}(z, n_H, T) - \Lambda_\mathrm{tot}(z, n_H, T)\right], \qquad n_H = \frac{X\rho}{m_p}\;(X = 0.76).$$

In comoving code units, this equation is integrated implicitly over each active particle's timestep $\Delta t$ using a backward-Euler bisection solver with relative tolerance $10^{-5}$ (maximum 50 iterations), bounded below by the combined thermodynamic floor $u_\mathrm{floor,eff}(\rho_i, a)$ (Section 8.3). Because the backward-Euler residual $f(u) = u - u_\mathrm{old} - \Delta t\,\dot{u}(u)$ is non-monotonic across the $10^4\text{--}10^5\;\mathrm{K}$ radiative cooling peak, cooling steps bracket downward from $u_\mathrm{old}$ to isolate the physical root continuously connected to the pre-cooling state (clamping to $u_\mathrm{floor,eff}$ only when $f(u) > 0$ along the entire downward path). This maintains stability across the steep Ly$\alpha$ cooling cliff near $T \sim 10^4\;\mathrm{K}$ while preventing hot shock- or supernova-heated gas from jumping prematurely across the cooling peak onto the polytropic floor.

## 10. Star Formation, Feedback, and Metal Enrichment

### 10.1 Stochastic Star Formation

Cold, dense gas particles are stochastically converted into collisionless star particles following a Schmidt-law prescription (Stinson et al. 2006). An active gas particle is eligible to form a star if it satisfies:

1. Physical hydrogen number density $n_H \ge n_{H,\mathrm{sf}}$ (default $0.1\;\mathrm{cm}^{-3}$),
2. Cosmological gas overdensity $\rho / \bar{\rho}_\mathrm{gas} \ge \delta_\mathrm{sf}$ (default $55.0$),
3. Specific internal energy $u_i \le u_{\max,\mathrm{sf}}$, corresponding to a fixed temperature ceiling $T_{\max,\mathrm{sf}}$ (default $1.5 \times 10^4\;\mathrm{K}$), or—when the effective EOS (Section 8.3) is enabled—$\max\!\left(u(T_{\max,\mathrm{sf}}),\; 10^{\Delta\log_{10}T_\mathrm{sf}}\,u_\mathrm{eos}(\rho_i, a)\right)$ with default margin $\Delta\log_{10}T_\mathrm{sf} = 0.5\;\mathrm{dex}$ so dense polytropic gas remains eligible while shock- and supernova-heated gas is excluded, and
4. Optionally, a converging physical velocity field $\nabla_r \cdot \mathbf{v}_\mathrm{phys} = 3H + \nabla_x \cdot \mathbf{v}_\mathrm{code} < 0$.

Eligible particles form stars at a rate $\dot{\rho}_* = c_*\,\rho / t_\mathrm{dyn}$, where $c_*$ is the star formation efficiency per dynamical time (default $0.05$) and $t_\mathrm{dyn} = (4\pi G \rho_\mathrm{phys})^{-1/2}$. Over timestep $\Delta t$, the conversion probability is

$$p_* = 1 - \exp\!\left(-c_*\,\frac{\Delta t}{t_\mathrm{dyn}}\right).$$

When a uniform random draw $r \in [0, 1)$ satisfies $r < p_*$, the gas particle is converted into a star particle inheriting its position, velocity, accelerations, mass, timestep state, and metallicity $Z_* = Z_\mathrm{gas}$, and its removed thermal energy is recorded in the global energy budget.

### 10.2 Stochastic Thermal Supernova Feedback

Type II supernova (SNII) feedback is modeled using the stochastic thermal heating scheme of Dalla Vecchia & Schaye (2012), concentrating the energy into a small number of neighbors with a fixed temperature jump $\Delta T$ (default $10^{7.5}\;\mathrm{K}$) so radiative losses do not quench the blastwave before pressure forces drive outward motion.

When an active star particle reaches age $\tau \ge t_\mathrm{SN}$ (default $t_\mathrm{SN} = 30\;\mathrm{Myr}$), its total available SNII energy is

$$E_\mathrm{SN} = f_\mathrm{th}\,\epsilon_\mathrm{SN}\, m_{*,0},$$

where $f_\mathrm{th}$ is the thermal coupling efficiency (default $1.0$), $m_{*,0}$ is the star's initial mass, and $\epsilon_\mathrm{SN} = 1.736 \times 10^{49}\;\mathrm{erg}\,M_\odot^{-1}$ corresponds to a Chabrier IMF ($6\text{--}100\,M_\odot$, $10^{51}\;\mathrm{erg}$ per SN). The code locates the $N_\mathrm{ngb}$ nearest gas particles with post-mass-return total mass $M_\mathrm{ngb} = \sum_j m_j'$ and computes the heating probability

$$p_\mathrm{heat} = \frac{E_\mathrm{SN}}{\Delta u_\mathrm{heat}\, M_\mathrm{ngb}},$$

where $\Delta u_\mathrm{heat}$ is the specific internal energy jump corresponding to $\Delta T$ assuming fully ionized gas ($\mu = 0.6$). Each neighbor is stochastically selected with probability $p_\mathrm{heat}$ (if $p_\mathrm{heat} > 1$, all neighbors are heated with a scaled jump $p_\mathrm{heat}\,\Delta u_\mathrm{heat}$), ensuring that the expected injected energy equals $E_\mathrm{SN}$.

Under individual block timesteps, active target neighbors receive their thermal energy jump immediately, whereas sleeping target neighbors stage their conserved energy increment ($a^2 \Delta E_\mathrm{SN}$), flag a forced wake-up, and constrain the next macro-step to their post-SN hot CFL bin (Section 11.2). Upon waking on the following sync step, the staged thermal energy is flushed before star formation and timestep assignment, preventing $10^{7.5}\;\mathrm{K}$ blastwave pressures from being integrated retroactively across pre-SN sleep intervals.

### 10.3 Stellar Mass Return and Metal Enrichment

Active star particles continuously recycle mass and metals back into the surrounding ISM using the Leitner & Kravtsov (2011) analytical cumulative mass-loss fit for a Chabrier IMF. For a star particle of age $\tau > t_0$, the cumulative fraction of initial mass returned is

$$f_\mathrm{loss}(\tau) = \min\!\left[f_\mathrm{max},\; f_0 \ln\!\left(\frac{\tau - t_0}{\lambda} + 1\right)\right],$$

with default parameters $f_0 = 0.046$, $\lambda = 0.276\;\mathrm{Myr}$, main-sequence turnoff onset $t_0 = 3.0\;\mathrm{Myr}$, and cap $f_\mathrm{max} = 0.50$. Given the target remaining mass $m_\mathrm{target} = m_{*,0}[1 - f_\mathrm{loss}(\tau)]$, the available ejecta $\Delta M_\mathrm{ej} = m_* - m_\mathrm{target}$ is deposited whenever either the SNII burst fires or an active star accumulates at least $0.5\%$ of $m_{*,0}$ in pending mass loss. Evaluating mass loss only on active stars guarantees that stellar masses remain constant across each particle's KDK velocity kicks.

**Conserved kernel-weighted deposition.** Each gas particle $j$ of the $N_\mathrm{ngb}$ nearest neighbors is assigned a normalized cubic-spline weight $w_j = W(r_j, h_\mathrm{kern}) / \sum_k W(r_k, h_\mathrm{kern})$ with support radius $h_\mathrm{kern} = 1.05\,\max_k r_k$, receiving mass $\Delta m_j = w_j \Delta M_\mathrm{ej}$. Mixing ejecta at stellar velocity $\mathbf{v}_*$ into gas particle $j$ updates mass, velocity, and specific internal energy via

$$m_j' = m_j + \Delta m_j, \qquad \mathbf{v}_j' = \frac{m_j \mathbf{v}_j + \Delta m_j \mathbf{v}_*}{m_j'}, \qquad u_j' = \max\!\left(u_\mathrm{floor,eff},\; \frac{m_j u_j + \frac{1}{2}\dfrac{m_j \Delta m_j}{m_j'}|\mathbf{v}_* - \mathbf{v}_j|^2}{m_j'}\right),$$

where the relative kinetic energy lost in inelastic velocity mixing thermalizes directly into $u_j'$. This conserves total mass, linear momentum, and total energy across the star–gas system. Density is scaled proportionally ($\rho_j' = \rho_j\, m_j'/m_j$) so the MFM effective volume $V_j = m_j/\rho_j$ remains invariant until the next density pass, and cached specific hydrodynamic accelerations and impulses are rescaled by $m_j/m_j'$.

**Metal enrichment.** To ensure ejected metal mass never exceeds total returned mass in a single step, each mass-return parcel $\Delta M_\mathrm{ej}$ is partitioned across the massive-star turnoff boundary $m_\mathrm{SN} = m_{*,0}[1 - f_\mathrm{loss}(t_\mathrm{SN})]$ into a massive-star component $\Delta M_\mathrm{massive}$ ($\tau \le t_\mathrm{SN}$) and a delayed AGB/Type Ia component $\Delta M_\mathrm{AGB}$ ($\tau > t_\mathrm{SN}$). The total ejected metal mass is

$$\Delta M_{Z,\mathrm{tot}} = \min\!\left[\Delta M_\mathrm{ej},\; Z_*\,\Delta M_\mathrm{ej} + \left(y_\mathrm{ej,SN}\,\Delta M_\mathrm{massive} + y_\mathrm{AGB}\,\Delta M_\mathrm{AGB}\right)(1 - Z_*)\right],$$

where $y_\mathrm{ej,SN} = \min\!\left(1,\; y_\mathrm{SNII} / f_\mathrm{loss}(t_\mathrm{SN})\right)$ distributes the net Chabrier-IMF SNII yield ($y_\mathrm{SNII} = 0.025$ by default) proportionally across massive-star mass loss so cumulative newly synthesized SNII metals integrate identically to $y_\mathrm{SNII}\,m_{*,0}(1 - Z_*)$, and $y_\mathrm{AGB}$ (default $0.01$) sets the post-SNII AGB/Type Ia yield (when continuous mass return is disabled, $y_\mathrm{SNII}\,m_{*,0}(1 - Z_*)$ is deposited promptly at $t_\mathrm{SN}$). Each neighbor's metallicity updates conservatively as

$$Z_j' = \mathrm{clamp}\!\left(\frac{m_j Z_j + w_j \Delta M_{Z,\mathrm{tot}}}{m_j'},\; 0,\; 1\right),$$

coupling immediately to tabulated metal-line cooling (Section 9.1) and subgrid turbulent diffusion (Section 7.8).

## 11. Time Integration

### 11.1 Kick-Drift-Kick Leapfrog

The code uses a second-order Kick-Drift-Kick (KDK) leapfrog integrator with single-solve midpoint hydrodynamic flux reconciliation (following Hopkins 2015). For a step of size $\Delta t$:

1. **Kick 1:** Advances particle velocities by $\Delta t/2$ using gravitational accelerations, applies first-half analytic Hubble drag and adiabatic expansion cooling, and applies a Hubble-dragged provisional $\Delta t/2$ hydrodynamic velocity kick to active gas particles so positions drift at second-order midpoint velocities (saving pre-kick gas snapshots for potential wake-up rollbacks).
2. **Drift:** Advances all particle comoving positions across $\Delta t$ with periodic wrapping.
3. **Force & Flux Evaluation:** Advances the simulation clock and background cosmology, updates softening, rebuilds LBVH trees, computes PM gravity, solves gas (and optional adaptive DM) densities, smoothing lengths, and gradient matrices, predicts gas velocities and geometric-mean adiabatic pressures to the step midpoint, computes MFM gradients and pairwise Riemann and metal-diffusion impulses, and evaluates short-range TreePM gravity.
4. **Kick 2:** Backs out Kick 1's provisional hydrodynamic kick on active gas particles and replaces it at the step midpoint with the accumulated pairwise-conserved Riemann impulses, applies second-half Hubble drag and adiabatic expansion cooling, advances velocities by the final $\Delta t/2$ gravitational half-kick, performs DEF/entropy energy arbitration (Section 8.1), and updates diffused metallicities.
5. **Cooling:** Applies implicit radiative cooling bounded by $u_\mathrm{floor,eff}$ to active gas particles.
6. **Feedback & Star Formation:** Flushes staged SNII thermal energy onto newly woken gas particles, evaluates stellar mass return, SNII heating, and metal enrichment for active star particles, and evaluates stochastic star formation on active gas particles.

### 11.2 Individual Particle Timesteps

A hierarchical block timestep scheme (Springel 2005) assigns each particle a power-of-two integer timestep from a global hierarchy with $2^{30}$ ticks spanning the base dynamical step, restricting transitions to larger bins to aligned dyadic clock boundaries.

The neighbor timestep limiter of Saitoh & Makino (2009) is enforced alongside feedback wake-ups: if interacting gas neighbors differ in timestep by more than a factor of 4, or if stellar feedback deposits mass or stages SNII thermal energy onto a sleeping gas particle, the sleeping particle is flagged for forced wake-up and its post-event CFL timestep immediately bounds the next global synchronization step. On the next sync, woken particles roll back to their saved start-of-step snapshot (reconstructing the exact start-of-step scale factor) and reapply Kick 1 over the shortened interval while preserving all pairwise hydrodynamic impulses already accumulated.

### 11.3 Timestep Criteria

Each particle's ideal timestep is the minimum of the applicable physical criteria (capped by the base dynamical step, snapped to the nearest power of 2 below the maximum dynamical timestep factor $\times G^{-1/2}$):

**Gravitational:**
$$\Delta t_\mathrm{grav} = \sqrt{\frac{2\,\eta\,\varepsilon_i}{|\mathbf{a}_\mathrm{grav}|}}, \qquad \eta = 0.01,$$

where $\varepsilon_i$ is the particle's softening length.

**CFL (hydro):**
$$\Delta t_\mathrm{CFL} = C_\mathrm{CFL}\,\frac{h_i}{\max(v_{\mathrm{sig},\max,i},\; 2c_{s,i})}, \qquad C_\mathrm{CFL} = 0.3,$$

where $c_{s,i}$ is the post-cooling/post-feedback sound speed (including any staged SNII heating preview), the pairwise signal velocity is

$$v_{\mathrm{sig},ij} = c_i + c_j - \min\!\left(0,\; \hat{\mathbf{r}}_{ij}\cdot(\mathbf{v}_j - \mathbf{v}_i)\right),$$

and $v_{\mathrm{sig},\max,i}$ is the maximum over all interacting neighbors. Including $2c_{s,i}$ ensures rapid heating from shocks, UV photoheating, or supernovae immediately shrinks the timestep under both global and individual block stepping.

**Stellar feedback horizon:**
For unexploded star particles when SNII feedback is enabled, the timestep is additionally bounded by $\max(t_\mathrm{birth} + t_\mathrm{SN} - t,\; 0.05\,t_\mathrm{SN})$, preventing stars in low-acceleration halo cores from sleeping far past $t_\mathrm{SN}$.

**Expansion:**
$$\Delta t_\mathrm{exp} \leq \frac{0.01}{H(a)},$$

preventing the timestep from exceeding $1\%$ of the Hubble time. Because radiative cooling is integrated implicitly, no explicit cooling timestep limiter is required.

## 12. Code Tests

### 12.1 Sod Shock Tube

The standard Sod (1978) shock-tube test consists of two uniform gas states separated by a discontinuity at $x = L_x/2$. Left state: $(\rho_L, v_L, P_L) = (1, 0, 1)$; right state: $(\rho_R, v_R, P_R) = (0.125, 0, 0.1)$. Particles are initialized using tiled glass cubes (with static boundary zones at $x < 0.05 L_x$ and $x > 0.95 L_x$) and evolved to $t = 1.8$.

### 12.2 Sedov–Taylor Blast Wave

The Sedov–Taylor test (Sedov 1959; Taylor 1950) initializes a point explosion of energy $E_\mathrm{blast} = 1$ in a uniform background ($\rho_0 = 1$, $P_0 = 10^{-6}$). The analytic self-similar blast wave radius is

$$R_s(t) = \xi_0 \left(\frac{E_\mathrm{blast}}{\rho_0}\right)^{1/5} t^{2/5},$$

where $\xi_0 \approx 1.033$ for $\gamma = 5/3$. We inject $E_\mathrm{blast}$ as thermal energy into the central particles (Gaussian-weighted over the 15 nearest glass particles) and verify the shock position, peak density ($\rho_\mathrm{max}/\rho_0 = 4$ for $\gamma = 5/3$), and velocity profile against the analytic solution.

### 12.3 Sound Wave Propagation

The linear sound wave test (Groth et al. 2023, OG3 test) propagates a plane wave with amplitude $\delta\rho/\rho_0 = 10^{-4}$ and sound speed $c_s = 2/3$ in a periodic box. The measured phase speed and damping rate are compared with the analytic solution, confirming second-order convergence ($L_1$ error $\propto h^2$).

### 12.4 Kelvin–Helmholtz Instability

We reproduce the McNally, Lyra & Passy (2012) Kelvin–Helmholtz test in a periodic 3D box with smoothed density ($\rho_1 = 1$, $\rho_2 = 2$) and shear velocity ($v_1 = -0.5$, $v_2 = 0.5$) transitions of width $\delta_y = 0.025$ and sinusoidal vertical velocity perturbation $v_y = 0.01 \sin(4\pi x/L_x)$. The linear growth rate is compared against the analytic expression

$$\omega_\mathrm{KH} = k\,|\Delta v|\,\frac{\sqrt{\rho_1\rho_2}}{\rho_1 + \rho_2},$$

and the nonlinear vortex roll-up morphology is compared with the reference solution of Hopkins (2015).

### 12.5 Evrard Collapse

The Evrard (1988) collapse test initializes a cold sphere of gas (radius $R = 0.35$, mass $M = \Omega_b/\Omega_m$ in code units) with a $\rho(r) \propto 1/r$ radial density profile (generated by mapping a uniform sphere via $r_\mathrm{target} = R\,(r_u/R)^{3/2}$) and specific internal energy $u = 0.05\,GM/R$. The sphere collapses, bounces, and settles into hydrostatic equilibrium. Radial velocity and entropy profiles are compared against the standard reference solution of Hernquist & Katz (1989).

### 12.6 Zel'dovich Pancake

The 1D cosmological Zel'dovich (1970) pancake test evolves a single sinusoidal perturbation collapsing at caustic redshift $z_c = 1$ in a periodic Einstein-de Sitter box ($\Omega_m = 1$, $\Omega_\Lambda = 0$) from initial scale factor $a_i$, with the gas carrying the full critical matter density ($\bar{\rho}^\mathrm{code} = 1$). The analytic shell-crossing epoch is reproduced within the limits of the 1D resolution, the post-collapse density profile follows the expected caustic shocks, and the pre-collapse velocity field agrees with the linear theory prediction $v(q, a) = -a H(a) f(a) D_1(a)\,\partial\Phi/\partial q$.

## 13. Performance

### 13.1 OpenMP Scaling

All major kernels — short-range tree gravity traversal, density iteration, gradient computation, Riemann flux loops, and leapfrog updates — are parallelized with OpenMP. Dynamic scheduling balances load across irregular neighbor counts in clustered regions, while static scheduling with SIMD vectorization minimizes overhead in regular loops.

### 13.2 GPU Acceleration

The TreePM tree traversal offloads to the GPU, avoiding vendor-specific extensions and enabling portability across different GPU backends. Unified particle arrays and the LBVH remain resident on the device, executing the following GPU kernels:

- Bitonic sort for Morton keys: $O(N\log^2 N)$, fully parallel on padded power-of-two buffers.
- Karras topology build: $O(N)$, highly parallel per internal node.
- Bottom-up bounding-box and mass sweep: level-synchronous over tree depth.
- TreePM force traversal: one GPU thread per active particle, using a per-thread private stack.

The GPU TreePM gravity pipeline runs concurrently with the CPU MFM hydrodynamics step.

### 13.3 LBVH Cache Efficiency

Sorting the SoA particle arrays into Morton order each step ensures spatial locality: nearby particles in 3D reside nearby in memory, improving cache hit rates during both LBVH neighbor searches and MFM pairwise flux evaluations.

## 14. Data Input/Output

### 14.1 HDF5 Snapshots

Snapshots are written in a custom HDF5 schema, written every $\Delta a = 0.005$ by default (configurable). See documentation for specific details.

### 14.2 Diagnostic Output

A CSV log file is written at regular intervals (30 seconds by default) including diagnostic metrics.

### 14.3 Configuration

Runtime parameters are read from an INI-format configuration file. Key parameters and their defaults are summarized in Table 1. See documentation for more details.

**Table 1.** Key runtime configuration parameters and defaults.

| Section            | Parameter                    | Default   | Description  |
| --- | --- | --- | --- |
| `[domain]`         | `box_size_mpc`               | `96.0`    | Comoving base-cube side length $L_\mathrm{box}$ (Mpc)                     |
| `[domain]`         | `domain_size_x_factor`       | `1`       | Integer $x$-axis domain replication factor $K \ge 1$                      |
| `[domain]`         | `mesh_size_1d`               | `64`      | Base PM grid dimension $N_\mathrm{grid}$                                  |
| `[domain]`         | `num_dm_particles_1d`        | `64`      | Base DM particles per dimension                                           |
| `[domain]`         | `num_gas_particles_1d`       | `64`      | Base gas particles per dimension                                          |
| `[cosmology]`      | `omega_m`                    | `0.3`     | Matter density parameter                                                  |
| `[cosmology]`      | `omega_baryon`               | `0.045`   | Baryon density parameter                                                  |
| `[cosmology]`      | `omega_lambda`               | `0.7`     | Dark energy density parameter                                             |
| `[cosmology]`      | `hubble_h`                   | `0.7`     | Dimensionless Hubble constant                                             |
| `[cosmology]`      | `sigma_8`                    | `0.81`    | Power spectrum normalization                                              |
| `[cosmology]`      | `spectral_index`             | `0.96`    | Spectral index $n_s$                                                      |
| `[time]`           | `a_start`                    | `0.02`    | Starting scale factor                                                     |
| `[time]`           | `a_end`                      | `1.0`     | Final scale factor (or final time if non-expanding)                       |
| `[time]`           | `individual_particle_time`   | `false`   | Enable hierarchical block timesteps                                       |
| `[time]`           | `hydro_courant_factor`       | `0.3`     | CFL coefficient                                                           |
| `[time]`           | `gravity_accuracy_eta`       | `0.01`    | Gravity timestep accuracy $\eta$                                          |
| `[gravity]`        | `comoving_softening_factor`  | `0.033`   | Softening as fraction of $\bar{d}$                                        |
| `[gravity]`        | `pm_smoothing_cells`         | `1.25`    | PM smoothing in cells                                                     |
| `[gravity]`        | `cutoff_radius_factor`       | `4.5`     | Short-range tree cutoff in units of $r_s$                                 |
| `[gravity]`        | `use_adaptive_softening_gas` | `false`   | Enable adaptive softening for gas                                         |
| `[gravity]`        | `use_adaptive_softening_dm`  | `false`   | Enable adaptive softening for DM                                          |
| `[gravity]`        | `tree_opening_angle`         | `0.5`     | Barnes–Hut opening angle $\theta$ ($0$ = exact PP)                        |
| `[hydro]`          | `target_neighbors`           | `32.0`    | Target neighbor count $N_\mathrm{ngb}$                                    |
| `[hydro]`          | `enable_metal_diffusion`     | `true`    | Enable Smagorinsky turbulent metal diffusion                              |
| `[hydro]`          | `metal_diffusion_coeff`      | `0.05`    | Turbulent diffusion constant $C_\mathrm{diff}$                            |
| `[thermodynamics]` | `gamma`                      | `5/3`     | Adiabatic index                                                           |
| `[thermodynamics]` | `temp_floor_k`               | `2.73`    | Baseline physical temperature floor $T_\mathrm{floor}$ (K)                |
| `[thermodynamics]` | `dual_energy_threshold`      | `0.001`   | DEF truncation threshold $\alpha_\mathrm{DEF}$                            |
| `[thermodynamics]` | `entropy_switch_alpha_kin`   | `0.0`     | Kinetic entropy-switch threshold $\alpha_\mathrm{kin}$ ($0$ = off)        |
| `[thermodynamics]` | `entropy_switch_alpha_grav`  | `0.0`     | Gravitational entropy-switch threshold $\alpha_\mathrm{grav}$ ($0$ = off) |
| `[thermodynamics]` | `use_effective_eos`          | `false`   | Enable polytropic eEOS thermodynamic floor                                |
| `[thermodynamics]` | `eos_gamma`                  | `4/3`     | eEOS polytropic index $\gamma_\mathrm{eff}$                               |
| `[thermodynamics]` | `eos_temp_k`                 | `10000.0` | eEOS normalization temperature $T_{\mathrm{eos},0}$ (K)                   |
| `[stars]`          | `enable_star_formation`      | `false`   | Enable stochastic Schmidt-law star formation                              |
| `[stars]`          | `sf_density_threshold_cgs`   | `0.1`     | SF physical density threshold $n_{H,\mathrm{sf}}$ ($\mathrm{cm}^{-3}$)    |
| `[stars]`          | `sf_max_temp_k`              | `15000.0` | SF fixed temperature ceiling $T_{\max,\mathrm{sf}}$ (K)                   |
| `[stars]`          | `sf_eos_temp_margin_dex`     | `0.5`     | SF max $\log_{10}(T/T_\mathrm{eos})$ margin when eEOS is active           |
| `[stars]`          | `sf_efficiency`              | `0.05`    | SF efficiency per dynamical time $c_*$                                    |
| `[stars]`          | `enable_sn_feedback`         | `false`   | Enable stochastic thermal SNII feedback                                   |
| `[stars]`          | `sn_delta_t_k`               | `3.16e7`  | SNII heating jump $\Delta T$ ($10^{7.5}\;\mathrm{K}$)                     |
| `[stars]`          | `sn_metal_yield`             | `0.025`   | Net Chabrier-IMF SNII metal yield $y_\mathrm{SNII}$                       |
| `[stars]`          | `enable_stellar_mass_return` | `false`   | Enable continuous Chabrier-IMF stellar mass return                        |
| `[stars]`          | `agb_metal_yield`            | `0.01`    | Post-SNII AGB/Type Ia metal yield $y_\mathrm{AGB}$                        |
| `[output]`         | `save_hdf5_every_delta_a`    | `0.005`   | Snapshot cadence ($\Delta a$, or $\Delta t$ if non-expanding)             |

## References

- Angulo, R. E. & Pontzen, A. 2016, MNRAS Letters, 462, L1
- Bardeen, J. M., Bond, J. R., Kaiser, N. & Szalay, A. S. 1986, ApJ, 304, 15 (BBKS)
- Barnes, J. & Hut, P. 1986, Nature, 324, 446
- Barth, T. J. & Jespersen, D. C. 1989, AIAA Paper 89-0366
- Bouchet, F. R., Colombi, S., Hivon, E. & Juszkiewicz, R. 1995, A&A, 296, 575
- Bryan, G. L. et al. 1995, Computer Physics Communications, 89, 149
- Bryan, G. L. et al. 2014, ApJS, 211, 19 (Enzo)
- Carroll, S. M., Press, W. H. & Turner, E. L. 1992, ARA&A, 30, 499
- Crocce, M., Pueblas, S. & Scoccimarro, R. 2006, MNRAS, 373, 369
- Dalla Vecchia, C. & Schaye, J. 2012, MNRAS, 426, 140
- Einfeldt, B. 1988, SIAM J. Numer. Anal., 25, 294
- Evrard, A. E. 1988, MNRAS, 235, 911
- Escala, I. et al. 2018, MNRAS, 474, 2194
- Frigo, M. & Johnson, S. G. 2005, Proc. IEEE, 93, 216 (FFTW)
- Groth, F. et al. 2023, A&A, 678, A10 (OG3 test)
- Guennebaud, G. et al. 2010, Eigen v3, http://eigen.tuxfamily.org
- Haardt, F. & Madau, P. 2012, ApJ, 746, 125 (HM2012)
- Hernquist, L. & Katz, N. 1989, ApJS, 70, 419 (TreeSPH)
- Hopkins, P. F. 2015, MNRAS, 450, 53 (GIZMO/MFM)
- Hopkins, P. F. 2017, MNRAS, 466, 3387
- Hopkins, P. F. et al. 2018, MNRAS, 480, 800 (FIRE-2)
- Karras, T. 2012, Proc. High Performance Graphics (HPG 2012), 29–37
- Lauterbach, C. et al. 2009, Computer Graphics Forum, 28, 1427
- Leitner, S. N. & Kravtsov, A. V. 2011, ApJ, 734, 48
- McNally, C. P., Lyra, W. & Passy, J.-C. 2012, ApJS, 201, 18
- Monaghan, J. J. 1992, ARA&A, 30, 543
- Peebles, P. J. E. 1980, The Large-Scale Structure of the Universe, Princeton Univ. Press
- Potter, D., Stadel, J. & Teyssier, R. 2017, Comput. Astrophys. Cosmol., 4, 2 (pkdgrav3)
- Price, D. J. 2012, J. Comput. Phys., 231, 759
- Price, D. J. & Monaghan, J. J. 2007, MNRAS, 374, 1347
- Saitoh, T. R. & Makino, J. 2009, ApJL, 697, L99
- Schaller, M. et al. 2024, MNRAS, 530, 2378 (SWIFT)
- Schaye, J. & Dalla Vecchia, C. 2008, MNRAS, 383, 1210
- Sedov, L. I. 1959, Similarity and Dimensional Methods in Mechanics, Academic Press
- Shen, S., Wadsley, J. & Stinson, G. 2010, MNRAS, 407, 1581
- Smith, B. D. et al. 2017, MNRAS, 466, 2217 (Grackle)
- Sod, G. A. 1978, J. Comput. Phys., 27, 1
- Springel, V. 2005, MNRAS, 364, 1105 (Gadget-2)
- Springel, V. 2010, MNRAS, 401, 791 (AREPO)
- Springel, V. et al. 2021, MNRAS, 506, 2871 (Gadget-4)
- Steinborn, L. K. et al. 2016, MNRAS, 458, 1540
- Stinson, G. et al. 2006, MNRAS, 373, 1074
- Taylor, G. I. 1950, Proc. Roy. Soc. London A, 201, 175
- Teyssier, R. 2002, A&A, 385, 337 (RAMSES)
- Toro, E. F. 2009, Riemann Solvers and Numerical Methods for Fluid Dynamics, 3rd ed., Springer
- Toro, E. F., Spruce, M. & Speares, W. 1994, Shock Waves, 4, 25 (HLLC)
- Zel'dovich, Ya. B. 1970, A&A, 5, 84
