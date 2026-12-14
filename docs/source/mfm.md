# Dual-Operator Metric-Regularized Meshless Finite Mass (MFM)

## 1. Motivation: The Single-Matrix Pathology in Standard MFM

In the standard Meshless Finite Mass (MFM) formulation (Gaburov & Nitadori 2011; Hopkins 2015), both linear spatial gradient reconstruction and the effective pairwise Riemann face-area vectors rely on the inverse of a single matrix,

$$\mathbf{E}_i = \sum_{j \neq i} V_j W(r_{ij}, h_i)\, \Delta\mathbf{x}_{ij} \otimes \Delta\mathbf{x}_{ij},$$

where $\Delta\mathbf{x}_{ij} = \mathbf{x}_j - \mathbf{x}_i$, $r_{ij} = \|\Delta\mathbf{x}_{ij}\|$, $V_j = m_j / \rho_j$ is the effective volume of cell $j$, $h_i$ is the compact-support kernel radius, and $W(r, h)$ is the smoothing kernel. Standard MFM defines a single matrix $\mathbf{B}_i = \mathbf{E}_i^{-1}$ to compute least-squares spatial gradients of the primitive fluid variables,

$$\nabla \phi_i = \mathbf{B}_i \sum_{j \neq i} V_j W(r_{ij}, h_i) (\phi_j - \phi_i)\,\Delta\mathbf{x}_{ij},$$

and antisymmetric effective face-area vectors between interacting cells $i$ and $j$,

$$\mathbf{A}_{ij} = V_i V_j \Bigl[ W(r_{ij}, h_i)\,\mathbf{B}_i \Delta\mathbf{x}_{ij} + W(r_{ij}, h_j)\,\mathbf{B}_j \Delta\mathbf{x}_{ij} \Bigr].$$

In practice, standard MFM breaks down under *directional degeneracy* in thin collapsing sheets, filaments, and void boundaries, where neighbors lie nearly in a 2D plane or 1D line so one or more eigenvalues of $\mathbf{E}_i$ vanish, making $\mathbf{E}_i$ nearly singular.

Forcing a single matrix $\mathbf{B}_i$ to serve both operators under degeneracy creates an algebraic conflict:  

1.  **Gradient stability** requires the operator to decay smoothly to *zero* along unsampled directions so missing spatial information is not amplified into unbounded face extrapolations.

2.  **Hydrodynamic pressure support** requires the face-area operator along unsampled axes to remain *strictly positive* at the $\mathcal{O}(h_i^{-2})$ kernel scale, preventing vanishing normal forces across cell interfaces.

Standard MFM resolves this conflict through discrete heuristics—iterative neighbor-number expansion when $\kappa(\mathbf{E}_i) > \kappa_{\text{crit}}$ and discontinuous fallbacks to zeroth-order Godunov-SPH face areas (Hopkins 2015, Appendix B). However, discrete switching introduces temporal force discontinuities and discards valid second-order information in the tangent plane of sheets and filaments.

## 2. Dual-Operator Formulation

To eliminate discrete fallbacks while preserving exact conservation and second-order accuracy along well-sampled directions, we decouple the gradient reconstruction matrix $\mathbf{B}_i^{\text{grad}}$ from the face-area metric matrix $\mathbf{B}_i^{\text{face}}$. Rather than inverting $\mathbf{E}_i$ directly—which replaces every eigenvalue $\lambda_{i,d}$ with $1/\lambda_{i,d}$ and diverges when an axis loses neighbor support—we decompose $\mathbf{E}_i$ along its principal axes and regularize small eigenvalues differently for each operator: poorly sampled directions are smoothly damped to zero in $\mathbf{B}_i^{\text{grad}}$, whereas in $\mathbf{B}_i^{\text{face}}$ they are smoothly blended toward an isotropic kernel scale.

### 2.1. Eigenvalue Decomposition and Reference Scales

Because $\mathbf{E}_i$ is symmetric and positive semi-definite, it can be decomposed into three orthogonal principal axes and non-negative eigenvalues,

$$\mathbf{E}_i = \mathbf{Q}_i \operatorname{diag}(\lambda_{i,1}, \lambda_{i,2}, \lambda_{i,3}) \mathbf{Q}_i^T,$$

where $\mathbf{Q}_i$ is the orthogonal eigenvector matrix ($\mathbf{Q}_i^T \mathbf{Q}_i = \mathbf{I}$) and each eigenvalue $\lambda_{i,d} \ge 0$ ($d \in \{1, 2, 3\}$) measures the volume-weighted squared spread of neighbors along principal axis $d$.

To measure whether a given direction is well-sampled, each eigenvalue $\lambda_{i,d}$ must be compared against a reference scale so that their dimensionless ratio $s_{i,d}$ is $\mathcal{O}(1)$ in well-sampled 3D flow and approaches zero under degeneracy. We use two reference scales for a particle with smoothing radius $h_i$:

1. **The continuum kernel scale ($E_{\text{ref},i}$):** In a uniform 3D medium, $\mathbf{E}_i$ reduces to $E_{\text{ref},i}\mathbf{I}$, with
   $$E_{\text{ref},i} = \frac{1}{3} \int_0^{h_i} r^2 W(r, h_i)\,4\pi r^2\,dr = \sigma_2 h_i^2,$$
   where $\sigma_2$ is a dimensionless constant fixed by the kernel profile ($\sigma_2 = 3/40 = 0.075$ for the 3D cubic spline). This provides the reference scale for $\mathbf{B}_i^{\text{face}}$.

2. **The mean eigenvalue ($\bar{\lambda}_i$):** For any non-isolated particle, the average spread across all three axes is
   $$\bar{\lambda}_i = \frac{1}{3}\operatorname{tr}\mathbf{E}_i = \frac{1}{3}(\lambda_{i,1} + \lambda_{i,2} + \lambda_{i,3}).$$
   This provides the reference scale for $\mathbf{B}_i^{\text{grad}}$.

### 2.2. Smooth $C^2$ Regularization Window

To regularize small eigenvalues without altering well-sampled directions, we define a smooth $C^2$ quintic window $w(s; \varepsilon)$ for a normalized eigenvalue $s \ge 0$ and threshold $\varepsilon \in (0, 1)$:

$$w(s; \varepsilon) = \begin{cases} t^3(10 - 15t + 6t^2), & 0 \le t = s / \varepsilon < 1, \\ 1, & s \ge \varepsilon, \end{cases}$$

with the corresponding regularized inverse

$$b_{\text{inv}}(s; \varepsilon) \equiv \frac{w(s; \varepsilon)}{s} = \begin{cases} \dfrac{t^2(10 - 15t + 6t^2)}{\varepsilon}, & 0 \le t = s / \varepsilon < 1, \\ \dfrac{1}{s}, & s \ge \varepsilon. \end{cases}$$

Because $w(\varepsilon;\varepsilon) = 1$ and $w'(\varepsilon;\varepsilon) = w''(\varepsilon;\varepsilon) = 0$, $b_{\text{inv}}(s;\varepsilon)$ equals the exact inverse $1/s$ identically for all $s \ge \varepsilon$, matches $1/s$ up to its second derivative at $s = \varepsilon$, and decays smoothly to zero as $s \to 0$.

### 2.3. Decoupled Gradient and Face-Area Operators

We replace $\mathbf{B}_i$ in the standard MFM gradient and face-area equations with $\mathbf{B}_i^{\text{grad}}$ and $\mathbf{B}_i^{\text{face}}$, respectively. Both matrices share the eigenvectors $\mathbf{Q}_i$ of $\mathbf{E}_i$ but normalize its eigenvalues against different reference scales: anchoring $\mathbf{B}_i^{\text{face}}$ to $E_{\text{ref},i}$ keeps regularized face areas consistent with the smoothing radius $h_i$ and the hydrodynamical CFL timestep, whereas normalizing $\mathbf{B}_i^{\text{grad}}$ by $\bar{\lambda}_i$ keeps gradient regularization scale-invariant.

1. **Gradient Matrix ($\mathbf{B}_i^{\text{grad}}$):** To prevent the gradient reference scale from vanishing when a particle has almost no neighbors within $h_i$, we define

   $$E_{\text{grad},i} = \bar{\lambda}_i + \bigl[1 - w(\omega_{0,i}; \omega_{\min})\bigr] E_{\text{ref},i}, \qquad s^{\text{grad}}_{i,d} = \frac{\lambda_{i,d}}{E_{\text{grad},i}},$$

   where $\omega_{0,i} = \sum_{j \neq i} V_j W(r_{ij}, h_i)$ is the neighbor kernel-volume sum (of order unity in populated neighborhoods and near zero only when a particle is nearly isolated within $h_i$). In all populated neighborhoods ($\omega_{0,i} \ge \omega_{\min}$, typically $\omega_{\min} = 0.1$), $E_{\text{grad},i} = \bar{\lambda}_i$ identically. The gradient matrix is then

   $$\mathbf{B}_i^{\text{grad}} = \mathbf{Q}_i \operatorname{diag}\!\left(\mu^{\text{grad}}_{i,1}, \mu^{\text{grad}}_{i,2}, \mu^{\text{grad}}_{i,3}\right) \mathbf{Q}_i^T, \qquad \mu^{\text{grad}}_{i,d} = \frac{1}{E_{\text{grad},i}}\,b_{\text{inv}}\!\left(s^{\text{grad}}_{i,d}; \varepsilon\right).$$

2. **Face-Area Matrix ($\mathbf{B}_i^{\text{face}}$):** Normalizing each eigenvalue by $E_{\text{ref},i}$,

   $$s^{\text{face}}_{i,d} = \frac{\lambda_{i,d}}{E_{\text{ref},i}}, \qquad w^{\text{face}}_{i,d} = w\!\left(s^{\text{face}}_{i,d}; \varepsilon\right),$$

   we smoothly blend between the exact inverse $\mathbf{E}_i^{-1}$ along well-sampled axes ($w^{\text{face}}_{i,d} = 1$) and the isotropic matrix $E_{\text{ref},i}^{-1}\mathbf{I}$ along unsampled axes ($w^{\text{face}}_{i,d} \to 0$):

   $$\mathbf{B}_i^{\text{face}} = \mathbf{Q}_i \operatorname{diag}\!\left(\mu^{\text{face}}_{i,1}, \mu^{\text{face}}_{i,2}, \mu^{\text{face}}_{i,3}\right) \mathbf{Q}_i^T, \qquad \mu^{\text{face}}_{i,d} = \frac{1}{E_{\text{ref},i}}\Bigl[ b_{\text{inv}}\!\left(s^{\text{face}}_{i,d}; \varepsilon\right) + \left(1 - w^{\text{face}}_{i,d}\right) \Bigr].$$

   (For a completely isolated particle with no neighbors within $h_i$, $\mathbf{E}_i = \mathbf{0}$, giving $\mathbf{B}_i^{\text{grad}} = \mathbf{0}$ and $\mathbf{B}_i^{\text{face}} = E_{\text{ref},i}^{-1}\mathbf{I}$.)

3. **Smooth Slope-Limiter Coupling:** Standard MFM tightens its slope-limiter parameter $\beta_i \in [\beta_{\min}, \beta_{\max}]$ using discrete condition-number thresholds (Hopkins 2015). Instead, we define a continuous sampling quality

   $$q_i = w(\omega_{0,i}; \omega_{\min}) \prod_{d=1}^{3} \min\!\left[w\!\left(s^{\text{grad}}_{i,d}; \varepsilon\right),\, w^{\text{face}}_{i,d}\right] \in [0, 1],$$

   and set $\beta_i = \beta_{\min} + q_i(\beta_{\max} - \beta_{\min})$, smoothly tightening the limiter from $\beta_{\max}$ in well-sampled 3D flow ($q_i = 1$) toward $\beta_{\min}$ under directional degeneracy ($q_i \to 0$).

## 3. Mathematical Properties

### 3.1. Conservation of Mass, Linear Momentum, Energy, and Global Angular Momentum

In MFM, mass is conserved by construction, while linear momentum and total energy conservation depend solely on pairwise flux antisymmetry ($\mathbf{A}_{ji} = -\mathbf{A}_{ij}$) across a single shared Riemann state. Because $\mathbf{B}_i^{\text{face}}$ remains symmetric for every particle and $\Delta\mathbf{x}_{ji} = -\Delta\mathbf{x}_{ij}$, replacing $\mathbf{B}_i$ with $\mathbf{B}_i^{\text{face}}$ in the face-area definition preserves $\mathbf{A}_{ji} = -\mathbf{A}_{ij}$ identically for all interacting pairs, conserving linear momentum and total energy to machine precision just as in standard MFM.

Furthermore, under a uniform pressure field $P^*_{ij} = P_0$, the net internal torque across the domain is

$$\sum_{i < j} P_0\,\Delta\mathbf{x}_{ij} \times \mathbf{A}_{ij} = P_0 \sum_i V_i\,\boldsymbol{\epsilon} : \left(\mathbf{E}_i \mathbf{B}_i^{\text{face}}\right),$$

where $\boldsymbol{\epsilon}$ is the Levi-Civita tensor. Because $\mathbf{B}_i^{\text{face}}$ is diagonalized in the exact eigenbasis $\mathbf{Q}_i$ of $\mathbf{E}_i$, the two matrices commute ($\mathbf{E}_i \mathbf{B}_i^{\text{face}} = \mathbf{B}_i^{\text{face}} \mathbf{E}_i$), making their product symmetric and causing the global uniform-pressure torque to vanish identically. In the fully degenerate limit ($w^{\text{face}}_{i,d} \to 0$), $\mathbf{B}_i^{\text{face}} \to E_{\text{ref},i}^{-1}\mathbf{I}$ aligns $\mathbf{A}_{ij}$ radially with $\Delta\mathbf{x}_{ij}$, yielding *pairwise* angular momentum conservation.

### 3.2. Unconditional Face-Normal Positivity

For all $s \ge 0$ and $\varepsilon \in (0, 1)$, both $b_{\text{inv}}(s; \varepsilon) \ge 0$ and $1 - w(s; \varepsilon) \ge 0$ cannot vanish simultaneously; specifically, the dimensionless face eigenvalue $g(s) = b_{\text{inv}}(s; \varepsilon) + 1 - w(s; \varepsilon)$ satisfies $g(0) = 1$, peaks smoothly at $g_{\max} \sim \mathcal{O}(\varepsilon^{-1})$, and decays as $1/s$ for $s \ge \varepsilon$. Consequently, $\mathbf{B}_i^{\text{face}}$ is unconditionally **Symmetric Positive Definite** for every particle configuration, guaranteeing

$$\mathbf{A}_{ij} \cdot \Delta\mathbf{x}_{ij} = V_i V_j \Bigl[ W(r_{ij}, h_i)\,\Delta\mathbf{x}_{ij}^T \mathbf{B}_i^{\text{face}} \Delta\mathbf{x}_{ij} + W(r_{ij}, h_j)\,\Delta\mathbf{x}_{ij}^T \mathbf{B}_j^{\text{face}} \Delta\mathbf{x}_{ij} \Bigr] > 0$$

for every interacting pair ($r_{ij} > 0$ with $W_i + W_j > 0$) avoiding pathological face-normal inversions ($\mathbf{A}_{ij} \cdot \Delta\mathbf{x}_{ij} < 0$).

### 3.3. Asymptotic Second-Order Consistency and Directional Reduction

* **Well-sampled 3D flows:** Whenever $s^{\text{grad}}_{i,d} \ge \varepsilon$ and $s^{\text{face}}_{i,d} \ge \varepsilon$ (which for $\varepsilon \approx 0.08$ encompasses all quasi-isotropic, sheared, and moderately compressed 3D particle configurations), $w = 1$ identically on every axis, recovering $\mathbf{B}_i^{\text{grad}} = \mathbf{B}_i^{\text{face}} = \mathbf{E}_i^{-1}$ with second-order accuracy and zero regularization bias.

* **Directional accuracy on 2D sheets and 1D filaments:** When particles collapse onto a 2D plane or 1D line (e.g., $\lambda_{i,1} \to 0$ while $\lambda_{i,2}, \lambda_{i,3} \sim E_{\text{ref},i}$), the operators satisfy $\mathbf{B}_i^{\text{grad}}\mathbf{E}_i = \operatorname{diag}(0, 1, 1)$ and $\mathbf{B}_i^{\text{face}}\mathbf{E}_i = \operatorname{diag}(0, 1, 1)$ in the $\mathbf{Q}_i$ basis. The scheme retains exact second-order linear reconstruction and MFM fluxes along the well-sampled directions, while along the unsampled normal axis gradients decay smoothly to piecewise-constant states and $\mu^{\text{face}}_{i,1} \to (\sigma_2 h_i^2)^{-1}$ provides smooth, first-order isotropic pressure support at the kernel scale.

## References

* Gaburov, E., & Nitadori, K. 2011, *MNRAS*, 414, 129
* Hopkins, P. F. 2015, *MNRAS*, 450, 53
