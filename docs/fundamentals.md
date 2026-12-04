[Home](./index.md) | [Tutorial](./tutorial.md) | [How-To](./howto.md) | **Fundamentals** | [GPU & Scaling](./gpu.md) | [Reference](./reference.md) | [Contributing](./contribution.md)

---

# Physics & Mathematical Fundamentals

VESPAW uses **Hartree atomic units** ($\hbar = m_e = e = 1$, $c \approx 137.036$) internally, with cutoffs entered in Rydberg (`EPWPSI`) and physical summaries printed in eV, Å, and GPa (CODATA 2018: $1\text{ Ha} = 27.211386\text{ eV}$, $1\text{ bohr} = 0.529177211\text{ \AA}$).

---

## Density-Functional Theory & Meta-GGAs

At electronic temperature $T$, VESPAW minimizes the **Mermin free energy**:

$$
A\bigl[\{\psi_n\},\{f_n\}\bigr] = E\bigl[\{\psi_n\},\{f_n\}\bigr] - T S\bigl[\{f_n\}\bigr]
$$

where occupations $f_n$ sum to the total electron number $N$. Beyond LDA (PZ, PW92) and GGA functionals parameterized in terms of the Seitz radius $r_s = (3/4\pi n)^{1/3}$ and reduced gradient $s = |\nabla n|/(2 k_F n)$, VESPAW supports two meta-GGA formulations based on the Kohn–Sham kinetic-energy density $\tau$:

$$
\tau(\mathbf{r}) = \frac{1}{2}\sum_n f_n |\nabla \psi_n(\mathbf{r})|^2,
\qquad
\alpha = \frac{\tau - \tau_W}{\tau_{\mathrm{unif}}},
\qquad
\tau_W = \frac{|\nabla n|^2}{8n},
\qquad
\tau_{\mathrm{unif}} = \frac{3}{10}(3\pi^2)^{2/3} n^{5/3}
$$

*   **Orbital-$\tau$ SCAN & $\mathrm{r}^2\mathrm{SCAN}$ (`TSCANDELOC=T`):** Include the non-multiplicative potential operator $-\frac{1}{2}\nabla \cdot v_\tau \nabla$ (where $v_\tau$ is the derivative $\partial e/\partial\tau$) directly in both the plane-wave and one-center PAW Hamiltonians. $\mathrm{r}^2\mathrm{SCAN}$ replaces $\alpha$ by the regularized $\bar{\alpha}$:

$$
\bar{\alpha} = \frac{\tau - \tau_W}{\tau_{\mathrm{unif}} + 10^{-3}\tau_W}
$$

and smooth polynomial switching functions, removing cutoff-dependent gap scatter while agreeing with `libxc` to $10^{-14}$.
*   **Deorbitalized SCAN-L (`TYPE='SCANL'`):** Approximates $\alpha$ purely from $n$, $|\nabla n|$, and $\nabla^2 n$, requiring the complete **Euler–Lagrange functional derivative** in both the interstitial grid and the weak spherical-harmonic one-center projections:

$$
v(\mathbf{r}) = \frac{\partial e}{\partial n} - \nabla \cdot \left(2 \frac{\partial e}{\partial |\nabla n|^2}\nabla n\right) + \nabla^2 \frac{\partial e}{\partial \nabla^2 n}
$$

---

## The Projector Augmented-Wave (PAW) Method

The PAW transformation $\mathcal{T}$ maps smooth pseudo (PS) plane-wave orbitals $\tilde{\psi}_n$ linearly onto rapidly oscillating all-electron (AE) orbitals $\psi_n$ inside non-overlapping augmentation spheres of radius $r_c$ around atoms $R$:

$$
\mathcal{T} = 1 + \sum_{R,i} \bigl(|\phi_{R,i}\rangle - |\tilde{\phi}_{R,i}\rangle\bigr)\langle \tilde{p}_{R,i}|,
\qquad
|\psi_n\rangle = |\tilde{\psi}_n\rangle + \sum_{R,i} \bigl(|\phi_{R,i}\rangle - |\tilde{\phi}_{R,i}\rangle\bigr)\langle \tilde{p}_{R,i}|\tilde{\psi}_n\rangle,
\qquad
\langle \tilde{p}_{R,i} | \tilde{\phi}_{R,j} \rangle = \delta_{ij}
$$

inside $r_c$. Expectation values decompose into a smooth plane-wave contribution, exact one-center atomic radial-grid differences weighted by the one-center density matrix $D_{R,ij}$, and frozen-core terms:

$$
n(\mathbf{r}) = \tilde{n}(\mathbf{r}) + \sum_R \bigl(n^1_R(\mathbf{r}) - \tilde{n}^1_R(\mathbf{r})\bigr),
\qquad
D_{R,ij} = \sum_n f_n \langle \tilde{\psi}_n | \tilde{p}_{R,j}\rangle \langle \tilde{p}_{R,i} | \tilde{\psi}_n\rangle
$$

This transforms the Kohn–Sham problem into a generalized eigenvalue problem:

$$
\tilde{H}|\tilde{\psi}_n\rangle = \epsilon_n \hat{O}|\tilde{\psi}_n\rangle,
\qquad
\hat{O} = 1 + \sum_{R,ij} |\tilde{p}_{R,i}\rangle \Delta O_{R,ij}\langle \tilde{p}_{R,j}|,
\qquad
\tilde{H} = -\tfrac{1}{2}\nabla^2 + \tilde{v}(\mathbf{r}) + \sum_{R,ij} |\tilde{p}_{R,i}\rangle \Delta H_{R,ij}\langle \tilde{p}_{R,j}|
$$

Gaussian compensation charges $\hat{n}_R$ restore the multipole moments of $n^1_R$ relative to $\tilde{n}^1_R$ so electrostatics is solved smoothly on the density grid (with analytic overlap corrections for touching compensation spheres). Scalar-relativistic mass corrections and spin–orbit coupling ($\xi(r)\,\mathbf{L}\cdot\mathbf{S}$, `SPINORBIT=T`, `NSPIN=3`) enter directly through $\Delta H_{R,ij}$.

---

## Variational Self-Consistency: Route 1 (HM) & Route 2 (DM)

Conventional density mixing evaluates Harris–Foulkes-type energies that are **not** upper bounds of the ground state and can oscillate or stall silently without warning.

### Route 1: Hamiltonian Minimization (`MIXER='VARIATIONAL'`, Default)

VESPAW optimizes over the parameters of the trial Hamiltonian:

$$
\boldsymbol{\theta} = \bigl(\tilde{v}(\mathbf{r}),\; v_\tau(\mathbf{r}),\; \{\Delta H_{R,ij}\}\bigr),
\qquad
\mathcal{A}(\boldsymbol{\theta}) = A\bigl[\{\psi_n(\boldsymbol{\theta})\},\{f_n(\boldsymbol{\theta})\}\bigr]
$$

Because the eigenstates $\psi_n(\boldsymbol{\theta})$ and occupations $f_n(\boldsymbol{\theta})$ form an admissible ensemble of $\tilde{H}[\boldsymbol{\theta}]$, $\mathcal{A}(\boldsymbol{\theta})$ is a strict upper bound of the minimum free energy at every step. Following Gonze, its gradient satisfies:

$$
\frac{\partial \mathcal{A}}{\partial \boldsymbol{\theta}} = \chi(\boldsymbol{\theta})\,\bigl(\boldsymbol{v}_{\mathrm{out}}[\boldsymbol{\theta}] - \boldsymbol{\theta}\bigr)
$$

where $\chi(\boldsymbol{\theta}) \preceq 0$ is the static independent-particle response. Consequently, any positively preconditioned residual $K\mathbf{r}$ ($\mathbf{r} = \boldsymbol{v}_{\mathrm{out}} - \boldsymbol{\theta}$) — such as the Kerker filter $K(G) = G^2/(G^2 + q_0^2)$ (`MIXG0SQ`, default $1.5\text{ bohr}^{-2}$ for solids; use $0.05\text{--}0.1$ in vacuum cells) — is a guaranteed descent direction without ever constructing $\chi$.

### The PAW Gauge Direction

Adding a constant potential shift $\tilde{H} \to \tilde{H} + c\hat{O}$ corresponds in Hamiltonian space to the null gauge direction:

$$
\mathbf{s} = \bigl(1,\; 0,\; \{\Delta O_{R,ij}\}\bigr),
\qquad
\mathcal{A}(\boldsymbol{\theta} + c\mathbf{s}) = \mathcal{A}(\boldsymbol{\theta})
$$

Because the plane-wave grid potential is Kerker-damped while $\Delta H$ evolves linearly, failing to control $\mathbf{s}$ causes the interstitial and sphere gauges to drift apart — producing an artificial potential step at the sphere boundary (trapping Si $28\text{ mHa}$ too high or offsetting eigenvalues by $0.49\text{ eV}$). VESPAW projects $\mathbf{s}$ out of every residual and re-aligns the mean grid potential of $\boldsymbol{\theta}$ to $\boldsymbol{v}_{\mathrm{out}}$ after every update.

### Line Search, Acceptance & Backtracking

1. **Proposal:** Extrapolates accepted history pairs of trial parameters $\boldsymbol{\theta}_k$ and preconditioned residuals $K\mathbf{r}_k$ via Anderson mixing (`MIXNHISTORY=4`, adaptive step $\beta \in [0.02, 0.5]$; falls back to plain descent if Anderson exceeds $10\times$ the plain step).
2. **Acceptance:** Accepts $\boldsymbol{\theta}'$ only if $\mathcal{A}(\boldsymbol{\theta}') \le \mathcal{A}_{\mathrm{acc}} + \epsilon$ with $\epsilon = 10^{-7}\text{ Ha}$ (absorbing iterative eigensolver noise).
3. **Rejection & Re-anchoring:** First rejection bisects to the midpoint; second discards Anderson history and halves $\beta$; five consecutive rejections trigger a re-evaluation ("re-anchoring") of the last accepted point at tighter wave functions.

### Route 2: Direct Joint Minimization (`OPTIMIZER='EDFT'`)

Minimizes $A$ directly over orbitals (via Teter-preconditioned Polak–Ribière conjugate gradients and Löwdin orthonormalization) jointly with an auxiliary occupation Hamiltonian $H^{\mathrm{aux}}$, using the same energy-monotone acceptance and backtracking logic.

---

## Certificates of a Converged State (C1 & C2)

Small SCF residuals do not prove physical correctness: a calculation may stall, or an approximate Hamiltonian $\tilde{H}$ may not equal the true functional derivative of $E$. Method paper [arXiv:2611.20789](https://arxiv.org/abs/2611.20789) establishes two complementary tests:

$$
\Delta_n = \left.\frac{\partial \mathcal{A}}{\partial f_n}\right|_{\psi} - \epsilon_n = \langle \psi_n | \hat{H}_{\mathcal{A}} - \tilde{H}[\boldsymbol{\theta}] | \psi_n \rangle \approx 0,
\qquad
\left.\frac{\partial\mathcal{A}}{\partial f_n}\right|_{\psi} \approx \frac{-3\mathcal{A}(0) + 4\mathcal{A}(q) - \mathcal{A}(2q)}{2q}
$$

| Certificate | Procedure | Detects | Blind Spot |
|---|---|---|---|
| **C1 (Descent Probe)** | Restart converged state with Route 1 (`DAV + VARIATIONAL`). | Stalled runs or unrelaxed $\Delta H$ / density components missed by density mixers. | Consistent bugs shared by both energy and Hamiltonian. |
| **C2 (Frozen-Orbital Janak Test)** | Vary electron count by $q = \pm 0.01$ at frozen orbitals (4 single-step restarts) for HOMO/LUMO. | Any mismatch $\hat{H} \ne \delta E/\delta n$ (missing derivative terms or double-counting errors). | Components orthogonal to frontier eigenstates, or matching errors in both $E$ and $\hat{H}$. |

---

## Hybrid Functionals & DFT+$U$

### Plane-Wave Hybrids & ACE (`!DFT!FOCK`)

Evaluates the nonlocal exact-exchange energy over PAW pair densities $\rho_{nm}$ (exact for `CDUAL` $\ge 4$) with one-center four-index tensors and core–valence terms:

$$
\rho_{nm} = \tilde{\rho}_{nm} + \hat{\rho}_{nm} + \sum_R \bigl(\rho^1_{nm,R} - \tilde{\rho}^1_{nm,R} - \hat{\rho}_{nm,R}\bigr)
$$

For **HSE06**, the Coulomb interaction is split via $\mathrm{erfc}(\mu r)/r$ (`HFSCREEN=0.2` Å$^{-1}$, $a_x = 0.25$); for $\mathbf{k}=\mathbf{q}$ at $\mathbf{G}=0$, the integrable singularity is replaced by the Born–von-Kármán Ewald constant. Using **Adaptively Compressed Exchange (`ACE=T`)** reduces Si₈ PBE0 cost **19-fold** with identical eigenvalues and SCF steps:

$$
\hat{V}_x^{\mathrm{ACE}} = -\sum_n |\xi_n\rangle \langle \xi_n|,
\qquad
\xi = W L^{-\dagger},
\qquad
L L^\dagger = -M,
\qquad
M_{mn} = \langle \psi_m | W_n \rangle,
\qquad
W_n = \hat{V}_x \psi_n
$$

### On-Site Local Hybrids (`!NTBO`) & Dudarev DFT+$U$

Wave functions are projected onto short-ranged **Natural Tight-Binding Orbitals** $\chi_a$ inside augmentation spheres using exact radial overlaps $\mathbf{c} = [\langle\chi|\Theta|\chi\rangle]^{-1}\langle\chi|\Theta|\phi\rangle\langle\tilde{p}|\tilde{\psi}\rangle$:

$$
E_{\mathrm{xc}}^{\mathrm{PBE0r}} = E_{\mathrm{xc}}^{\mathrm{PBE}}[n] + a_x\bigl(E_x^{\mathrm{HF,1c}} - E_x^{\mathrm{PBE,1c}}\bigr)
$$

$$
E_{\mathrm{xc}}^{\mathrm{PBE-SL0r}} = E_{\mathrm{xc}}^{\mathrm{PBE}}[n] + \bigl(E_x^{\mathrm{SCAN,1c}} - E_x^{\mathrm{PBE,1c}}\bigr) + a_x\bigl(E_x^{\mathrm{HF,1c}} - E_x^{\mathrm{SCAN,1c}}\bigr)
$$

Replacing PBE with orbital-$\tau$ SCAN or $\mathrm{r}^2\mathrm{SCAN}$ gives **SCAN0r** and **r²SCAN0r**. Dudarev **DFT+$U$** applies the spinor-invariant Hubbard penalty inside $\Delta H_{R,ij}$ so it integrates seamlessly into the variational SCF:

$$
E_U = \frac{U - J}{2}\sum_R \mathrm{Tr}\bigl[\mathsf{n}_R - \mathsf{n}_R \mathsf{n}_R\bigr]
$$

---

## Eigensolvers, Forces, Stress & Joint L-BFGS

*   **Eigensolvers:** Block Davidson (`DAV`, double orthogonalization + canonical orthogonalization at $10^{-10}$, locked converged states), RMM-DIIS (`RMM`, warmed up by `RMMDELAY=8` Davidson steps), Conjugate Gradients (`CG`), and damped Car–Parrinello MD (`MD`, optional Nosé–Hoover thermostats).
*   **Analytic PAW Forces:** Include plane-wave electrostatic/XC/local derivatives on moving $\hat{n}_R$, $\tilde{n}^c_R$, and $\bar{v}_R$ (plus overlapping Gaussian compensation interactions) and projector derivatives weighted by $\Delta H_{R,ij}$ and the constraint Lagrange multipliers $\Lambda_{mn}$:

$$
\mathbf{F}_R = -\int d^3r \left[ \tilde{v}_{\mathrm{H}} \frac{\partial\hat{n}_R}{\partial\mathbf{R}} + \tilde{\mu}_{\mathrm{xc}} \frac{\partial\tilde{n}^c_R}{\partial\mathbf{R}} + \tilde{n} \frac{\partial\bar{v}_R}{\partial\mathbf{R}} \right] - 2\,\mathrm{Re}\sum_{n,ij} \left\langle \tilde{\psi}_n \middle| \frac{\partial\tilde{p}_{R,i}}{\partial\mathbf{R}} \right\rangle \left[ \Delta H_{R,ij} f_n \langle \tilde{p}_{R,j} | \tilde{\psi}_n \rangle - \Delta O_{R,ij} \sum_m \langle \tilde{p}_{R,j} | \tilde{\psi}_m \rangle \Lambda_{mn} \right]
$$

where for Ritz eigenstates the constraint matrix reduces to a diagonal form:

$$
\Lambda_{mn} = f_n \epsilon_n \delta_{mn}
$$

*   **Nielsen–Martin Stress & L-BFGS (`!RDYN OPTIMIZER='LBFGS'`):** Evaluates the fixed-basis Cauchy stress tensor:

$$
\sigma_{\alpha\beta} = -\frac{1}{V}\frac{\partial E}{\partial \epsilon_{\alpha\beta}}
$$

(be aware of Pulay stress at low cutoffs when relaxing unit cells) and optimizes atomic coordinates and cell strain jointly under target pressure `P[GPA]` or stress `STRESS[GPA]`, tightening SCF tolerances dynamically down to $10^{-9}\text{ Ha}$ with energy backtracking, curvature filtering, and an adaptive trust radius.
