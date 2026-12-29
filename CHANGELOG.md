# Changelog

## 1.0.5 — 2026-12-29

- PAW setups: Lu and Fr get two f projectors (`lu_hbs_sc_v2`,
  `fr_hbs_sc_v2`). Their oxides were 1.4 to 2.1 % too large and are now
  within 0.55 % (Lu within 0.2 % in all four structures). Every
  recommended setup except Bk to Lr, Rf and Ha is now verified against
  the ACWF all-electron equations of state in fcc, bcc, XO and X2O. The
  results are in the new table `potentials/VERIFICATION.md`. Apart from
  the hypothetical, barely bound oxides of He to Kr, all 182 oxides are
  within 0.9 % in volume.
- Run-time diagnosis: when the SCF ends without converging, the `.prot`
  status section, the summary and standard error name what went wrong,
  from the last 20 iterations of the last geometry: diverging
  (`SCF-410`), stalled (`SCF-411`), still converging when `NSTEP` was
  reached (`SCF-412`) or oscillating (`SCF-413`), each with a remedy. A
  converged SCF whose restart test finds a lower energy is marked
  `SCF-414`. An energy that becomes not a number now stops the run at
  once (`SCF-405`) instead of running the remaining steps. The divergence
  of damped wave-function dynamics (`SCF-406`) and a wave-function mass
  too large for hydrogen (`INP-116`) have catalog entries with a remedy
  instead of the "may be a bug" message. See `ERRORS.md`.
- Atomic-orbital start: the mixing of degenerate atomic shells no longer
  depends on the order of the atoms in the input. NiO with shuffled and
  sorted atoms now starts at the same energy (it differed by 4.8 eV).
  The default stays `STARTWAVE='RANDOM'`, which a full regression run
  with the atomic start as default did not improve on average.
- L-BFGS relaxations of molecules with the variational SCF no longer
  stall near 0.05 eV/Å: H₂O in a 10 Å box relaxes to 0.01 eV/Å in 8
  geometries.
- Variational SCF with the onsite hybrids (PBE0r, PBE-SL0r, SCAN0r,
  r²SCAN0r): the exchange operator in the local-orbital basis is now
  one of the variables of the line search. Before, it was rebuilt from
  the current orbitals at every step, so that the energy of a given set
  of variables depended on the orbital history. MgMn₂O₄ (56 atoms,
  PBE0r) cycled for 300 steps and now converges in 114, certified by the
  restart test, 2.3 eV lower than the best point of the old run. MgO
  hybrids need 10 to 15 % fewer steps, NiO hybrids up to 36 % more.
  `VESPAW_DIAG_HYBOUT=1` restores the old scheme.
- Variational SCF: the restart after a stagnating residual is skipped
  once the residual is below 10⁻⁵ H². At smaller residuals it slowed
  down NiO, whose residual fluctuates without stagnating.
- Variational SCF (`MIXER='VARIATIONAL'`): after a rejected trial point
  whose potential residual is ten times smaller than that of the last
  accepted point, the Anderson step also extrapolates the one-center
  Hamiltonian and the τ-potential, which before converged only by the
  damped step. fcc Al with 12³ k-points and `SYMMETRY=T` now needs 14
  instead of 67 steps. Always extrapolating them was tried and slows
  down the onsite hybrids, so the old step stays the default until the
  rejection is seen.
- Variational SCF: when the potential residual has not fallen for six
  accepted steps, the optimizer restarts from the output Hamiltonian (at
  most three times per geometry). This removes the residual floor of
  cells with vacuum (water layer in an 18 Å cell: 49 instead of 69
  steps, same energy). Over the regression suite the number of SCF steps
  drops from 2635 to 2554 and the number of rejected trials from 157 to
  124. All results are unchanged within the tolerances.
- Fixed: forces and stress of the onsite hybrids (PBE0r, PBE-SL0r,
  SCAN0r, r²SCAN0r) lacked the dependence of the local orbitals on the
  atomic positions and the cell (the screened structure constants enter
  the orbital fit and the tailed expansion). The term is now evaluated
  analytically. For MgO the PBE0r force was 1.7 % and the stress 2.2 %
  off. Both now agree with finite differences of the energy within
  0.1 % (new regression case `mgo_pbe0r_forces`). Geometries relaxed
  with an onsite hybrid change slightly. Energies are unchanged.
- L-BFGS relaxations (`!RDYN OPTIMIZER='LBFGS'`) accept frozen atoms
  (`!CONSTRAINTS !FREEZE`), and the L-BFGS history is written to the
  restart file, so that a continued relaxation keeps its curvature
  information (regression case `si_relax`, run `lbfgs_freeze`).
- Cold start from atomic orbitals: `!PSIDYN STARTWAVE='ATOMIC'` (YAML
  `scf.initial_orbitals: atomic`) replaces the random start by Bloch
  sums of the occupied valence orbitals of the free atoms. For Si₂₁₆ the
  first energy is 56 H lower and the SCF needs 27 instead of 33
  iterations. It is opt-in, and the random start stays the default.
- The dipole correction was listed as not correcting the stress. The
  stress does contain the dipole term (verified by finite differences).
  The documentation is corrected.
- Restart files with regular wave functions at time-reversal-invariant
  k-points (written with `TSCANDELOC=T`) can be read by runs that use
  super wave functions or `GAMMASUPER=T`, and the reverse. Before, the
  run stopped with `RST-205`.
- Fixed: the stress of the meta-GGAs SCAN and r²SCAN (`TSCANDELOC=T`)
  lacked the whole exchange–correlation contribution, so pressures and
  cell relaxations with these functionals were wrong. The grid terms and
  the orbital term −∫v_τ Σ f ∂ᵢψ*∂ⱼψ are now included. The r²SCAN stress
  equals a fixed-basis finite difference of the energy within 0.02 %
  (new regression case `si_r2scan_stress`). Energies and forces are
  unchanged.
- ASE calculator and i-PI socket driver: `!RDYN OPTIMIZER='SOCKET'` and
  `vespaw.calculator.Vespaw`. One VESPAW run serves every geometry that
  ASE (BFGS, FIRE, NEB, MD, phonopy) or i-PI sends and continues the SCF
  from the previous wave functions. Energy, forces, stress and magnetic
  moments are returned in input atom order.
- `results.h5` schema 2: every atom-resolved dataset (positions, forces,
  atomic numbers, sphere charges, magnetic moments) is in input order,
  with the maps to the internal species-sorted order. The file also holds
  the stress in eV/Å³, a `schema_version` attribute and a `converged` flag
  with the stop reason, so that a checkpoint written during the SCF is
  not mistaken for a converged result. New regression case `h5_order`.
- Phonons through phonopy and phono3py (`vespaw.phonons`): `run_phonopy`
  and `run_phono3py` compute all displaced supercells in one socket run.
  For Si the Γ optical frequency is 15.423 THz against 15.424 THz from a
  direct frozen phonon.
- Machine-learning training data (`vespaw export-ml`, `vespaw.mlexport`):
  extended XYZ and DeePMD output with energy, forces, virial and
  magnetic moments. Each frame carries a hash of the level of theory.
  Mixed levels of theory are refused and unconverged frames dropped.
- Certified convergence in every run: after the SCF stops at a fixed
  geometry, the mixer restarts from the converged orbitals and the SCF
  converges again (C1 descent probe, `!PSIDYN CERTIFY=T`, the default).
  A premature stop is detected, and the run continues to the lower state.
  The verdict is in the `.prot` status and in `results.h5`
  (`/results/c1_verdict`).
- Berry-phase polarization and Born effective charges: `!HDF5OUT
  WAVES=T` writes the eigenstates and the PAW one-center matrices, and
  `vespaw.berry` computes the polarization and `born_charges` (MgO PBE:
  Z*(O) = −2.00, VASP −1.995). `vespaw.phonons.run_phonopy` takes
  them with the dielectric tensor for the LO–TO correction.
- Faster molecular dynamics and NEB through the socket: the variational
  mixer starts every new geometry from the Hamiltonian extrapolated to
  second order from the three previous ones (`!PSIDYN EXTRAPOLATE=T`, the
  default). Si₈ MD: 7.3 instead of 13.8 SCF iterations per step, half the
  wall time, same energy conservation.
- Partial HM for large cells (`!PSIDYN PREMIXER='PULAY' PRETOL=`): a
  density mixer runs first and the variational mixer takes over for the
  final approach.
- Optical spectra in the independent-particle approximation
  (`vespaw.optics`): dielectric tensor, absorption coefficient and the
  clamped-ion ε∞, with PAW momentum matrix elements (Si: ε∞ = 13.90,
  VASP 13.87).
- Automated search for electronic states (`vespaw explore`): collinear
  magnetic orders distinct under the space group plus orbital-occupation
  seeds for d and f shells, each run as a biased start, a variational
  restart and a C1 descent probe, locally or as a Slurm array. The report
  groups the endpoints into states up to symmetry. Validated on NiO and
  CoO.
- Molecular dynamics and nudged elastic band through the ASE socket
  validated: Si₈ NVE at 1000 K drifts 0.28 meV/atom/ps, and the NH₃
  climbing-image barrier (0.2610 eV) equals the relaxed saddle point
  (0.2611 eV).
- DFT-D3 (zero and Becke–Johnson damping) and DFT-D4 dispersion, block
  `!CONTROL!DFT!DISPERSION`, with VASP 6.4 conventions. Energies, forces
  and stress, D3 equal to VASP Edisp, D4 equal to the dftd4 library.
  `install.sh --with-dftd4` builds the library. New regression case
  `si_d3`.
- GPU build (nvfortran, OpenACC, cuFFT, cuBLAS, cuSOLVER): device
  eigensolvers, density, forces and plane-wave Fock exchange, k-point
  groups with one MPI rank per GPU. The CPU build is unchanged. New
  keyword `!CONTROL!GENERIC FORCESTEP='EVERY'|'FINAL'`.
- PAW setups: semicore v2 setups for most transition metals and
  p elements, two f projectors for the lanthanides and actinides,
  semicore Li, Be, Mg, Al, K, Rb, Sr and Fr, and the new opt-in
  `!AUGMENT MATCHAE=T`. The recommended set is listed in
  `potentials/RECOMMENDED.txt`. A runtime check stops on ghost states.
- VARIATIONAL mixer: the fallback step uses the unpreconditioned residual.
  The old step could stop Au, Cs and Ba a few meV above the minimum.

- Γ-point half-sphere storage (`!CONTROL!DFT GAMMASUPER=T`) is now
  correct: energies, forces, stress, spin polarization, the onsite
  hybrids, all eigensolvers, friction dynamics and MPI reproduce the
  standard storage. Fixed: the scalar products kept a spurious imaginary
  part and an imaginary G=0 coefficient, the subspace rotations were
  complex, the projector force and stress lacked the half-sphere weight,
  the onsite-hybrid code assumed packed band pairs, and the
  half-sphere collect/distribute used the full-sphere task map. Restart
  files are exchangeable between `GAMMASUPER=T` and `F`. Si₆₄ at Γ runs
  1.7 times faster. Not yet with plane-wave hybrids.
- Manual: corrected the `TYPE` description, which still said that
  plane-wave hybrids are not available.
- New regression cases `si8_gammasuper` and `mgo_gammasuper`.
- Pre-flight input check: `vespaw check FILE.cntl`, also run before every
  `.cntl` run. It reports leftover placeholders, unbalanced blocks,
  unknown keywords and blocks (with a suggestion), and refused or
  ineffective option combinations, each with a code, the line and a fix.
  Errors stop the run before the setups are built (`VESPAW_NOCHECK=1`
  skips the check).
- Error catalog: a stop the code recognizes prints a code (for example
  `INP-101`) and what to do, and exits with a status per category
  (2 input or restart file, 3 PAW setup, 4 convergence, 5 resources).
  An unrecognized stop writes `ROOT.crash` with the version, compiler,
  messages and call trace for a bug report. Under MPI the exit status
  reaches `mpirun`. All codes are in `docs/ERRORS.md`.

## 1.0.4 — 2026-11-27

- Plane-wave hybrid functionals: nonlocal PAW Fock exchange for PBE0,
  HSE06, SCAN0 and r²SCAN0, block `!CONTROL!DFT!FOCK` (`AEXX`,
  `HFSCREEN` or `MU`, `CORE`, `ACE`, `RCOMP`). Pair densities in plane
  waves with PAW compensation charges, one-center and frozen-core
  core–valence exchange, erfc screening with the short-range PBE
  exchange hole for HSE06, the Born–von-Kármán treatment of the Coulomb
  singularity, adaptively compressed exchange (19 times faster for
  Si₈), k-points, space-group symmetry, collinear and non-collinear
  spin, forces and stress, MPI over k-point groups. Works with all
  eigensolvers and the variational mixer.
- Validated against VASP 6.4.2: the band-gap shift from PBE to PBE0 and
  HSE06 agrees within 0.3–2 % for Si, C, MgO and MnO, the PBE0
  FM–AFM energy of MnO within 1 meV and of NiO within 10 meV. With the
  HBS Ni setup the NiO shift is 9 % smaller than with the VASP Ni
  POTCAR (see `doc/KNOWN_ISSUES.md`).
- New regression case `si_hybrid` (PBE0 full mesh, symmetry and RMM-DIIS,
  HSE06, finite-difference force) and tutorial example
  `examples/tutorial/07_si_hybrid`.
- README: separate entries for the plane-wave and the on-site hybrid
  functionals.
- MPI: fixed the creation of a second communicator split from the same
  parent, which dropped the first one.
- Not yet available with hybrids: `GAMMASUPER=T`, the onsite hybrids
  (`!NTBO`) in the same run, B3LYP.

## 1.0.3 — 2026-11-21

- Onsite hybrids: the swap term of PBE-SL0r is now applied also at
  `a_x=0`. Before, it was skipped when the admixture was zero, which
  made the PBE-SL0r total energy jump between `a_x=0` and small `a_x`
  (MnO by 12 eV).
  Results of PBE-SL0r at `a_x=0` change. All other results are unchanged.
- Onsite hybrids with MPI: the onsite energy loop is split over the MPI
  tasks and the transformation to the tight-binding orbitals is cached
  per k-point. An 80-atom CaMnO₃ supercell with SCAN0r runs 1.5 times
  faster per iteration on 48 cores, with energies equal to within
  5×10⁻¹⁰ Ha.
- Diagnostic environment variable `VESPAW_DIAG_NOSWAP` (any nonempty
  value) omits the swap term.
- Installation: Open MPI transport settings for MPI runs on cluster
  nodes (`OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,sm`), see `doc/INSTALL.md`.
- Theory book: foundations, line search per mixer, certificates C1 and
  C2, L-BFGS, DFT+U, symmetry, dipole correction, relativistic setups and
  spin-orbit coupling, MPI and the full PAW force formula.
- The method paper is cited as arXiv:2611.20789. CI runs on macos-15.

## 1.0.2 — 2026-10-11

- Test suite: the runs behind Table I of the method paper (direct
  minimization for most systems, CG for Si with TSCAN, NiO with PBE+U
  and PBE-SL0r, and MgO, RMM-DIIS and CG for the water layer, friction
  dynamics for Al at 1000 K, direct minimization with symmetry) are part
  of the regression cases. They are marked `"optional"` because they take long;
  they run when named (`python3 testsuite/run.py si8_gamma:edft_var`) or
  with `VESPAW_REGRESSION_OPTIONAL=1`.
- The code and all results are unchanged from 1.0.1.

## 1.0.1 — 2026-10-11

First release archived on Zenodo, which assigns it a DOI. The code and
all results are unchanged from 1.0.0.

## 1.0.0 — 2026-10-11, first public release

VESPAW is derived from CP-PAW (see README). Compared with CP-PAW:

- Variational self-consistency: Hamiltonian minimization (HM), with the
  Kohn–Sham Hamiltonian as the variable (default `MIXER='VARIATIONAL'`),
  with Davidson, RMM-DIIS and CG eigensolvers; direct minimization (DM)
  over orbitals and occupations (`OPTIMIZER='EDFT'`).
- Exchange–correlation functionals checked against libxc and VASP;
  PBEsol, true PW91, SCAN and r²SCAN with orbital τ and spin-polarized
  correlation, SCAN-L; local hybrids PBE0r, PBE-SL0r, SCAN0r and r²SCAN0r.
- Meta-GGA PAW treatment: setups built with PBE, pseudized core τ in the
  plane-wave part, one-center τ checked against the kinetic energy;
  SCAN and r²SCAN band gaps agree with VASP within 0.06 eV.
- Density mixers (Pulay, Anderson): residual measured on the density
  cutoff sphere; convergence requires small residuals of the density and
  of the one-center density matrices and a small change of the energy.
- DFT+U, spin–orbit coupling, dipole correction, space-group symmetry.
- MPI for all new solvers and mixers.
- Structured report `<name>.prot` and output in eV/Å/GPa; results in
  HDF5; YAML input and a Python API.
- PAW setup library (`potentials/`), one-step installer (`install.sh`),
  regression test suite (`testsuite/`).
- L-BFGS geometry optimization: `!RDYN OPTIMIZER='LBFGS'` for the atoms,
  jointly with the unit cell (`!CELL MOVE=T`), or the cell alone
  (`!CELL OPTIMIZER='LBFGS'`). Safeguards against energy rises, bad
  curvature and too long steps; SCF tolerances tightened automatically
  near convergence. Validated against friction dynamics (`si_relax`).
- `!CELL STRESS=` (general external stress tensor) is available again,
  with `STRESS[GPA]=` and `P[GPA]=`; at equilibrium the printed stress
  equals P·1 + STRESS, also for Parrinello–Rahman dynamics.
- `!CELL FRIC` is optional (default 0) as documented.
