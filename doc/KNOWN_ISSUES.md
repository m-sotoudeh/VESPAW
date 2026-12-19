# Known issues

Open problems and limitations of the current version, with workarounds
where they exist. Please report anything not listed here as an issue.

HM: Hamiltonian minimization, the default variational SCF
(`MIXER='VARIATIONAL'`); DM: direct minimization over orbitals and
occupations (`OPTIMIZER='EDFT' MIXER='VARIATIONAL'`).

## Correctness and robustness

- **Cells with large vacuum.** The variational optimizer realigns the
  potential gauge and fixes the potential in empty space, which makes
  slabs and molecules converge. A residual floor from the gradient-
  corrected XC potential in the density tail remains: for a water layer
  in an 18 Å cell (`h2o_dipole`) HM stops 0.7 meV above friction
  dynamics with Davidson and about 6 meV above with RMM-DIIS or CG;
  DM agrees with friction dynamics within 16 µeV. If a molecule or slab stalls, a softer Kerker
  filter (`MIXG0SQ=0.1`) helps; for µHa accuracy, finish with
  `OPTIMIZER='MD'`. The same floor, about 10⁻⁵ H and different from
  geometry to geometry, stops an L-BFGS relaxation of a molecule near
  0.05 eV/Å (H2O in a 10 Å box); relax molecules and slabs with
  `MIXER='PULAY'` (H2O then converges to 0.004 eV/Å in 7 geometries).
- **L-BFGS limitations.** `!RDYN OPTIMIZER='LBFGS'` supports frozen
  atoms (`!CONSTRAINTS !FREEZE`) but refuses other constraints. The
  history is kept in the restart file only if the reference cell and the
  set of variables are unchanged. A relaxed cell keeps
  the plane-wave basis of the starting cell (Pulay stress); take the
  final energy from a static run at the relaxed cell.
- **Large cells from random wave functions.** Si with 216 atoms at Γ
  (Davidson, `GAMMASUPER=T`) now converges from random orbitals in 33
  iterations. In October 2026 HM stalled or failed there. The cold start
  from atomic orbitals (`!PSIDYN STARTWAVE='ATOMIC'`) starts 56 H lower,
  with a five times smaller potential residual, and converges to the same
  energy in 27 iterations. If a large cell still stalls from random
  orbitals, use the atomic start or a few steps of friction dynamics.
- **Orbital-dependent hybrids in large magnetic cells.** The onsite
  exact-exchange operator is built from the current orbitals and is not
  a variable of HM. For MgMn2O4 (56 atoms, PBE0r) the energy of a
  Hamiltonian then depends on how well the eigenstates are converged,
  and the line search cycles (half of all trial steps rejected, no
  convergence in 300 steps). Keeping the orbitals of the best point
  (`VESPAW_VARMIX_BESTPSI=1`) lowers the energy but does not remove the
  cycle. CaMnO3-δ and NiO converge normally.
- **Symmetry with dense k meshes.** fcc Al with 12³ k-points and
  `SYMMETRY=T` converges to the right energy but needs 69 instead of 17
  iterations (23 rejected steps). The 8³ case of the suite is unaffected.
  The rejected trial points have a small potential residual but an energy
  well above the minimum, so some quantity that the residual does not
  measure is not yet converged there. More Davidson sweeps per step do
  not change this.
- **PBE-SL0r ghost states at unphysical densities.** Far from
  self-consistency, the one-center SCAN-L double counting can produce
  deep spurious eigenstates (−70 to −100 eV). Start PBE-SL0r from a
  converged PBE or PBE0r restart.
- **Cold-started antiferromagnets.** Without a symmetry-breaking seed,
  NiO can converge to the wrong spin order, and with some Ni setups to a
  state below the physical minimum. Seed the spin order with an orbital
  potential (`!ORBPOT`, then `!ORBPOT_OFF`), as in `testsuite/nio_afm`.
- **Delocalized meta-GGA (`TSCANDELOC=T`).** Cold starts can become
  numerically unstable. Start from a converged PBE restart (restart
  files are exchangeable in both directions). Forces are sensitive to the
  real-space grid: for MgO the r²SCAN force differs from a finite
  difference by 1.6 % at 30 Ry and by 0.3 % at 45 Ry (SCAN more), while
  the stress agrees within 0.01 %. Use a higher cutoff for relaxations.
- **`GAMMASUPER=T` with plane-wave hybrids.** The half-sphere storage
  is not yet implemented in the Fock exchange; `!FOCK` refuses it. The
  standard Γ-point storage works with hybrids.
- **Bit-level reproducibility.** Repeated runs can differ by ~3×10⁻¹⁰ H
  (vectorization order). Compare results with a tolerance, not bitwise.

## PAW setup library (`potentials`)

`potentials/RECOMMENDED.txt` names one setup per element. The recommended
setups are benchmarked against the all-electron equations of state of the
ACWF verification study (fcc and bcc crystals, PBE), with the results in
`potentials/AUDIT.md`. Of the 105 elements, 42 are graded excellent or good,
35 fair and 12 poor, and 16 are not yet benchmarked.

- **Poor grades.** Ag, Ge, Hg, Sb, Se and Sn deviate by the same amount
  (within 0.25 %) when the same protocol is run with an independent PAW
  code and its own datasets, so their grade reflects the protocol
  (smearing, k-points) rather than the setup. The lanthanides Pm, Sm, Gd,
  Tb, Dy and Ho are up to 1.5 % off in volume.
- **Not yet benchmarked:** the 5d metals Hf, Ta, W, Re, Os, Ir and Pt,
  whose setups were replaced recently, the heavy actinides Bk to Lr, and
  Rf and Ha.
- A runtime check stops a calculation whose self-consistent state
  collapses into a ghost state of a setup (error `SCF-404`, see
  `ERRORS.md`) instead of returning a wrong energy.
- The full ACWF verification (four unaries and six oxides for every
  element) is in progress.

Validate a setup for your system before production use; the setups in
`testsuite/` are validated.

## Parallelization

- All SCF methods run under MPI (k-point and plane-wave parallelization):
  HM with DAV/RMM/CG, DM (`OPTIMIZER='EDFT' MIXER='VARIATIONAL'`)
  and the Pulay/Anderson density mixers. Only the older, non-variational
  EDFT prototype (`OPTIMIZER='EDFT'` with a density mixer) is serial only.
- With MPI, set `OMP_NUM_THREADS=1` and `OPENBLAS_NUM_THREADS=1`
  unless you deliberately combine MPI and threads.

## Performance

- **Γ-point half storage is opt-in.** At Γ, `!CONTROL!DFT GAMMASUPER=T`
  stores each real band on half of the plane-wave sphere (Si₆₄ 1.7 times
  faster). It is not the default, and the plane-wave hybrids (`!FOCK`)
  do not support it yet. Per SCF iteration VESPAW is still slower than
  mature plane-wave codes for comparable systems.
- **DM is slower than HM** for large or antiferromagnetic cells
  (64-atom Si: 303 vs 20 iterations). Prefer HM there.

## Design limitations

- **RMM-DIIS needs a warm start.** Started from random orbitals it
  converges to wrong eigenstates, as residual minimization does in
  general. The first `RMMDELAY=8` steps therefore use Davidson; set
  `RMMDELAY=0` only when restarting from converged orbitals.
- **Density-mixed energies are not upper bounds.** With
  `MIXER='PULAY'` or `'ANDERSON'` the printed energy belongs to the
  mixed density and can lie below the true minimum. Use the default
  variational mixer when energies must be compared at the µHa level.
- **Plane-wave hybrids: cost and setups.** Fock exchange costs about
  100 to 200 times a PBE step per SCF iteration (NiO and MnO, 36
  k-points), and the pair loop is parallel over MPI k-point groups, not
  over OpenMP threads: run hybrids with MPI. The hybrid shift of a
  localized d shell depends on the setup: with the HBS Ni setup the
  PBE0/HSE06 gap shift of NiO is 0.36 eV (9 %) smaller than with the VASP
  Ni POTCAR, although Si, C, MgO and MnO agree within 2 %. Start a
  hybrid from a converged PBE restart. `CDUAL` below 4 truncates the
  pair densities (a warning is printed).
