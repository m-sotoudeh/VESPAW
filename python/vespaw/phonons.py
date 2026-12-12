"""Phonons with phonopy and phono3py, forces from VESPAW.

Finite displacements: phonopy (harmonic force constants, band structure,
DOS, thermal properties) and phono3py (third-order force constants,
lattice thermal conductivity) generate the displaced supercells, VESPAW
computes their forces through the ASE calculator, and the force
constants are produced and saved in phonopy's own files
(phonopy_params.yaml, phono3py_params.yaml). These files are read by the
phonopy and phono3py command-line tools and Python APIs for everything
after the forces.

All displaced supercells of one supercell size share one VESPAW process
(socket driver): every SCF starts from the wave functions of the previous
displacement. The forces of the undisplaced supercell are subtracted from
those of the displaced ones (``subtract_residual``), which removes the
egg-box and convergence residue common to all of them.

Choose the k-point mesh of the calculator for the supercell, not for the
unit cell (``supercell_kpts`` gives the mesh of the same density), and
converge the SCF tightly: the defaults of vespaw.calculator.Vespaw
(ediff 1e-7 eV, mixtol 1e-10) are meant for forces. The stress is not
needed: ``Vespaw(stress=False)`` saves its cost.

Example
-------
>>> import numpy as np
>>> from ase.build import bulk
>>> from vespaw.calculator import Vespaw
>>> from vespaw.phonons import run_phonopy, supercell_kpts
>>> si = bulk("Si", "diamond", a=5.469)
>>> sc = [[-1, 1, 1], [1, -1, 1], [1, 1, -1]]          # conventional cell
>>> with Vespaw(xc="PBE", cutoff=30, kpts=supercell_kpts((8, 8, 8), sc),
...             stress=False, directory="si_ph") as calc:
...     ph = run_phonopy(si, calc, supercell_matrix=2 * np.array(sc))
>>> ph.run_mesh([20, 20, 20]); ph.run_thermal_properties()
"""
from __future__ import annotations

from typing import Optional, Sequence

import numpy as np

__all__ = ["run_phonopy", "run_phono3py", "supercell_kpts",
           "to_phonopy_atoms", "to_ase_atoms"]


def to_phonopy_atoms(atoms):
    from phonopy.structure.atoms import PhonopyAtoms
    return PhonopyAtoms(symbols=atoms.get_chemical_symbols(),
                        cell=atoms.cell.array,
                        scaled_positions=atoms.get_scaled_positions(),
                        masses=atoms.get_masses())


def to_ase_atoms(cell):
    from ase import Atoms
    return Atoms(symbols=cell.symbols, cell=cell.cell,
                 scaled_positions=cell.scaled_positions, pbc=True)


def supercell_kpts(kpts_unit: Sequence[int], supercell_matrix) -> tuple:
    """The k-point mesh of the supercell with (at least) the density of
    the unit-cell mesh kpts_unit. Exact for diagonal supercell matrices,
    for others it uses the lengths of the supercell vectors."""
    sm = np.asarray(supercell_matrix)
    if sm.ndim == 1:
        sm = np.diag(sm)
    if np.count_nonzero(sm - np.diag(np.diag(sm))) == 0:
        n = np.abs(np.diag(sm))
    else:
        n = np.linalg.norm(sm, axis=1)
    return tuple(int(max(1, np.ceil(k / m - 1e-8))) for k, m in zip(kpts_unit, n))


def _forces(calc, perfect, displaced, subtract_residual, label):
    """Forces (and energies) of a list of PhonopyAtoms; None entries
    (pairs beyond a cutoff in phono3py) get zero forces."""
    f0 = None
    if subtract_residual:
        a = to_ase_atoms(perfect)
        a.calc = calc
        f0 = a.get_forces()
        e0 = a.get_potential_energy()
        print(f"{label}: perfect supercell, max residual force "
              f"{np.abs(f0).max():.2e} eV/A, E = {e0:.8f} eV", flush=True)
    forces, energies = [], []
    todo = [i for i, c in enumerate(displaced) if c is not None]
    for n, i in enumerate(todo):
        a = to_ase_atoms(displaced[i])
        a.calc = calc
        f = a.get_forces()
        energies.append(a.get_potential_energy())
        if getattr(calc, "results", {}).get("converged") is False:
            raise RuntimeError(f"{label}: SCF of displacement {i + 1} did not converge")
        forces.append((i, f - f0 if f0 is not None else f))
        print(f"{label}: displacement {n + 1}/{len(todo)}", flush=True)
    out = np.zeros((len(displaced), len(perfect), 3))
    for i, f in forces:
        out[i] = f
    return out, np.array(energies)


def nac_params(ph, born, epsilon) -> dict:
    """phonopy's non-analytical correction parameters from Born effective
    charges of the atoms of the unit cell (nat, 3, 3), e.g. ``Z_asr`` of
    :func:`vespaw.berry.born_charges`, and the electronic dielectric tensor
    (3, 3), e.g. ``eps_inf`` of :func:`vespaw.optics.dielectric`. The
    charges are mapped to the primitive cell of `ph`. Units: forces in
    eV/Angstrom and lengths in Angstrom (phonopy's default factor)."""
    import numpy as np
    born = np.asarray(born, float)
    sc = ph.supercell
    unit_index = [int(sc.u2u_map[sc.s2u_map[i]]) for i in ph.primitive.p2s_map]
    return {"born": born[unit_index], "dielectric": np.asarray(epsilon, float)}


def run_phonopy(atoms, calc, supercell_matrix, primitive_matrix="auto",
                distance: float = 0.01, is_plusminus="auto",
                subtract_residual: bool = True, symprec: float = 1e-5,
                save: Optional[str] = "phonopy_params.yaml",
                born=None, epsilon=None):
    """Harmonic force constants by finite displacements. Returns the
    Phonopy object with forces and force constants, saved to `save`.
    With `born` (Born charges of the unit-cell atoms, (nat, 3, 3)) and
    `epsilon` (3, 3) the non-analytical correction for polar crystals
    (LO-TO splitting) is set and saved as well, see :func:`nac_params`."""
    from phonopy import Phonopy
    ph = Phonopy(to_phonopy_atoms(atoms), supercell_matrix=supercell_matrix,
                 primitive_matrix=primitive_matrix, symprec=symprec)
    if born is not None:
        if epsilon is None:
            raise ValueError("the non-analytical correction needs both born and epsilon")
        ph.nac_params = nac_params(ph, born, epsilon)
    ph.generate_displacements(distance=distance, is_plusminus=is_plusminus)
    forces, energies = _forces(calc, ph.supercell, ph.supercells_with_displacements,
                               subtract_residual, "phonopy")
    ph.forces = forces
    ph.supercell_energies = energies
    ph.produce_force_constants()
    ph.symmetrize_force_constants()
    if save:
        ph.save(save, settings={"force_constants": True})
    return ph


def run_phono3py(atoms, calc, supercell_matrix, phonon_supercell_matrix=None,
                 phonon_calc=None, primitive_matrix="auto",
                 distance: float = 0.03, cutoff_pair_distance: Optional[float] = None,
                 subtract_residual: bool = True, symprec: float = 1e-5,
                 save: Optional[str] = "phono3py_params.yaml"):
    """Third- and second-order force constants by finite displacements.

    With phonon_supercell_matrix the harmonic force constants come from a
    separate (usually larger) supercell, computed with phonon_calc (default
    calc, which then restarts VESPAW for the other atom count: give it a
    k-point mesh that suits both or pass phonon_calc). cutoff_pair_distance
    (Angstrom) skips the pairs of displacements farther apart. Returns the
    Phono3py object with fc2 and fc3, saved to `save`."""
    from phono3py import Phono3py
    ph3 = Phono3py(to_phonopy_atoms(atoms), supercell_matrix=supercell_matrix,
                   primitive_matrix=primitive_matrix,
                   phonon_supercell_matrix=phonon_supercell_matrix, symprec=symprec)
    ph3.generate_displacements(distance=distance,
                               cutoff_pair_distance=cutoff_pair_distance)
    forces, energies = _forces(calc, ph3.supercell, ph3.supercells_with_displacements,
                               subtract_residual, "phono3py fc3")
    ph3.forces = forces
    if phonon_supercell_matrix is not None:
        ph3.generate_fc2_displacements(distance=distance)
        pforces, _ = _forces(phonon_calc or calc, ph3.phonon_supercell,
                             ph3.phonon_supercells_with_displacements,
                             subtract_residual, "phono3py fc2")
        ph3.phonon_forces = pforces
    ph3.produce_fc3()
    ph3.produce_fc2()
    if save:
        ph3.save(save)
    return ph3
