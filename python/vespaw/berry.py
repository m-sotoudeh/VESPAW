"""Berry-phase polarization from a VESPAW run.

The run writes its occupied eigenstates with ``!CONTROL!HDF5OUT READ=T
WAVES=T !END`` (serial runs with fixed occupations, collinear spin). This
module reads the ``/waves`` group of ``results.h5`` and evaluates the
modern theory of polarization (King-Smith and Vanderbilt, PRB 47, 1651
(1993)) with the PAW overlap of neighbouring k-points:

    M_mn(k, k+q) = <u_mk|u_nk+q>
                 = sum_G c*_mk(G) c_nk+q(G)
                   + sum_a exp(-i q.R_a) sum_ij <psi~_mk|p_i> Q^a_ij(q) <p_j|psi~_nk+q>

with Q^a_ij(q) = <phi_i|e^{-iq.r}|phi_j> - <phi~_i|e^{-iq.r}|phi~_j>,
computed by VESPAW for the steps q = b_j / N_j of the k mesh. The k mesh
is reduced by time inversion, the states at -k are the complex conjugates.

    phase(j) = - mean over strings along b_j of Im ln prod_l det M(k_l, k_l+1)
    P = (e/V) [ sum_a Z_a R_a - f sum_j phase(j)/(2 pi) R_j ]

f is the occupation of a band (2 without spin polarization, 1 per spin).
P is defined modulo the quantum f e R_j / V, so only differences of P
along a continuous path (or between small displacements) are physical.
Born effective charges follow from such differences, see
:func:`born_charges_fd`.
"""
from __future__ import annotations

import itertools
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple, Union

import numpy as np

E_BOHR2_TO_C_M2 = 57.21476575   # 1 e/bohr^2 in C/m^2


@dataclass
class _State:
    igvec: np.ndarray    # (ngl, 3) int
    coef: np.ndarray     # (nb, ngl) complex
    proj: np.ndarray     # (nb, npro) complex


@dataclass
class Waves:
    """Content of the /waves group of results.h5."""
    rbas: np.ndarray            # (3, 3) bohr, row j = lattice vector j
    gbas: np.ndarray            # (3, 3) 1/bohr, row j = reciprocal vector j
    nkdiv: np.ndarray           # (3,)
    shift: np.ndarray           # (3,)
    nspin: int
    positions: np.ndarray       # (nat, 3) bohr, internal order
    species: np.ndarray         # (nat,) 1-based
    zv: np.ndarray              # (nat,)
    qmat: Dict[int, Dict[int, np.ndarray]]   # species -> j (0..3) -> (lmnx, lmnx)
    do: Dict[int, np.ndarray]
    xk: Dict[int, np.ndarray]   # reduced k-point index (1-based) -> relative k
    states: Dict[Tuple[int, int], _State]    # (ik, ispin) -> occupied states
    occ: Dict[Tuple[int, int], np.ndarray]   # occupation times k weight
    eig: Dict[Tuple[int, int], Optional[np.ndarray]] = field(default_factory=dict)  # eV
    qdir: np.ndarray = field(default_factory=lambda: np.eye(3, dtype=int))  # (13, 3) mesh steps
    nabla: Dict[int, np.ndarray] = field(default_factory=dict)   # species -> (3, lmnx, lmnx)

    @property
    def volume(self) -> float:
        return abs(np.linalg.det(self.rbas))

    @classmethod
    def read(cls, path: Union[str, Path]) -> "Waves":
        import h5py
        with h5py.File(path, "r") as f:
            if "waves" not in f:
                raise ValueError(f"{path}: no /waves group, run with "
                                 "!CONTROL!HDF5OUT READ=T WAVES=T !END")
            w = f["waves"]
            nspin = int(np.ravel(w["nspin"])[0])
            at = w["atoms"]
            species = np.asarray(at["species"], int)
            qmat, do, nabla = {}, {}, {}
            for s in sorted(set(species.tolist())):
                g = w[f"species_{s}"]
                qmat[s] = {}
                for j in range(14):
                    if f"q_{j}" not in g:
                        break
                    a = np.asarray(g[f"q_{j}"])
                    qmat[s][j] = (a[..., 0] + 1j * a[..., 1]).T
                do[s] = np.asarray(g["do"]).T
                if "nabla" in g:     # (lmnx, lmnx, 3) -> nabla[s][a][i, j]
                    nabla[s] = np.transpose(np.asarray(g["nabla"]), (2, 1, 0))
            xk, states, occ, eig = {}, {}, {}, {}
            for name in w:
                if not name.startswith("k_"):
                    continue
                _, ik, _, isp = name.split("_")
                ik, isp = int(ik), int(isp)
                g = w[name]
                c = np.asarray(g["coef"])
                p = np.asarray(g["proj"])
                igv = np.asarray(g["igvec"], int)
                coef = c[..., 0] + 1j * c[..., 1]
                proj = p[..., 0] + 1j * p[..., 1]
                if int(np.ravel(g["tsuper"])[0]):
                    # half sphere of real functions: c(-G) = c(G)*
                    nz = np.any(igv != 0, axis=1)
                    igv = np.vstack([igv, -igv[nz]])
                    coef = np.hstack([coef, coef[:, nz].conj()])
                xk[ik] = np.asarray(g["xk"], float)
                states[(ik, isp)] = _State(igv, coef, proj)
                occ[(ik, isp)] = np.asarray(g["occ"], float)
                eig[(ik, isp)] = np.asarray(g["eig"], float) if "eig" in g else None
            qdir = (np.asarray(w["qdir"], int) if "qdir" in w
                    else np.eye(3, dtype=int))
            return cls(rbas=np.asarray(w["rbas"]), gbas=np.asarray(w["gbas"]), qdir=qdir,
                       nkdiv=np.asarray(w["nkdiv"], int), shift=np.asarray(w["shift"], int),
                       nspin=nspin, positions=np.asarray(at["positions"]),
                       species=species, zv=np.asarray(at["zv"], float),
                       qmat=qmat, do=do, nabla=nabla, xk=xk, states=states, occ=occ, eig=eig)

    # ------------------------------------------------------------------
    def _proj_slices(self) -> List[slice]:
        out, i0 = [], 0
        for s in self.species:
            n = self.qmat[int(s)][0].shape[0]
            out.append(slice(i0, i0 + n))
            i0 += n
        return out

    def _locate(self, kappa: np.ndarray) -> Tuple[int, int, np.ndarray]:
        """(ik, sign, T) with kappa = sign * xk[ik] + T, T integer."""
        for ik, k in self.xk.items():
            for sgn in (1, -1):
                t = kappa - sgn * k
                if np.allclose(t, np.round(t), atol=1e-6):
                    return ik, sgn, np.round(t).astype(int)
        raise ValueError(f"k-point {kappa} is not on the mesh (symmetry-reduced "
                         "meshes are not supported, use SYMMETRY=F)")

    def nocc(self, ik: int, ispin: int) -> int:
        """Number of occupied bands (insulator: occupations above half)."""
        o = self.occ[(ik, ispin)]
        return int((o > 0.5 * o.max()).sum())

    def state(self, kappa: np.ndarray, ispin: int, occupied: bool = True) -> _State:
        """States at an arbitrary mesh point kappa (relative), by default
        only the occupied ones."""
        ik, sgn, t = self._locate(kappa)
        s = self.states[(ik, ispin)]
        if occupied:
            n = self.nocc(ik, ispin)
            s = _State(s.igvec, s.coef[:n], s.proj[:n])
        if sgn == 1:
            igv, coef, proj = s.igvec, s.coef, s.proj
        else:                       # psi_{-k} = psi_k^*
            igv, coef, proj = -s.igvec, s.coef.conj(), s.proj.conj()
        # psi_{k+T} = psi_k, so u_{k+T}(G) = u_k(G+T)
        return _State(igv - t[None, :], coef, proj)

    def step(self, j: int) -> np.ndarray:
        """Mesh step j (1..13) in relative coordinates (j = 0: zero)."""
        if j == 0:
            return np.zeros(3)
        return self.qdir[j - 1] / self.nkdiv

    def overlap(self, s1: _State, s2: _State, j: int, sign: int = 1) -> np.ndarray:
        """M_mn = <u_m(k)|u_n(k + sign*step_j)>, step_j = sum_i qdir[j-1][i] b_i/N_i
        (j = 0: q = 0). s2 must be the state at k + sign*step_j."""
        key = lambda g: (g[:, 0] + 512) * 1048576 + (g[:, 1] + 512) * 1024 + (g[:, 2] + 512)
        _, i1, i2 = np.intersect1d(key(s1.igvec), key(s2.igvec), assume_unique=True,
                                   return_indices=True)
        # psi(r) = sum_G c(G) exp(i(k+G)r), so the plane-wave part carries V
        m = self.volume * (s1.coef[:, i1].conj() @ s2.coef[:, i2].T)
        q = sign * self.step(j) @ self.gbas
        for a, sl in enumerate(self._proj_slices()):
            qa = self.qmat[int(self.species[a])][j]
            if sign < 0:   # Q(-q) = Q(q)^H for a Hermitian operator pair
                qa = qa.conj().T
            ph = np.exp(-1j * q @ self.positions[a])
            m += ph * (s1.proj[:, sl].conj() @ qa @ s2.proj[:, sl].T)
        return m

    def momentum(self, kappa: np.ndarray, ispin: int) -> np.ndarray:
        """Momentum matrix elements p_mn = <psi_m|-i nabla|psi_n> (3, nb, nb)
        of all bands at the mesh point kappa, with the PAW one-center terms
        (a.u.). The all-electron Hamiltonian of PAW is local, so this is
        the velocity operator (without DFT+U or hybrid corrections)."""
        if not self.nabla:
            raise ValueError("the file has no one-center gradients (rebuild VESPAW)")
        s = self.state(kappa, ispin, occupied=False)
        kc = kappa @ self.gbas                                  # Cartesian k
        kg = kc[None, :] + s.igvec @ self.gbas                  # (ngl, 3)
        p = np.empty((3,) + (s.coef.shape[0],) * 2, complex)
        for a in range(3):
            p[a] = self.volume * ((s.coef.conj() * kg[None, :, a]) @ s.coef.T)
        for ia, sl in enumerate(self._proj_slices()):
            n = self.nabla[int(self.species[ia])]
            pr = s.proj[:, sl]
            for a in range(3):
                p[a] += -1j * (pr.conj() @ n[a] @ pr.T)
        return p

    def check_orthonormal(self) -> float:
        """max |<psi_m|psi_n> - delta_mn| over the stored k-points (PAW)."""
        err = 0.0
        for (ik, isp), s in self.states.items():
            m = self.overlap(s, s, 0)   # all bands, occupied and empty
            err = max(err, float(np.abs(m - np.eye(len(m))).max()))
        return err

    # ------------------------------------------------------------------
    def mesh(self) -> np.ndarray:
        """All points of the full k mesh (relative coordinates)."""
        n = self.nkdiv
        sh = 0.5 * self.shift / n
        pts = [np.array([i, j, k]) / n + sh for i, j, k in
               itertools.product(range(n[0]), range(n[1]), range(n[2]))]
        return np.array(pts)

    def berry_phases(self) -> Tuple[np.ndarray, Dict[int, np.ndarray]]:
        """Mean Berry phase per direction (summed over spins) and the
        phases of all strings. Phases are in radians, string phases are
        aligned to the first string of their direction."""
        n = self.nkdiv
        mesh = self.mesh()
        mean = np.zeros(3)
        strings: Dict[int, np.ndarray] = {}
        for j in range(3):
            # strings: points with the same components perpendicular to j
            seen, phases = set(), []
            for kp in mesh:
                perp = tuple(np.round(np.delete(kp, j) * 1e6).astype(int))
                if perp in seen:
                    continue
                seen.add(perp)
                tot = 0.0
                for isp in range(1, self.nspin + 1):
                    prod = 1.0 + 0j
                    for l in range(n[j]):
                        k1 = kp.copy(); k1[j] = kp[j] + l / n[j]
                        k2 = kp.copy(); k2[j] = kp[j] + (l + 1) / n[j]
                        m = self.overlap(self.state(k1, isp), self.state(k2, isp), j + 1)
                        prod *= np.linalg.det(m)
                        prod /= abs(prod)      # keep the product on the unit circle
                    tot += -np.angle(prod)
                phases.append(tot)
            ph = np.array(phases)
            ph = ph[0] + np.angle(np.exp(1j * (ph - ph[0])))   # align branches
            strings[j] = ph
            mean[j] = ph.mean()
        return mean, strings

    def occupation(self) -> float:
        """Electrons per occupied band: 2 without spin polarization, else 1
        (the stored occupations include the k-point weight)."""
        return 2.0 if self.nspin == 1 else 1.0

    def polarization(self) -> dict:
        """Polarization (e/bohr^2 and C/m^2), its ionic and electronic parts,
        the Berry phases and the polarization quantum per direction."""
        vol = self.volume
        phase, strings = self.berry_phases()
        f = self.occupation()
        p_ion = (self.zv[:, None] * self.positions).sum(0) / vol
        p_el = -f * (phase[:, None] / (2 * np.pi) * self.rbas).sum(0) / vol
        quantum = f * self.rbas / vol
        return dict(P=p_ion + p_el, P_ion=p_ion, P_el=p_el,
                    P_Cm2=(p_ion + p_el) * E_BOHR2_TO_C_M2,
                    phase=phase, string_phases=strings, quantum=quantum,
                    occupation=f, volume=vol)


def polarization(path: Union[str, Path]) -> dict:
    """Polarization of the run that wrote ``path`` (results.h5)."""
    return Waves.read(path).polarization()


def born_charges_fd(p_plus: Sequence[dict], p_minus: Sequence[dict], du: float,
                    volume: float) -> np.ndarray:
    """Z*_(alpha beta) = (V/e) dP_alpha/du_beta from central differences.
    p_plus[b] and p_minus[b] are :func:`polarization` results for the atom
    displaced by +du and -du (bohr) along Cartesian direction b. The
    electronic phase difference is brought back to (-pi, pi] per lattice
    direction, which removes the polarization quantum."""
    z = np.zeros((3, 3))
    for b in range(3):
        pp, pm = p_plus[b], p_minus[b]
        dphase = np.angle(np.exp(1j * (pp["phase"] - pm["phase"])))
        f = pp["occupation"]
        dp_el = -f * (dphase[:, None] / (2 * np.pi) * _rbas_from(pp)).sum(0) / volume
        dp_ion = pp["P_ion"] - pm["P_ion"]
        z[:, b] = (dp_el + dp_ion) * volume / (2 * du)
    return z


def _rbas_from(p: dict) -> np.ndarray:
    return p["quantum"] * p["volume"] / p["occupation"]


# ----------------------------------------------------------------------
# Born effective charges from displaced runs
# ----------------------------------------------------------------------
def _static_deck(calc, atoms, restart: Optional[Path]) -> Path:
    """Deck of one fixed-geometry run with the waves dump, built by the
    ASE calculator and stripped of its socket and cell blocks."""
    from .explore import _block_span, _set_block, _set_generic
    cntl = calc.write_input(atoms)
    text = cntl.read_text()
    span = _block_span(text, "CELL")
    if span is not None:
        text = text[:span[0]] + text[span[1]:]
    # fixed atoms (READ=F), positions from the structure file even when the
    # orbitals come from a restart file (START=T)
    text = _set_block(text, "RDYN", "READ=F START=T")
    text = _set_block(text, "HDF5OUT", "READ=T FILE='results.h5' WAVES=T")
    if restart is not None:
        import shutil
        shutil.copy(restart, cntl.with_suffix(".rstrt"))
        text = _set_generic(text, START="F")
    cntl.write_text(text)
    return cntl


def _run(calc, cntl: Path) -> None:
    import os
    import shlex
    import subprocess
    if calc.command is not None:
        argv = shlex.split(calc.command.format(cntl=cntl.name))
    else:
        argv = ["vespaw", cntl.name]
    with open(cntl.with_suffix(".out"), "w") as out:
        r = subprocess.run(argv, cwd=cntl.parent, stdout=out, stderr=subprocess.STDOUT)
    if r.returncode != 0:
        raise RuntimeError(f"VESPAW failed in {cntl.parent} (see {cntl.with_suffix('.out')})")
    if not (cntl.parent / "results.h5").exists():
        raise RuntimeError(f"no results.h5 in {cntl.parent}")


def born_charges(atoms, directory: Union[str, Path] = "born", displacement: float = 0.01,
                 indices: Optional[Sequence[int]] = None, **calc_kwargs) -> dict:
    """Born effective charges Z*_(alpha beta) (units of e) of `atoms` from
    the Berry-phase polarization of displaced structures.

    Every atom in `indices` (default all) is displaced by +-`displacement`
    Angstrom along x, y and z, each run restarting from the orbitals of
    the undisplaced structure. `calc_kwargs` go to
    :class:`vespaw.calculator.Vespaw` (xc, cutoff, kpts, ...). The k mesh
    must not be reduced by space-group symmetry, and the runs are serial.

    Returns a dict with ``Z`` (nat, 3, 3) for the computed atoms (zero for
    the others), ``Z_asr`` with the acoustic sum rule imposed (the mean
    over all atoms subtracted, only when all atoms were computed),
    ``asr_error`` (the largest element of sum_a Z_a) and ``P0``, the
    polarization of the undisplaced structure.
    """
    from .calculator import Vespaw
    BOHR = 0.529177210903
    root = Path(directory)
    nat = len(atoms)
    indices = list(range(nat)) if indices is None else list(indices)
    calc0 = Vespaw(directory=str(root / "ref"), **calc_kwargs)
    cntl0 = _static_deck(calc0, atoms, None)
    if not (root / "ref" / "results.h5").exists():
        _run(calc0, cntl0)
    w0 = Waves.read(root / "ref" / "results.h5")
    p0 = w0.polarization()
    rst = cntl0.with_suffix(".rstrt")
    z = np.zeros((nat, 3, 3))
    du = displacement / BOHR
    for a in indices:
        pp, pm = [], []
        for b in range(3):
            res = []
            for sgn, lab in ((1, "p"), (-1, "m")):
                d = root / f"a{a}_{'xyz'[b]}{lab}"
                at = atoms.copy()
                at.positions[a, b] += sgn * displacement
                calc = Vespaw(directory=str(d), **calc_kwargs)
                if not (d / "results.h5").exists():
                    _run(calc, _static_deck(calc, at, rst))
                res.append(Waves.read(d / "results.h5").polarization())
            pp.append(res[0])
            pm.append(res[1])
        z[a] = born_charges_fd(pp, pm, du, w0.volume)
    out = dict(Z=z, P0=p0, indices=indices)
    if len(indices) == nat:
        s = z.sum(0)
        out["asr_error"] = float(np.abs(s).max())
        out["Z_asr"] = z - s[None] / nat
    return out
