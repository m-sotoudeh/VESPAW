"""Optical spectra in the independent-particle approximation.

Reads the eigenstates that a VESPAW run writes with ``!CONTROL!HDF5OUT
READ=T WAVES=T !END`` (fixed occupations, serial, collinear spin, empty
bands from ``!OCCUPATIONS EMPTY=``) and evaluates

    eps2_ab(w) = (4 pi^2 / V) f sum_k w_k sum_vc  Re[r^a_cv r^b_cv*]  delta(w - w_cv)

with the dipole matrix elements r_cv = p_cv / (i w_cv) from the PAW
momentum p = -i nabla, plane-wave part plus one-center terms
<phi_i|nabla|phi_j> - <phi~_i|nabla|phi~_j>. The all-electron PAW
Hamiltonian is local, so p is the velocity operator (DFT+U and the
onsite hybrids add small nonlocal terms that are left out). A fallback
(method='overlap') takes |d . r_cv|^2 from overlaps of neighbouring
k-points, which saturate for large dipoles unless the mesh is fine. eps1 follows from
Kramers-Kronig, and the clamped-ion static constant from

    eps_inf_ab = delta_ab + (8 pi / V) f sum_k w_k sum_vc Re[r^a r^b*] / w_cv.

No local-field effects and no excitonic effects (independent particles,
like VASP LOPTICS): eps_inf is typically 5 to 10 % above the value with
local fields. The k mesh of the run is the integration mesh, so use a
dense one and enough empty bands.
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional, Union

import numpy as np

from .berry import Waves

HARTREE_EV = 27.211386245988
# mesh steps used for the tensor: b1, b2, b3, b1+b2, b1+b3, b2+b3 (indices into qdir)
_DIRS = (1, 2, 3, 4, 5, 6)


def _dyad_solver(waves: Waves) -> np.ndarray:
    """Matrix that maps |d_j . r|^2 for the six steps d_j to the six
    components (xx, yy, zz, xy, xz, yz) of Re[r r^H]."""
    rows = []
    for j in _DIRS:
        d = waves.step(j) @ waves.gbas
        d = d / np.linalg.norm(d)
        rows.append([d[0] ** 2, d[1] ** 2, d[2] ** 2, 2 * d[0] * d[1], 2 * d[0] * d[2],
                     2 * d[1] * d[2]])
    return np.linalg.inv(np.array(rows))


def transitions(waves: Waves, emax: Optional[float] = None, method: str = "auto"):
    """Transitions (weight, omega [Hartree], Re[r r^H] [bohr^2]). method
    'momentum' (r = p/(i omega), PAW momentum, default when the file has
    the one-center gradients) or 'overlap' (finite differences of
    neighbouring k-points, accurate only on fine meshes: the overlaps
    saturate for the large dipoles near the gap)."""
    if method == "auto":
        method = "momentum" if waves.nabla else "overlap"
    if method == "momentum":
        yield from _transitions_momentum(waves, emax)
    else:
        yield from _transitions_overlap(waves, emax)


def _transitions_momentum(waves: Waves, emax: Optional[float]):
    mesh = waves.mesh()
    nk = len(mesh)
    for kp in mesh:
        for isp in range(1, waves.nspin + 1):
            ik, _, _ = waves._locate(kp)
            nocc = waves.nocc(ik, isp)
            e0 = waves.eig[(ik, isp)] / HARTREE_EV
            p = waves.momentum(kp, isp)[:, nocc:, :nocc]            # (3, nc, nv)
            omega = e0[nocc:, None] - e0[None, :nocc]
            sel = omega > 1e-6
            if emax is not None:
                sel &= omega < emax / HARTREE_EV
            for c, v in zip(*np.nonzero(sel)):
                r = p[:, c, v] / omega[c, v]
                yield 1.0 / nk, omega[c, v], np.real(np.outer(r, r.conj()))


def _transitions_overlap(waves: Waves, emax: Optional[float] = None):
    """Yields (weight, omega [Hartree], T) for every k-point of the full
    mesh, spin, valence band v and conduction band c, with T the 3x3 tensor
    Re[r_cv r_cv^H] in bohr^2. `emax` (eV) limits the transition energy."""
    solve = _dyad_solver(waves)
    mesh = waves.mesh()
    nk = len(mesh)
    for kp in mesh:
        for isp in range(1, waves.nspin + 1):
            ik, _, _ = waves._locate(kp)
            nocc = waves.nocc(ik, isp)
            e0 = waves.eig[(ik, isp)] / HARTREE_EV
            s0 = waves.state(kp, isp, occupied=False)
            quad = []
            for j in _DIRS:
                dk = waves.step(j)
                dlen2 = float(np.sum((dk @ waves.gbas) ** 2))
                acc = 0.0
                for sgn in (1, -1):
                    s1 = waves.state(kp + sgn * dk, isp, occupied=False)
                    m = waves.overlap(s0, s1, j, sgn)          # <u_ck|u_n,k+-d>
                    acc = acc + np.abs(m[nocc:, :nocc]) ** 2    # c at k, v at k+-d
                quad.append(acc / (2.0 * dlen2))
            quad = np.array(quad)                               # (6, nc, nv)
            comp = np.tensordot(solve, quad, axes=(1, 0))       # (6, nc, nv)
            omega = e0[nocc:, None] - e0[None, :nocc]
            sel = omega > 1e-6
            if emax is not None:
                sel &= omega < emax / HARTREE_EV
            for c, v in zip(*np.nonzero(sel)):
                xx, yy, zz, xy, xz, yz = comp[:, c, v]
                t = np.array([[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]])
                yield 1.0 / nk, omega[c, v], t


def dielectric(path: Union[str, Path], omega_max: float = 20.0, n_omega: int = 2001,
               broadening: float = 0.1, emax: Optional[float] = None,
               method: str = "auto") -> dict:
    """Independent-particle dielectric tensor of the run that wrote `path`.

    omega_max, broadening (Gaussian standard deviation) and emax in eV.
    Returns the frequency grid (eV), eps2 and eps1 (n_omega, 3, 3), the
    clamped-ion static tensor eps_inf (3, 3, without broadening) and the
    absorption coefficient alpha (1/cm, from the trace/3)."""
    w = Waves.read(path)
    if any(v is None for v in w.eig.values()):
        raise ValueError("the file has no eigenvalues: rebuild VESPAW (dump with eig)")
    vol = w.volume
    f = w.occupation()
    grid = np.linspace(0.0, omega_max, n_omega) / HARTREE_EV
    sig = broadening / HARTREE_EV
    eps2 = np.zeros((n_omega, 3, 3))
    einf = np.eye(3)
    pref = 4.0 * np.pi ** 2 / vol * f
    for wt, om, t in transitions(w, emax, method):
        g = np.exp(-0.5 * ((grid - om) / sig) ** 2) / (sig * np.sqrt(2 * np.pi))
        g -= np.exp(-0.5 * ((grid + om) / sig) ** 2) / (sig * np.sqrt(2 * np.pi))
        eps2 += pref * wt * g[:, None, None] * t[None]
        einf += 8.0 * np.pi / vol * f * wt * t / om
    eps1 = _kramers_kronig(grid, eps2)
    ev = grid * HARTREE_EV
    # absorption coefficient alpha = 2 omega kappa / c from the isotropic average
    e1 = np.trace(eps1, axis1=1, axis2=2) / 3
    e2 = np.trace(eps2, axis1=1, axis2=2) / 3
    kappa = np.sqrt(np.maximum(0.5 * (np.sqrt(e1 ** 2 + e2 ** 2) - e1), 0.0))
    c_au = 137.035999084
    alpha = 2 * grid * kappa / c_au / 0.529177210903e-8      # 1/cm
    return dict(omega=ev, eps2=eps2, eps1=eps1, eps_inf=einf, alpha=alpha,
                broadening=broadening)


def _kramers_kronig(grid: np.ndarray, eps2: np.ndarray) -> np.ndarray:
    """eps1(w) = 1 + (2/pi) P int w' eps2(w') / (w'^2 - w^2) dw' on a
    uniform grid starting at 0 (the singular point is skipped)."""
    dw = grid[1] - grid[0]
    eps1 = np.zeros_like(eps2)
    wp = grid[:, None, None]
    for i, w0 in enumerate(grid):
        den = grid ** 2 - w0 ** 2
        den[i] = np.inf
        eps1[i] = (2 / np.pi) * dw * np.sum(wp * eps2 / den[:, None, None], axis=0)
    eps1 += np.eye(3)[None]
    return eps1


def write_spectrum(result: dict, path: Union[str, Path]) -> None:
    """Writes omega, eps1, eps2 (trace/3) and alpha as columns."""
    e1 = np.trace(result["eps1"], axis1=1, axis2=2) / 3
    e2 = np.trace(result["eps2"], axis1=1, axis2=2) / 3
    np.savetxt(path, np.column_stack([result["omega"], e1, e2, result["alpha"]]),
               header="omega[eV]  eps1  eps2  alpha[1/cm]  (trace/3, independent particles)")
