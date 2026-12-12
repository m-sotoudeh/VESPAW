"""Unit tests for vespaw.berry and vespaw.optics bookkeeping (no VESPAW run).

A one-band model with plane-wave coefficients and no PAW atoms checks the
mesh handling: states at -k are complex conjugates, states at k+T are the
same Bloch function with shifted G, the overlap of a state with itself is
its norm, and a change of
gauge (a phase on every state) does not change the Berry phase.
"""
import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from vespaw import berry  # noqa: E402
from vespaw.berry import Waves, _State  # noqa: E402


def _model(nk=4, vol=10.0, seed=0):
    """Two bands on a 1D-like nk x 1 x 1 mesh reduced by time inversion,
    random normalized coefficients on a small G set, no atoms."""
    rng = np.random.default_rng(seed)
    igv = np.array([[i, j, k] for i in range(-2, 3) for j in range(-1, 2) for k in range(-1, 2)])
    xk, states, occ, eig = {}, {}, {}, {}
    # time-inversion reduced mesh 0, 1/4, 2/4 (= -2/4 mod 1)
    for ik, k in enumerate([0.0, 0.25, 0.5], start=1):
        c = rng.normal(size=(2, len(igv))) + 1j * rng.normal(size=(2, len(igv)))
        q, _ = np.linalg.qr(c.T)
        c = q.T / np.sqrt(vol)          # orthonormal with the volume factor
        xk[ik] = np.array([k, 0.0, 0.0])
        states[(ik, 1)] = _State(igv, c, np.zeros((2, 0), complex))
        occ[(ik, 1)] = np.array([2.0, 0.0]) / nk
        eig[(ik, 1)] = np.array([-1.0, 1.0])
    rbas = np.diag([vol, 1.0, 1.0])
    gbas = 2 * np.pi * np.linalg.inv(rbas).T
    return Waves(rbas=rbas, gbas=gbas, nkdiv=np.array([nk, 1, 1]), shift=np.zeros(3, int),
                 nspin=1, positions=np.zeros((0, 3)), species=np.zeros(0, int),
                 zv=np.zeros(0), qmat={}, do={}, xk=xk, states=states, occ=occ, eig=eig)


class TestMesh(unittest.TestCase):
    def setUp(self):
        self.w = _model()

    def test_locate(self):
        ik, s, t = self.w._locate(np.array([0.75, 0, 0]))     # = -0.25 + 1
        self.assertEqual((ik, s), (2, -1))
        self.assertEqual(t.tolist(), [1, 0, 0])
        ik, s, t = self.w._locate(np.array([1.25, 0, 0]))     # = 0.25 + 1
        self.assertEqual((ik, s), (2, 1))
        self.assertEqual(t.tolist(), [1, 0, 0])

    def test_minus_k_and_shift(self):
        a = self.w.state(np.array([0.25, 0, 0]), 1, occupied=False)
        b = self.w.state(np.array([-0.25, 0, 0]), 1, occupied=False)
        np.testing.assert_array_equal(b.igvec, -a.igvec)
        np.testing.assert_allclose(b.coef, a.coef.conj())
        c = self.w.state(np.array([1.25, 0, 0]), 1, occupied=False)
        np.testing.assert_array_equal(c.igvec, a.igvec - [1, 0, 0])

    def test_norm_and_occupied(self):
        self.assertLess(self.w.check_orthonormal(), 1e-12)
        self.assertEqual(self.w.nocc(1, 1), 1)
        self.assertEqual(self.w.state(np.zeros(3), 1).coef.shape[0], 1)
        self.assertEqual(self.w.occupation(), 2.0)

    def test_overlap_wraps(self):
        # <u_k|u_{k+1}> with u_{k+b} = e^{-ibr} u_k is the overlap of u_k with
        # itself shifted by one G: equal to the direct sum with G -> G+b
        a = self.w.state(np.array([0.0, 0, 0]), 1, occupied=False)
        b = self.w.state(np.array([1.0, 0, 0]), 1, occupied=False)
        m = self.w.overlap(a, b, 1)
        key = {tuple(g): i for i, g in enumerate(a.igvec)}
        ref = np.zeros((2, 2), complex)
        for i, g in enumerate(a.igvec):
            j = key.get(tuple(g + [1, 0, 0]))
            if j is not None:
                ref += np.outer(a.coef[:, i].conj(), a.coef[:, j])
        np.testing.assert_allclose(m, self.w.volume * ref, atol=1e-12)


class TestPlaneWaveBand(unittest.TestCase):
    def test_gauge_invariance(self):
        # a random phase on every stored state leaves the Berry phase unchanged
        w = _model(seed=3)
        ref, _ = w.berry_phases()
        rng = np.random.default_rng(7)
        for key, s in w.states.items():
            ph = np.exp(1j * rng.uniform(0, 2 * np.pi, size=(2, 1)))
            w.states[key] = _State(s.igvec, s.coef * ph, s.proj)
        new, _ = w.berry_phases()
        self.assertAlmostEqual(float(np.angle(np.exp(1j * (new[0] - ref[0])))), 0.0, places=10)

    def test_born_fd_removes_quantum(self):
        # a phase jump of 2 pi between + and - displacement is no charge
        vol = 10.0
        base = dict(P_ion=np.zeros(3), occupation=2.0, volume=vol,
                    quantum=2.0 * np.eye(3) / vol)
        pp = dict(base, phase=np.array([np.pi - 0.01, 0, 0]))
        pm = dict(base, phase=np.array([-np.pi + 0.01, 0, 0]))
        z = berry.born_charges_fd([pp] * 3, [pm] * 3, 0.1, vol)
        # the phase difference is -0.02, not 2 pi - 0.02
        self.assertAlmostEqual(z[0, 0], 2.0 * 0.02 / (2 * np.pi) * 1.0 / (2 * 0.1), places=10)


class TestNac(unittest.TestCase):
    def test_mapping_to_primitive(self):
        try:
            from ase.build import bulk
            from phonopy import Phonopy
        except ImportError:
            self.skipTest("phonopy or ase missing")
        from vespaw.phonons import nac_params, to_phonopy_atoms
        # conventional rocksalt cell (8 atoms) with the fcc primitive cell (2)
        at = bulk("MgO", "rocksalt", a=4.2, cubic=True)
        ph = Phonopy(to_phonopy_atoms(at), supercell_matrix=np.eye(3, dtype=int),
                     primitive_matrix="auto")
        z = np.array([np.eye(3) * (2.0 if s == "Mg" else -2.0) for s in at.get_chemical_symbols()])
        nac = nac_params(ph, z, 3.0 * np.eye(3))
        self.assertEqual(nac["born"].shape, (2, 3, 3))
        sym = [ph.primitive.symbols[i] for i in range(2)]
        for i, s in enumerate(sym):
            self.assertAlmostEqual(nac["born"][i, 0, 0], 2.0 if s == "Mg" else -2.0)


if __name__ == "__main__":
    unittest.main()
