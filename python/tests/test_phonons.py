"""Tests for vespaw.phonons (phonopy and phono3py with VESPAW forces).

Runs real VESPAW calculations (about half an hour on a laptop) and is
skipped unless ASE, phonopy and phono3py are installed and a VESPAW binary
is found ($VESPAW_BIN_DIR/vespaw_fast.x or `vespaw` on the PATH):

    VESPAW_BIN_DIR=bin/<arch> python -m unittest python/tests/test_phonons.py

No stored references: every check compares the phonopy/phono3py result
with the same quantity computed directly with VESPAW.

* phonopy: the Gamma-point optical frequency of Si from the force
  constants of a 2x2x2 supercell (k mesh 2x2x2) must equal the one of a
  frozen phonon in the primitive cell (k mesh 4x4x4, the same k points
  unfolded), from central differences of the force.
* phono3py: one diagonal element of the third-order force constants must
  equal the second difference of the forces in the supercell,
  Phi_ab,ab,cg = -(F_cg(+u) + F_cg(-u) - 2 F_cg(0)) / u^2.
* the frames written by Vespaw(dataset=...) export to extxyz and DeePMD.
"""
import os
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "python"))

try:
    from ase.build import bulk
    import phonopy  # noqa: F401
    import phono3py  # noqa: F401
    HAVE_LIBS = True
except ImportError:
    HAVE_LIBS = False

VASP_TO_THZ = 15.633302  # sqrt(eV/(Angstrom^2 amu)) / (2 pi) in THz


def _command():
    bindir = os.environ.get("VESPAW_BIN_DIR")
    if bindir and (Path(bindir) / "vespaw_fast.x").exists():
        return str(Path(bindir) / "vespaw_fast.x") + " {cntl}"
    if shutil.which("vespaw"):
        return "vespaw {cntl}"
    return None


@unittest.skipUnless(HAVE_LIBS, "ASE, phonopy or phono3py not installed")
@unittest.skipUnless(_command() is not None, "no VESPAW binary found")
class TestPhonons(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        os.environ.setdefault("VESPAW_POT_DIR", str(REPO / "vespaw_pot"))
        cls.tmp = Path(tempfile.mkdtemp(prefix="vespaw_ph_"))
        cls.si = bulk("Si", "diamond", a=5.469)
        cls.kw = dict(xc="PBE", cutoff=25, stress=False, ediff=1e-9,
                      raw={"PSIDYN": {"MIXTOL": 1e-12}}, command=_command())

    @classmethod
    def tearDownClass(cls):
        if os.environ.get("VESPAW_KEEP_TEST") != "1":
            shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_phonopy_gamma_vs_frozen_phonon(self):
        from vespaw.calculator import Vespaw
        from vespaw.phonons import run_phonopy, supercell_kpts
        from vespaw import mlexport
        u = 0.01
        sc = 2 * np.eye(3, dtype=int)
        data = self.tmp / "frames.extxyz"
        with Vespaw(kpts=supercell_kpts((4, 4, 4), sc), directory=str(self.tmp / "ph"),
                    dataset=str(data), **self.kw) as calc:
            ph = run_phonopy(self.si, calc, sc, primitive_matrix=None, distance=u,
                             is_plusminus=True, save=str(self.tmp / "phonopy_params.yaml"))
        ph.run_qpoints([[0, 0, 0]])
        qp = ph.qpoints
        freqs = qp.frequencies if hasattr(qp, "frequencies") else ph.get_qpoints_dict()["frequencies"]
        nu_ph = freqs[0][-1]

        # frozen phonon in the primitive cell, the same k points unfolded
        fx = []
        with Vespaw(kpts=(4, 4, 4), directory=str(self.tmp / "fp"), **self.kw) as calc:
            for s in (+1, -1):
                a = self.si.copy()
                a.positions[0, 0] += s * u
                a.calc = calc
                fx.append(a.get_forces()[0, 0])
        k = -(fx[0] - fx[1]) / (2 * u)          # eV/A^2
        nu_fp = VASP_TO_THZ * np.sqrt(2 * k / self.si.get_masses()[0])
        print(f"Si Gamma optical: phonopy {nu_ph:.4f} THz, frozen phonon {nu_fp:.4f} THz")
        self.assertAlmostEqual(nu_ph, nu_fp, delta=0.01)
        self.assertTrue((self.tmp / "phonopy_params.yaml").exists())

        # 1 perfect + 2 displaced supercells, all labelled with one theory_id
        frames = mlexport.collect([data])
        self.assertEqual(len(frames), 3)
        self.assertEqual(len({f.info["theory_id"] for f in frames}), 1)
        mlexport.write(frames, self.tmp / "train.extxyz")
        out = mlexport.write(frames, self.tmp / "dp", fmt="deepmd")
        sysdir = next(out.iterdir())
        self.assertEqual(np.load(sysdir / "set.000" / "force.npy").shape, (3, 48))

    def test_phono3py_fc3_element(self):
        from vespaw.calculator import Vespaw
        from vespaw.phonons import run_phono3py
        u = 0.03
        sc = 2 * np.eye(3, dtype=int)
        with Vespaw(kpts=(2, 2, 2), directory=str(self.tmp / "ph3"), **self.kw) as calc:
            ph3 = run_phono3py(self.si, calc, sc, primitive_matrix=None, distance=u,
                               cutoff_pair_distance=2.5,
                               save=str(self.tmp / "phono3py_params.yaml"))
            fc3 = ph3.fc3
            # the direct second difference for atom 0 displaced along x
            sup = self.si.repeat((2, 2, 2))
            sym = sup.get_chemical_symbols()
            spos = ph3.supercell.scaled_positions
            # match the ASE supercell to phono3py's atom order
            order = [int(np.argmin(np.linalg.norm(
                ((sup.get_scaled_positions() - p + 0.5) % 1.0) - 0.5, axis=1))) for p in spos]
            sup = sup[order]
            self.assertEqual(sup.get_chemical_symbols(), sym)
            f = {}
            for s in (0, +1, -1):
                a = sup.copy()
                a.positions[0, 0] += s * u
                a.calc = calc
                f[s] = a.get_forces()
        d2 = -(f[+1] + f[-1] - 2 * f[0]) / u**2      # Phi_0x,0x,cg in eV/A^3
        # compare on the first-neighbour atoms of atom 0, where fc3 is large
        dist = sup.get_distances(0, range(len(sup)), mic=True)
        nn = [j for j in range(len(sup)) if 2.0 < dist[j] < 2.5]
        a3 = np.array([fc3[0, 0, j, 0, 0, :] for j in nn])
        print("fc3 phono3py:", np.round(a3, 3).tolist())
        print("fc3 direct:  ", np.round(d2[nn], 3).tolist())
        scale = np.abs(d2[nn]).max()
        self.assertGreater(scale, 1.0)
        self.assertLess(np.abs(a3 - d2[nn]).max() / scale, 0.05)


if __name__ == "__main__":
    unittest.main()
