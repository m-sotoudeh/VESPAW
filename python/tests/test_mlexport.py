"""Unit tests for vespaw.mlexport and the schema-2 reader of results.h5.

No VESPAW run needed (synthetic frames and HDF5 files), a few seconds:

    python -m unittest python/tests/test_mlexport.py
"""
import sys
import tempfile
import unittest
import warnings
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "python"))

try:
    import ase  # noqa: F401
    import h5py  # noqa: F401
    HAVE_LIBS = True
except ImportError:
    HAVE_LIBS = False

CNTL = """!CONTROL
 !GENERIC NSTEP=100 START=T !END
 !FOURIER EPWPSI=30. CDUAL=2.0 !END
 !DFT TYPE='PBE'
   !DISPERSION METHOD='D3BJ' !END
 !END
 !PSIDYN OPTIMIZER='DAV' !END
!END
!EOB
"""
STRC = """!STRUCTURE
  !GENERIC LUNIT=1.0 !END
  !KPOINTS DIV=4 4 4 SHIFT=0 0 0 !END
  !SPECIES NAME='MG' ID='MG_HBS' !END
  !SPECIES NAME='O_' ID='O_HBS' !END
  !ATOM NAME='O_1' R= 0.0 0.0 0.0 !END
  !ATOM NAME='MG1' R= 2.0 2.0 2.0 !END
!END
!EOB
"""


def _frame(seed, theory="t1", converged=True, stress=True):
    from ase import Atoms
    from ase.calculators.singlepoint import SinglePointCalculator
    rng = np.random.default_rng(seed)
    a = Atoms("OMgOMg", positions=rng.normal(0, 1, (4, 3)) + 2,
              cell=4.2 * np.eye(3), pbc=True)
    props = {"energy": -10.0 - seed, "forces": rng.normal(0, 0.1, (4, 3))}
    if stress:
        props["stress"] = rng.normal(0, 0.01, 6)
    a.calc = SinglePointCalculator(a, **props)
    a.info.update(code="VESPAW", xc="PBE", theory_id=theory, converged=converged)
    return a


def _write_h5(path, schema2=True, converged=1):
    """A results.h5 as HDF5IO$WRITE writes it (Fortran column-major
    arrays appear transposed to h5py)."""
    with h5py_file(path) as f:
        if schema2:
            f.attrs["schema"] = "vespaw-results"
            f.attrs["schema_version"] = np.int32(2)
            f.attrs["atom_order"] = "input"
        s = f.create_group("structure")
        s["lattice_vectors"] = 4.2 * np.eye(3)
        s["positions"] = np.array([[0, 0, 0], [2.1, 2.1, 2.1]])
        s["species"] = np.bytes_("O_1,MG1")
        if schema2:
            s["atomic_numbers"] = np.array([8, 12], dtype=np.int32)
            s["atom_ids"] = np.array([0, 1], dtype=np.int32)
            s["input_to_internal"] = np.array([1, 0], dtype=np.int32)
            s["internal_to_input"] = np.array([1, 0], dtype=np.int32)
        r = f.create_group("results")
        r["energy"] = np.array([-12.5])
        if schema2:
            r["converged"] = np.array([converged], dtype=np.int32)
            r["stop_reason"] = np.bytes_("CONVERGED (TEST)" if converged else "NONE")
        r["forces"] = np.array([[0.1, 0, 0], [-0.1, 0, 0]])
        if schema2:
            r["stress"] = np.diag([0.01, 0.02, 0.03])
            r["magnetic_moments"] = np.array([0.0, 0.0])
            r["sphere_charges"] = np.array([6.5, 0.4])
        p = f.create_group("provenance")
        p["vespaw_version"] = np.bytes_("test")


def h5py_file(path):
    import h5py
    return h5py.File(path, "w")


@unittest.skipUnless(HAVE_LIBS, "ASE or h5py not installed")
class TestMLExport(unittest.TestCase):

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="vespaw_ml_"))

    def test_theory_id(self):
        from vespaw.mlexport import theory_id
        t0 = theory_id(CNTL, STRC)
        # positions, cell and SCF settings do not change the level of theory
        moved = STRC.replace("R= 2.0 2.0 2.0", "R= 2.1 2.0 1.9").replace("LUNIT=1.0", "LUNIT=1.1")
        self.assertEqual(theory_id(CNTL.replace("'DAV'", "'RMM'"), moved), t0)
        # functional, cutoff, dispersion, setups and k mesh do
        for c, s in ((CNTL.replace("'PBE'", "'PBESOL'"), STRC),
                     (CNTL.replace("EPWPSI=30.", "EPWPSI=40."), STRC),
                     (CNTL.replace("'D3BJ'", "'D4'"), STRC),
                     (CNTL, STRC.replace("'O_HBS'", "'O_NDLSS'")),
                     (CNTL, STRC.replace("DIV=4 4 4", "DIV=6 6 6"))):
            self.assertNotEqual(theory_id(c, s), t0)

    def test_collect_refuses_mixed_theory(self):
        from vespaw import mlexport
        import ase.io
        ase.io.write(self.tmp / "a.extxyz", [_frame(1), _frame(2, theory="t2")])
        with self.assertRaises(ValueError):
            mlexport.collect([self.tmp / "a.extxyz"])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            self.assertEqual(len(mlexport.collect([self.tmp / "a.extxyz"], allow_mixed=True)), 2)

    def test_unconverged_dropped(self):
        from vespaw import mlexport
        import ase.io
        ase.io.write(self.tmp / "b.extxyz", [_frame(1), _frame(2, converged=False)])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            self.assertEqual(len(mlexport.collect([self.tmp / "b.extxyz"])), 1)
        self.assertEqual(len(mlexport.collect([self.tmp / "b.extxyz"], converged_only=False)), 2)

    def test_extxyz_and_deepmd(self):
        from vespaw import mlexport
        import ase.io
        frames = [_frame(i) for i in range(3)]
        mlexport.write(frames, self.tmp / "out.extxyz")
        back = ase.io.read(self.tmp / "out.extxyz", index=":")
        for a, b in zip(frames, back):
            # extended XYZ keeps 8 decimals
            np.testing.assert_allclose(b.get_forces(), a.get_forces(), atol=1e-8)
            np.testing.assert_allclose(b.get_stress(), a.get_stress(), atol=1e-8)
            self.assertEqual(b.get_chemical_symbols(), a.get_chemical_symbols())
        out = mlexport.write(frames, self.tmp / "dp", fmt="deepmd")
        d = out / "Mg2O2"
        self.assertEqual((d / "type_map.raw").read_text().split(), ["Mg", "O"])
        self.assertEqual((d / "type.raw").read_text().split(), ["1", "0", "1", "0"])
        f = np.load(d / "set.000" / "force.npy")
        np.testing.assert_allclose(f[1].reshape(4, 3), frames[1].get_forces())
        v = np.load(d / "set.000" / "virial.npy")[0].reshape(3, 3)
        s = frames[0].get_stress(voigt=False)
        np.testing.assert_allclose(v, -frames[0].get_volume() * s)

    def test_h5_schema2_to_atoms(self):
        from vespaw import Result, mlexport
        run = self.tmp / "run"
        run.mkdir()
        _write_h5(run / "results.h5")
        (run / "mgo.cntl").write_text(CNTL)
        (run / "mgo.strc").write_text(STRC)
        res = Result.from_file(run / "results.h5")
        self.assertEqual(res.schema_version, 2)
        a = res.to_atoms()
        self.assertEqual(a.get_chemical_symbols(), ["O", "Mg"])
        np.testing.assert_allclose(a.get_forces()[0], [0.1, 0, 0])
        np.testing.assert_allclose(a.get_stress()[:3], [0.01, 0.02, 0.03])
        frames = mlexport.collect([run])
        self.assertEqual(frames[0].info["xc"], "PBE")
        self.assertEqual(frames[0].info["cutoff_ry"], 30.0)
        self.assertEqual(frames[0].info["kpts"], "4 4 4")
        self.assertEqual(frames[0].info["theory_id"], mlexport.theory_id(CNTL, STRC))

    def test_h5_checkpoint_not_converged_dropped(self):
        from vespaw import Result, mlexport
        run = self.tmp / "ckpt"
        run.mkdir()
        _write_h5(run / "results.h5", converged=0)
        self.assertFalse(Result.from_file(run / "results.h5").converged)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            self.assertEqual(len(mlexport.collect([run])), 0)
            self.assertEqual(len(mlexport.collect([run], converged_only=False)), 1)

    def test_h5_schema1_warns_and_is_refused(self):
        from vespaw import Result, mlexport
        _write_h5(self.tmp / "old.h5", schema2=False)
        with self.assertWarns(UserWarning):
            res = Result.from_file(self.tmp / "old.h5")
        self.assertEqual(res.schema_version, 1)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            with self.assertRaises(ValueError):
                mlexport.collect([self.tmp / "old.h5"])


if __name__ == "__main__":
    unittest.main()
