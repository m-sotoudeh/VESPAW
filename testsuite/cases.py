"""Multi-run regression cases driven by a case.json file.

A case directory contains template inputs (e.g. si.cntl, si.strc) and a
case.json:

{
  "description": "...",
  "inputs": ["si.cntl", "si.strc"],      # first entry is the .cntl to run
  "timeout": 900,                        # seconds per stage (optional)
  "runs": {
    "dav_var": {"subs": {"@PSIDYN@": "OPTIMIZER='DAV' MIXER='VARIATIONAL'"}},
    "nio_seeded": {"stages": [ {"subs": {...}}, {"subs": {...}} ]}
  },
  "defaults": {"@START@": "T", ...},     # substitutions applied to every run
  "checks": [
    {"run": "dav_var", "quantity": "energy", "value": -8.0070292, "tol": 2e-6,
     "reference": "where the value comes from"}
  ],
  "agree": [
    {"runs": ["dav_var", "rmm_var"], "quantity": "energy", "tol": 2e-6}
  ],
  "known_issues": {"dav_var_tscan": "why this run is expected to misbehave"},
  "fd": [
    {"quantity": "force:SI2:x", "run": "c", "plus": "xp", "minus": "xm",
     "step": 0.0188973, "factor": -1.0, "tol": 5e-6}
  ]
}

Quantities: "energy" (final E in Ha from the finish line), "gap_ev" (last
"ABSOLUTE GAP" in the .prot), "iterations" (from the finish line), and,
for runs with !CONTROL!GENERIC FORCES=T / STRESS=T, "force:<ATOM>:<x|y|z>"
[H/bohr], "dedeps:<i><j>" and "dedeps_trace" (dE/depsilon [H]) and
"pressure_gpa".

An "fd" entry compares an analytic quantity of run "run" with the central
finite difference factor*(E[plus]-E[minus])/(2*step) of two other runs.

An "h5" entry checks the atom order of a run's results.h5 (schema 2):
positions against the run's .strc, forces against the named FORCE lines,
atomic numbers per species, the sign of the spin moment per atom, the
stress against the printed dE/depsilon, and that the index maps invert
each other. An "h5_agree" entry compares forces and moments per atom name
over runs that list the same atoms in different orders.

A run with "optional": true (e.g. the long runs behind the tables of a
paper) is skipped unless it is named explicitly ("case:run") or the
environment variable VESPAW_REGRESSION_OPTIONAL=1 is set.

A run with "requires": "dftd4" (DFT-D4 dispersion) is skipped when the
binary was built without the dftd4 library (-DCPPVAR_DFTD4).

Runs listed in "known_issues" are executed and reported, but their checks
do not count towards the pass/fail result. All stages of one run share a
work directory, so later stages can continue from the restart file of an
earlier one (use "START=F" in their substitutions).
"""
import json
import os
import re
import shutil
import subprocess
from pathlib import Path
import time
from pathlib import Path

# VESPAW prints energies in eV, forces in eV/A and dE/depsilon in eV since
# 2026-10-02; the references here stay in atomic units (CODATA 2018 factors).
_HARTREE_EV = 27.211386245988
_BOHR_A = 0.529177210903
_FINISH_RE = re.compile(r"AFTER\s+(\d+)\s+ITERATIONS\s*\|\s*E\s*=\s*([+-]?\d+\.\d+)\s*EV")
_GAP_RE = re.compile(r"ABSOLUTE GAP\.*:\s*([+-]?\d+\.\d+)\s*EV")
_FORCE_RE = re.compile(r"^FORCE (\S+)\s+(\S+)\s+(\S+)\s+(\S+)", re.M)
_STRESS_RE = re.compile(r"^STRESS \s*\S+\s+\S+\s+\S+\s+(\S+)\s+(\S+)\s+(\S+)", re.M)
_PRESSURE_RE = re.compile(r"^PRESSURE\[GPA\]\s+(\S+)", re.M)
_VOLUME_RE = re.compile(r"VOLUME\[AA\^3\]\s+(\S+)")
_ATOM_RE = re.compile(r"!ATOM\s+NAME=\s*'([^']+)'\s+R=\s*(\S+)\s+(\S+)\s+(\S+)")
_LUNIT_RE = re.compile(r"LUNIT=\s*(\S+)")


def _substitute(text, subs):
    for key, val in subs.items():
        text = text.replace(key, val)
    return text


def _run_stage(case_dir, work, inputs, subs, env, timeout, binary):
    for name in inputs:
        text = (case_dir / name).read_text()
        (work / name).write_text(_substitute(text, subs))
    unresolved = [n for n in inputs if re.search(r"@[A-Z_]+@", (work / n).read_text())]
    if unresolved:
        raise RuntimeError(f"unresolved @PLACEHOLDER@ in {', '.join(unresolved)}")
    cntl = inputs[0]
    t0 = time.time()
    cmd = [binary, cntl]
    nproc = int(os.environ.get("VESPAW_REGRESSION_NP", "1"))
    if nproc > 1:
        # MPI run: the MPI executable next to the serial one, one thread per rank
        mpibin = str(Path(binary).with_name(Path(binary).stem + "_mpi.x"))
        mpirun = (os.environ.get("VESPAW_MPIRUN") or shutil.which("mpirun")
                  or "/opt/homebrew/bin/mpirun")
        cmd = [mpirun, "--oversubscribe", "-np", str(nproc), mpibin, cntl]
        env = dict(env, OMP_NUM_THREADS="1")
    proc = subprocess.run(cmd, cwd=work, env=env, capture_output=True,
                          text=True, timeout=timeout)
    wall = time.time() - t0
    (work / "run.log").write_text(proc.stdout + proc.stderr)
    return proc, wall


def _parse(work, stdout):
    out = {}
    matches = _FINISH_RE.findall(stdout)
    if matches:
        out["iterations"] = int(matches[-1][0])
        out["energy"] = float(matches[-1][1]) / _HARTREE_EV
    for name, fx, fy, fz in _FORCE_RE.findall(stdout):
        for comp, val in zip("xyz", (fx, fy, fz)):
            out[f"force:{name}:{comp}"] = float(val) * _BOHR_A / _HARTREE_EV
    rows = _STRESS_RE.findall(stdout)
    if len(rows) >= 3:
        rows = rows[-3:]
        for i in range(3):
            for j in range(3):
                out[f"dedeps:{i + 1}{j + 1}"] = float(rows[i][j]) / _HARTREE_EV
        out["dedeps_trace"] = sum(float(rows[i][i]) for i in range(3)) / _HARTREE_EV
    pres = _PRESSURE_RE.findall(stdout)
    if pres:
        out["pressure_gpa"] = float(pres[-1])
    vol = _VOLUME_RE.findall(stdout)
    if vol:
        out["volume_a3"] = float(vol[-1])
    # the detailed legacy protocol (with the ABSOLUTE GAP line) is the .log file
    prot = next((q for q in work.glob("*.log") if q.name != "run.log"), None)
    if prot is not None:
        gaps = _GAP_RE.findall(prot.read_text(errors="replace"))
        if gaps:
            out["gap_ev"] = float(gaps[-1])
    return out


def _str(v):
    """HDF5 string attribute (bytes, str or 1-element array) as str."""
    import numpy as np
    v = np.asarray(v).ravel()[0] if np.ndim(v) else v
    return v.decode() if isinstance(v, bytes) else str(v)


def _read_h5(path):
    import h5py
    import numpy as np
    with h5py.File(path, "r") as f:
        d = {k: f.attrs[k] for k in f.attrs}
        s = f["structure"]
        r = f["results"]
        names = s["species"][()]
        d["names"] = (names.decode() if isinstance(names, bytes) else names).split(",")
        d["positions"] = np.asarray(s["positions"][()])
        for k in ("atomic_numbers", "atom_ids", "input_to_internal", "internal_to_input"):
            d[k] = np.asarray(s[k][()]) if k in s else None
        d["forces"] = np.asarray(r["forces"][()])
        d["converged"] = int(r["converged"][0]) if "converged" in r else None
        d["stress"] = np.asarray(r["stress"][()]) if "stress" in r else None
        d["magnetic_moments"] = (np.asarray(r["magnetic_moments"][()])
                                 if "magnetic_moments" in r else None)
    return d


def _check_h5(case_dir, chk, res):
    """Returns a list of (ok, detail) for one "h5" entry."""
    import numpy as np
    work = case_dir / "work" / chk["run"]
    out = []
    try:
        d = _read_h5(work / chk.get("file", "results.h5"))
    except Exception as exc:  # missing file, missing dataset, no h5py
        return [(False, f"cannot read {chk.get('file', 'results.h5')}: {exc}")]
    out.append((int(d.get("schema_version", 1)) == 2
                and _str(d.get("atom_order", "")) == "input",
                f"schema_version {d.get('schema_version')} atom_order {d.get('atom_order')}"))
    out.append((d["converged"] == 1, f"converged flag {d['converged']}"))
    strc = (work / chk["strc"]).read_text()
    lunit = float(_LUNIT_RE.search(strc).group(1))
    atoms = _ATOM_RE.findall(strc)
    names = [a[0] for a in atoms]
    nat = len(names)
    out.append((d["names"] == names, f"names {d['names']} vs input {names}"))
    rin = np.array([[float(x) for x in a[1:]] for a in atoms]) * lunit * _BOHR_A
    dr = np.abs(d["positions"].reshape(nat, 3) - rin).max()
    out.append((dr <= chk.get("position_tol", 1e-9), f"positions vs input: max diff {dr:.3g} A"))
    f = d["forces"].reshape(nat, 3)
    df = max(abs(f[i, c] - res[f"force:{n}:{'xyz'[c]}"] * _HARTREE_EV / _BOHR_A)
             for i, n in enumerate(names) for c in range(3))
    out.append((df <= chk.get("force_tol", 1e-7), f"forces vs FORCE lines: max diff {df:.3g} eV/A"))
    i2n, n2i = d["input_to_internal"], d["internal_to_input"]
    ok = (sorted(i2n) == list(range(nat)) and all(n2i[i2n[i]] == i for i in range(nat))
          and list(d["atom_ids"]) == list(range(nat)))
    out.append((ok, f"input_to_internal {list(i2n)}, internal_to_input {list(n2i)}"))
    zref = chk.get("atomic_numbers", {})
    bad = [n for n, z in zip(names, d["atomic_numbers"])
           if any(n.startswith(p) and z != v for p, v in zref.items())]
    out.append((not bad, f"atomic_numbers {list(d['atomic_numbers'])}"))
    if "moment_signs" in chk:
        m = d["magnetic_moments"]
        if m is None:
            out.append((False, "no magnetic_moments"))
        else:
            ok = all(np.sign(m[names.index(n)]) == sgn and abs(m[names.index(n)]) >= chk.get("min_moment", 0.0)
                     for n, sgn in chk["moment_signs"].items())
            out.append((ok, "moments " + ", ".join(f"{n} {v:+.3f}" for n, v in zip(names, m))))
    if d["stress"] is not None and "dedeps:11" in res and "volume_a3" in res:
        ref = np.array([[res[f"dedeps:{i}{j}"] for j in (1, 2, 3)] for i in (1, 2, 3)]) * _HARTREE_EV
        ref = 0.5 * (ref + ref.T) / res["volume_a3"]
        ds = np.abs(d["stress"] - ref).max()
        out.append((ds <= chk.get("stress_tol", 1e-8), f"stress vs printed dE/deps: max diff {ds:.3g} eV/A^3"))
    return out


def _check_h5_agree(case_dir, agr):
    import numpy as np
    data = {}
    for r in agr["runs"]:
        try:
            data[r] = _read_h5(case_dir / "work" / r / agr.get("file", "results.h5"))
        except Exception as exc:
            return False, f"cannot read {r}: {exc}"
    ref = data[agr["runs"][0]]
    nat = len(ref["names"])
    df = dm = 0.0
    for r, d in data.items():
        for i, n in enumerate(d["names"]):
            j = ref["names"].index(n)
            df = max(df, np.abs(d["forces"].reshape(nat, 3)[i] - ref["forces"].reshape(nat, 3)[j]).max())
            if d["magnetic_moments"] is not None:
                dm = max(dm, abs(d["magnetic_moments"][i] - ref["magnetic_moments"][j]))
    ok = df <= agr.get("force_tol", 1e-4) and dm <= agr.get("moment_tol", 1e-4)
    return ok, (f"per-name forces (max diff {df:.3g} eV/A) and moments (max diff {dm:.3g}) "
                f"over {', '.join(agr['runs'])}")


def _has_dftd4(binary):
    """True if the VESPAW binary links the dftd4 library (METHOD='D4')."""
    try:
        return b"dftd4_get_dispersion" in Path(binary).read_bytes()
    except OSError:
        return False


def run_case(case_dir, env, binary, only_runs=None, keep=False):
    spec = json.loads((case_dir / "case.json").read_text())
    inputs = spec["inputs"]
    timeout = spec.get("timeout", 900)
    defaults = spec.get("defaults", {})
    known = spec.get("known_issues", {})
    results = {}
    print(f"--- {case_dir.name}: {spec.get('description', '')}")

    for run_name, run in spec["runs"].items():
        if only_runs and run_name not in only_runs:
            continue
        if (run.get("optional") and not only_runs
                and os.environ.get("VESPAW_REGRESSION_OPTIONAL") != "1"):
            print(f"  [SKIP] {run_name}: optional run (VESPAW_REGRESSION_OPTIONAL=1 to include)")
            continue
        if run.get("requires") == "dftd4" and not _has_dftd4(binary):
            print(f"  [SKIP] {run_name}: needs a build with the dftd4 library")
            continue
        stages = run.get("stages", [run])
        work = case_dir / "work" / run_name
        if work.exists():
            shutil.rmtree(work)
        work.mkdir(parents=True)
        total = 0.0
        res = {}
        failed = None
        for i, stage in enumerate(stages):
            subs = dict(defaults)
            subs.update(stage.get("subs", {}))
            try:
                proc, wall = _run_stage(case_dir, work, inputs, subs, env, timeout, binary)
            except subprocess.TimeoutExpired:
                failed = f"stage {i + 1} timed out after {timeout} s"
                break
            total += wall
            if proc.returncode != 0:
                failed = f"stage {i + 1} exited {proc.returncode}"
                break
            res = _parse(work, proc.stdout)
            if "energy" not in res:
                failed = f"stage {i + 1}: no finish line"
                break
        res["wall_s"] = total
        res["failed"] = failed
        results[run_name] = res
        tag = " (known issue)" if run_name in known else ""
        if failed:
            print(f"    {run_name}: FAILED TO RUN: {failed}{tag}")
        else:
            gap = f", gap {res['gap_ev']:.4f} eV" if "gap_ev" in res else ""
            print(f"    {run_name}: E = {res['energy'] * _HARTREE_EV:.8f} eV, {res.get('iterations', '?')} it"
                  f"{gap}, {total:.0f} s{tag}")
        if not keep:
            for f in work.glob("*.rstrt"):
                f.unlink()
            for f in work.glob("*.tra"):
                f.unlink()

    ok_all = True
    for chk in spec.get("checks", []):
        run_name = chk["run"]
        if run_name not in results:
            continue
        res = results[run_name]
        q = chk["quantity"]
        counts = run_name not in known
        if res["failed"] or q not in res:
            status = "FAIL"
            detail = f"{q} not available ({res['failed'] or 'not in output'})"
            ok = False
        else:
            diff = abs(res[q] - chk["value"])
            ok = diff <= chk["tol"]
            status = "PASS" if ok else "FAIL"
            detail = (f"{q} = {res[q]:.10g} (expected {chk['value']:.10g} +/- "
                      f"{chk['tol']:g}, diff {diff:.3g})")
        if not counts:
            status = "KNOWN-" + status
        print(f"  [{status}] {run_name}: {detail}")
        if counts and not ok:
            ok_all = False

    for agr in spec.get("agree", []):
        runs = [r for r in agr["runs"] if r in results]
        if len(runs) < 2:
            continue
        q = agr["quantity"]
        vals = {r: results[r].get(q) for r in runs if not results[r]["failed"]}
        counts = not any(r in known for r in runs)
        if len(vals) < len(runs) or any(v is None for v in vals.values()):
            ok = False
            detail = f"{q} missing for some of {', '.join(runs)}"
        else:
            spread = max(vals.values()) - min(vals.values())
            ok = spread <= agr["tol"]
            detail = f"{q} spread over {', '.join(runs)} = {spread:.3g} (tol {agr['tol']:g})"
        status = "PASS" if ok else "FAIL"
        if not counts:
            status = "KNOWN-" + status
        print(f"  [{status}] agreement: {detail}")
        if counts and not ok:
            ok_all = False

    for fd in spec.get("fd", []):
        need = [fd["run"], fd["plus"], fd["minus"]]
        if not all(r in results for r in need):
            continue
        q = fd["quantity"]
        bad = [r for r in need if results[r]["failed"]]
        if bad or q not in results[fd["run"]]:
            ok = False
            detail = f"{q}: missing ({', '.join(bad) or 'not in output'})"
        else:
            num = fd.get("factor", 1.0) * (results[fd["plus"]]["energy"]
                                           - results[fd["minus"]]["energy"]) / (2.0 * fd["step"])
            ana = results[fd["run"]][q]
            ok = abs(ana - num) <= fd["tol"]
            detail = (f"{q} = {ana:.8g} vs finite difference {num:.8g} "
                      f"(diff {abs(ana - num):.3g}, tol {fd['tol']:g})")
        print(f"  [{'PASS' if ok else 'FAIL'}] fd: {detail}")
        if not ok:
            ok_all = False

    for chk in spec.get("h5", []):
        res = results.get(chk["run"])
        if res is None:
            continue
        if res["failed"]:
            print(f"  [FAIL] h5 {chk['run']}: run failed")
            ok_all = False
            continue
        for ok, detail in _check_h5(case_dir, chk, res):
            print(f"  [{'PASS' if ok else 'FAIL'}] h5 {chk['run']}: {detail}")
            ok_all = ok_all and ok

    for agr in spec.get("h5_agree", []):
        if not all(r in results and not results[r]["failed"] for r in agr["runs"]):
            continue
        ok, detail = _check_h5_agree(case_dir, agr)
        print(f"  [{'PASS' if ok else 'FAIL'}] h5 agreement: {detail}")
        ok_all = ok_all and ok

    for run_name, why in known.items():
        if run_name in results:
            print(f"  note: {run_name} is a known issue: {why}")
    return ok_all
