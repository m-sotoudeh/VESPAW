"""Automated exploration of electronic states (spin and orbital order).

A converged SCF is a stationary point of the energy, not necessarily the
lowest one: in transition-metal and f-electron compounds the run that starts
from the default guess can end in a metastable magnetic or orbital state,
often 0.1-1 eV above the ground state. This module runs many SCFs from
different seeds and sorts their endpoints into distinct states:

1. Seeds. Every symmetry-distinct collinear arrangement of the moments on
   the magnetic atoms (ferromagnetic and antiferromagnetic orders of the
   given cell, equivalent ones removed with the space group of the
   nonmagnetic structure and the global spin flip). For each arrangement,
   optionally, orbital seeds: in the partly filled spin channel of each
   magnetic ion (from its d or f electron count, high spin), the chosen
   orbitals are attracted and the others repelled.
2. Each seed runs in two stages from the user's deck. Stage 1 starts from
   scratch with the seed as an external orbital potential (!STRUCTURE
   !ORBPOT) and damped wave-function dynamics. Stage 2 restarts from it
   without the potential and converges with Davidson and the variational
   mixer (STOP=T).
3. Descent probe (C1): the endpoint is restarted once more with the same
   variational settings. If the energy drops by more than `c1_tol`, the
   endpoint was not a local minimum.
4. Endpoints are grouped into states by energy and by the moments of the
   magnetic atoms (up to the symmetry of the structure and a global flip),
   and reported from the lowest energy up, with the seeds that reached each.

The structure is the deck's: supercells for orders that need them are the
user's choice. The deck needs nothing special, the stage settings
(!GENERIC START/NSTEP, !PSIDYN, !HDF5OUT, !STRUCTURE!ORBPOT) are rewritten.

Command line (also `vespaw explore ...`):

    python -m vespaw.explore setup coo.cntl --magnetic CO --electrons CO=7 -o expl
    python -m vespaw.explore run expl --jobs 4 --threads 2
    python -m vespaw.explore slurm expl --submit --sbatch '--time=24:00:00'
    python -m vespaw.explore report expl

The search samples states. It does not prove that the lowest one found is
the ground state, and the report says how many seeds reached each state.
"""
from __future__ import annotations

import argparse
import itertools
import json
import os
import random
import re
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass, field, asdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

BOHR_A = 0.529177210903
D_ORBITALS = ("DXY", "DYZ", "D3Z2-R2", "DXZ", "DX2-Y2")
F_ORBITALS = tuple(f"F{i}" for i in range(1, 8))

_ATOM_RE = re.compile(r"!ATOM\s+NAME=\s*'([^']+)'\s+R=\s*(\S+)\s+(\S+)\s+(\S+)", re.I)
_LUNIT_RE = re.compile(r"LUNIT=\s*(\S+)", re.I)
_LATTICE_RE = re.compile(r"!LATTICE\s+T=\s*((?:\S+\s+){9})", re.I)
_TOKEN_RE = re.compile(r"!([A-Za-z_0-9@]+)")


# ----------------------------------------------------------------------
# deck handling
# ----------------------------------------------------------------------
def _block_span(text: str, name: str, start: int = 0) -> Optional[Tuple[int, int]]:
    """(start, end) of the first block !NAME ... !END at or after `start`,
    nested blocks included, or None."""
    toks = list(_TOKEN_RE.finditer(text, start))
    for i, t in enumerate(toks):
        if t.group(1).upper() == name.upper():
            depth = 1
            for u in toks[i + 1:]:
                n = u.group(1).upper()
                if n == "END":
                    depth -= 1
                    if depth == 0:
                        return t.start(), u.end()
                elif n != "EOB":
                    depth += 1
            raise ValueError(f"block !{name} is not closed")
    return None


def _strip_orbpot(strc: str) -> str:
    """Removes every !ORBPOT block (an !ORBPOT_OFF block is inert)."""
    while True:
        span = _block_span(strc, "ORBPOT")
        if span is None:
            return strc
        strc = strc[:span[0]] + strc[span[1]:]


def _insert_in_structure(strc: str, block: str) -> str:
    span = _block_span(strc, "STRUCTURE")
    if span is None:
        raise ValueError("no !STRUCTURE block in the structure file")
    end = span[1] - len("!END")
    return strc[:end] + block + "\n" + strc[end:]


def _spin_floats(cntl: str) -> bool:
    """True if the total spin is free: dynamic occupations (!MERMIN) without
    FIXS=T. Otherwise VESPAW keeps the spin at !OCCUPATIONS SPIN[HBAR]."""
    span = _block_span(cntl, "MERMIN")
    if span is None:
        return False
    m = re.search(r"\bFIXS\s*=\s*(\S+)", cntl[span[0]:span[1]], re.I)
    return not (m and m.group(1).strip(".").upper().startswith("T"))


def _set_spin(strc: str, spin: float) -> str:
    """Sets !STRUCTURE!OCCUPATIONS SPIN[HBAR] (total spin in hbar)."""
    span = _block_span(strc, "OCCUPATIONS")
    if span is None:
        return _insert_in_structure(strc, f"  !OCCUPATIONS NSPIN=2 SPIN[HBAR]={spin:g} !END")
    a, b = span
    body = strc[a:b]
    m = re.search(r"\bNSPIN\s*=\s*(\d)", body, re.I)
    if m and m.group(1) != "2":
        raise ValueError("magnetic exploration needs !OCCUPATIONS NSPIN=2")
    pat = re.compile(r"\bSPIN\[HBAR\]\s*=\s*\S+", re.I)
    if pat.search(body):
        body = pat.sub(f"SPIN[HBAR]={spin:g}", body, count=1)
    else:
        body = body[:-len("!END")] + f"SPIN[HBAR]={spin:g} !END"
    return strc[:a] + body + strc[b:]


def _set_generic(cntl: str, **keys) -> str:
    span = _block_span(cntl, "GENERIC")
    if span is None:
        span0 = _block_span(cntl, "CONTROL")
        ins = cntl.index("!CONTROL", span0[0]) + len("!CONTROL")
        cntl = cntl[:ins] + "\n !GENERIC !END" + cntl[ins:]
        span = _block_span(cntl, "GENERIC")
    a, b = span
    body = cntl[a:b]
    for k, v in keys.items():
        pat = re.compile(rf"\b{k}\s*=\s*\S+", re.I)
        if pat.search(body):
            body = pat.sub(f"{k}={v}", body, count=1)
        else:
            body = body[:-len("!END")] + f"{k}={v} !END"
    return cntl[:a] + body + cntl[b:]


def _set_block(cntl: str, name: str, content: str, parent: str = "CONTROL") -> str:
    """Replaces the block !NAME ... !END (or adds it to !PARENT)."""
    new = f"!{name} {content} !END"
    span = _block_span(cntl, name)
    if span is not None:
        return cntl[:span[0]] + new + cntl[span[1]:]
    pspan = _block_span(cntl, parent)
    end = pspan[1] - len("!END")
    return cntl[:end] + " " + new + "\n" + cntl[end:]


@dataclass
class Deck:
    cntl_text: str
    strc_text: str
    root: str
    names: List[str]
    frac: np.ndarray          # (nat, 3) fractional coordinates
    lattice: np.ndarray       # (3, 3) rows = lattice vectors, Angstrom

    @classmethod
    def read(cls, cntl: Path, strc: Optional[Path] = None) -> "Deck":
        cntl = Path(cntl)
        strc = Path(strc) if strc else cntl.with_suffix(".strc")
        ctext, stext = cntl.read_text(), strc.read_text()
        lunit = float(_LUNIT_RE.search(stext).group(1)) if _LUNIT_RE.search(stext) else 1.0
        m = _LATTICE_RE.search(stext)
        if not m:
            raise ValueError(f"{strc}: no !LATTICE T= with 9 numbers")
        lat = np.array([float(x) for x in m.group(1).split()]).reshape(3, 3) * lunit * BOHR_A
        atoms = _ATOM_RE.findall(stext)
        if not atoms:
            raise ValueError(f"{strc}: no !ATOM entries")
        names = [a[0].upper() for a in atoms]
        cart = np.array([[float(x) for x in a[1:]] for a in atoms]) * lunit * BOHR_A
        frac = np.linalg.solve(lat.T, cart.T).T
        return cls(ctext, stext, cntl.stem, names, frac, lat)

    def species(self) -> List[str]:
        return [_sp(n) for n in self.names]


# ----------------------------------------------------------------------
# seeds
# ----------------------------------------------------------------------
def _permutations(deck: Deck, symprec: float) -> List[np.ndarray]:
    """Atom permutations of the space-group operations of the structure."""
    import spglib
    sp = deck.species()
    kinds = {s: i for i, s in enumerate(dict.fromkeys(sp))}
    cell = (deck.lattice, deck.frac % 1.0, [kinds[s] for s in sp])
    sym = spglib.get_symmetry(cell, symprec=symprec)
    perms = []
    frac = deck.frac % 1.0
    for R, t in zip(sym["rotations"], sym["translations"]):
        new = (frac @ R.T + t) % 1.0
        perm = np.empty(len(frac), dtype=int)
        for i, x in enumerate(new):
            d = frac - x
            d -= np.round(d)
            j = int(np.argmin(np.linalg.norm(d @ deck.lattice, axis=1)))
            perm[i] = j
        if len(set(perm)) == len(perm):
            perms.append(perm)
    return perms or [np.arange(len(frac))]


def magnetic_orderings(deck: Deck, magnetic: Sequence[int], symprec: float = 1e-3,
                       max_orders: int = 64, rng: Optional[random.Random] = None
                       ) -> List[Tuple[int, ...]]:
    """Symmetry-distinct collinear sign patterns on the atoms `magnetic`
    (indices), as tuples of +1/-1 in the order of `magnetic`. The
    ferromagnetic pattern is first, then by decreasing net moment."""
    perms = _permutations(deck, symprec)
    pos = {a: k for k, a in enumerate(magnetic)}
    # permutations restricted to the magnetic atoms (they map onto themselves)
    mperms = []
    for p in perms:
        if all(p[a] in pos for a in magnetic):
            mperms.append(np.array([pos[p[a]] for a in magnetic]))

    def canon(pat):
        best = None
        arr = np.array(pat)
        for mp in mperms:
            q = np.empty_like(arr)
            q[mp] = arr
            for s in (1, -1):
                t = tuple(int(x) for x in s * q)
                if best is None or t > best:
                    best = t
        return best

    n = len(magnetic)
    if n <= 16:
        cand = (tuple([1] + list(p)) for p in itertools.product((1, -1), repeat=n - 1))
    else:
        rng = rng or random.Random(0)
        cand = [tuple([1] * n)] + [tuple(rng.choice((1, -1)) for _ in range(n))
                                   for _ in range(20 * max_orders)]
    seen, out = set(), []
    for pat in cand:
        c = canon(pat)
        if c not in seen:
            seen.add(c)
            out.append(pat)
    out.sort(key=lambda p: -abs(sum(p)))
    return out[:max_orders]


def _sp(name: str) -> str:
    """Species key: the first two characters of a name, 'O' -> 'O_'."""
    return (name.upper() + "_")[:2]


def _shells(electrons: Optional[Dict[str, object]]) -> Dict[str, Tuple[str, int]]:
    """{'CO': 7, 'U': 'f2'} -> {'CO': ('D', 7), 'U_': ('F', 2)}."""
    out = {}
    for k, v in (electrons or {}).items():
        v = str(v).strip().upper()
        shell = "F" if v.startswith("F") else "D"
        out[_sp(k)] = (shell, int(v.lstrip("DF")))
    return out


def _channel(n_el: int, norb: int) -> Tuple[str, int]:
    """High spin: the partly filled channel and its electron count, or
    ('', 0) if both channels are empty or full."""
    nmaj = min(n_el, norb)
    nmin = max(n_el - norb, 0)
    if 0 < nmin < norb:
        return "minority", nmin
    if 0 < nmaj < norb:
        return "majority", nmaj
    return "", 0


def site_moments(deck: Deck, mags: Sequence[int],
                 electrons: Optional[Dict[str, object]] = None,
                 moments: Optional[Dict[str, object]] = None) -> List[Optional[float]]:
    """Nominal high-spin moment (muB) per magnetic atom: from `moments`
    ({'NI': 2}), else from the shell filling in `electrons`, else None."""
    mom = {_sp(k): float(v) for k, v in (moments or {}).items()}
    shells = _shells(electrons)
    out = []
    for a in mags:
        s = _sp(deck.names[a])
        if s in mom:
            out.append(mom[s])
        elif s in shells:
            shell, n = shells[s]
            norb = 7 if shell == "F" else 5
            out.append(float(min(n, 2 * norb - n)))
        else:
            out.append(None)
    return out


def order_spin(order: Sequence[int], site_mom: Sequence[Optional[float]]) -> float:
    """Total spin in hbar of a collinear order: S = sum(sign * m) / 2."""
    if sum(order) == 0 and len(set(site_mom)) == 1:
        return 0.0
    if any(m is None for m in site_mom):
        raise ValueError("an order with a net moment needs the site moments: "
                         "give --electrons (e.g. NI=8) or --moments (e.g. NI=2)")
    return 0.5 * sum(s * m for s, m in zip(order, site_mom))


@dataclass
class Seed:
    name: str
    order: Tuple[int, ...]                      # sign per magnetic atom
    orbitals: Dict[str, List[str]] = field(default_factory=dict)  # atom -> occupied orbitals
    description: str = ""


def make_seeds(deck: Deck, magnetic_species: Sequence[str],
               electrons: Optional[Dict[str, object]] = None,
               orbital: bool = True, max_seeds: int = 24, max_orders: int = 16,
               random_orbital: int = 2, symprec: float = 1e-3, seed: int = 0,
               orbital_pool: Optional[Sequence[str]] = None
               ) -> Tuple[List[int], List[Seed]]:
    """Seeds for the magnetic atoms of species `magnetic_species`.
    `electrons` gives the d (or f) electron count per species for the
    orbital seeds (for example {'CO': 7} for Co2+, {'U': 'f2'} for U4+).
    `orbital_pool` restricts the orbitals that are combined (for example
    the t2g set DXY DYZ DXZ), the others are then always repelled."""
    rng = random.Random(seed)
    sp = deck.species()
    mags = [i for i, s in enumerate(sp) if s in {_sp(m) for m in magnetic_species}]
    if not mags:
        raise ValueError(f"no atoms of species {list(magnetic_species)} in the deck")
    orders = magnetic_orderings(deck, mags, symprec, max_orders, rng)
    shells = _shells(electrons)

    per_order: List[List[Seed]] = []
    for io, order in enumerate(orders):
        tag = "".join("u" if s > 0 else "d" for s in order)
        seeds = [Seed(f"o{io:02d}_spin", order, {}, f"order {tag}, spin seed only")]
        if orbital and shells:
            choices = {}
            for a in mags:
                if sp[a] not in shells:
                    continue
                shell, nel = shells[sp[a]]
                orbs = F_ORBITALS if shell == "F" else D_ORBITALS
                ch, k = _channel(nel, len(orbs))
                if orbital_pool:
                    orbs = tuple(o for o in orbs if o in {x.upper() for x in orbital_pool})
                if k:
                    choices[a] = list(itertools.combinations(orbs, k))
            if choices:
                # ferro-orbital: the same orbitals on every magnetic atom
                common = next(iter(choices.values()))
                for ic, sub in enumerate(common):
                    seeds.append(Seed(f"o{io:02d}_orb{ic:02d}", order,
                                      {deck.names[a]: list(sub) for a in choices},
                                      f"order {tag}, all sites occupy {'+'.join(sub)}"))
                for ir in range(random_orbital):
                    orb = {deck.names[a]: list(rng.choice(c)) for a, c in choices.items()}
                    seeds.append(Seed(f"o{io:02d}_mix{ir:02d}", order, orb,
                                      f"order {tag}, random orbitals per site"))
        per_order.append(seeds)
    # round robin over the orders: the spin seed of every order first
    out: List[Seed] = []
    for col in itertools.count():
        added = False
        for seeds in per_order:
            if col < len(seeds):
                out.append(seeds[col])
                added = True
        if not added or len(out) >= max_seeds:
            break
    return mags, out[:max_seeds]


def orbpot_block(deck: Deck, mags: Sequence[int], s: Seed, spin_value: float = 0.1,
                 orbital_value: float = 0.05, rc: float = 2.0,
                 electrons: Optional[Dict[str, object]] = None) -> str:
    """!ORBPOT block for a seed. With S=1 the potential acts on the z spin
    (+VALUE raises spin up), without S on both spins. A target potential t
    in one spin channel only is t/2 without S plus +-t/2 with S=1."""
    lines = ["  !ORBPOT"]
    shells = _shells(electrons)
    for sign, a in zip(s.order, mags):
        name = deck.names[a]
        shell, nel = shells.get(_sp(name), ("D", 0))
        lines.append(f"    !POT ATOM='{name}' TYPE='{shell}' S=1 VALUE={-sign * spin_value:+.4f} RC={rc} !END")
        occ = s.orbitals.get(name)
        if occ:
            orbs = F_ORBITALS if shell == "F" else D_ORBITALS
            ch, _ = _channel(nel, len(orbs))
            sig = sign if ch == "majority" else -sign
            for o in orbs:
                t = -orbital_value if o in occ else orbital_value
                lines.append(f"    !POT ATOM='{name}' TYPE='{o}' VALUE={t / 2:+.4f} RC={rc} !END")
                lines.append(f"    !POT ATOM='{name}' TYPE='{o}' S=1 VALUE={sig * t / 2:+.4f} RC={rc} !END")
    lines.append("  !END")
    return "\n".join(lines)


# ----------------------------------------------------------------------
# set up, run, report
# ----------------------------------------------------------------------
STAGE1_PSIDYN = ("STOP=F FRIC=0.02 SAFEORTHO=T\n"
                 "    !AUTO FRIC(-)=0.3 FACT(-)=0.97 FRIC(+)=0.3 FACT(+)=1. MINFRIC=0.02 !END\n ")
STAGE2_PSIDYN = "OPTIMIZER='DAV' MIXER='VARIATIONAL' SAFEORTHO=T STOP=T"


def setup(cntl: Path, out: Path, magnetic: Sequence[str], electrons: Optional[Dict[str, object]] = None,
          strc: Optional[Path] = None, orbital: bool = True, max_seeds: int = 24,
          max_orders: int = 16, random_orbital: int = 2, stage1_steps: int = 300,
          stage2_steps: int = 1000, stage2_psidyn: str = STAGE2_PSIDYN,
          spin_value: float = 0.1, orbital_value: float = 0.05, rc: float = 2.0,
          c1_tol: float = 5e-4, symprec: float = 1e-3, seed: int = 0,
          orbital_pool: Optional[Sequence[str]] = None,
          moments: Optional[Dict[str, object]] = None) -> dict:
    """Writes one directory per seed with the three decks and manifest.json.
    Without dynamic occupations the total spin is fixed, so every seed gets
    the SPIN[HBAR] of its order from the nominal site moments."""
    deck = Deck.read(cntl, strc)
    mags, seeds = make_seeds(deck, magnetic, electrons, orbital, max_seeds, max_orders,
                             random_orbital, symprec, seed, orbital_pool)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    base_strc = _strip_orbpot(deck.strc_text)
    fixed_spin = not _spin_floats(deck.cntl_text)
    site_mom = site_moments(deck, mags, electrons, moments)
    cntl0 = _set_block(deck.cntl_text, "HDF5OUT", "READ=T FILE='results.h5'")
    stages = {
        "stage1": _set_block(_set_generic(cntl0, START="T", NSTEP=stage1_steps), "PSIDYN", STAGE1_PSIDYN),
        "stage2": _set_block(_set_generic(cntl0, START="F", NSTEP=stage2_steps), "PSIDYN", stage2_psidyn),
    }
    for s in seeds:
        d = out / s.name
        d.mkdir(exist_ok=True)
        blk = orbpot_block(deck, mags, s, spin_value, orbital_value, rc, electrons)
        free = _set_spin(base_strc, order_spin(s.order, site_mom)) if fixed_spin else base_strc
        (d / "seed.strc").write_text(_insert_in_structure(free, blk))
        (d / "free.strc").write_text(free)
        for k, v in stages.items():
            (d / f"{k}.cntl").write_text(v)
        (d / "seed.json").write_text(json.dumps(asdict(s), indent=1))
    manifest = dict(
        deck=str(Path(cntl).resolve()), root=deck.root, names=deck.names,
        magnetic=[deck.names[a] for a in mags], magnetic_index=mags,
        electrons=electrons or {}, moments=moments or {}, site_moments=site_mom,
        fixed_spin=fixed_spin, seeds=[s.name for s in seeds],
        c1_tol=c1_tol, symprec=symprec,
        settings=dict(stage1_steps=stage1_steps, stage2_steps=stage2_steps,
                      stage2_psidyn=stage2_psidyn, spin_value=spin_value,
                      orbital_value=orbital_value, rc=rc, orbital=orbital))
    (out / "manifest.json").write_text(json.dumps(manifest, indent=1))
    # a copy of the deck, so that the directory can be moved (to a cluster)
    (out / "deck.cntl").write_text(deck.cntl_text)
    (out / "deck.strc").write_text(deck.strc_text)
    return manifest


def _command(command: Optional[str]) -> str:
    if command:
        return command
    bindir = os.environ.get("VESPAW_BIN_DIR")
    if bindir and (Path(bindir) / "vespaw_fast.x").exists():
        return str(Path(bindir) / "vespaw_fast.x") + " {cntl}"
    if shutil.which("vespaw"):
        return "vespaw {cntl}"
    raise RuntimeError("no VESPAW binary: set VESPAW_BIN_DIR, put vespaw on the PATH or pass --command")


def _summary(h5: Path) -> dict:
    from vespaw import Result
    r = Result.from_file(h5)
    mom = None if r.magnetic_moments is None else np.asarray(r.magnetic_moments).tolist()
    return dict(energy=float(r.energy), gap=r.gap, is_metal=r.is_metal,
                converged=bool(r.converged), stop_reason=r.stop_reason,
                moments=mom,
                charges=None if r.sphere_charges is None else np.asarray(r.sphere_charges).tolist())


def run_seed(sdir: Path, command: Optional[str] = None, threads: Optional[int] = None,
             timeout: float = 48 * 3600) -> dict:
    """Runs stage 1, stage 2 and the descent probe of one seed directory.
    Writes result.json. A seed already finished is not run again."""
    sdir = Path(sdir)
    res_file = sdir / "result.json"
    if res_file.exists():
        return json.loads(res_file.read_text())
    cmd = _command(command)
    env = dict(os.environ)
    if threads:
        env.update(OMP_NUM_THREADS=str(threads), OPENBLAS_NUM_THREADS=str(threads))
    out = dict(seed=sdir.name)
    t0 = time.time()
    plan = [("stage1", "seed.strc"), ("stage2", "free.strc"), ("c1", "free.strc")]
    for stage, strc in plan:
        cntl_name = "stage2.cntl" if stage == "c1" else f"{stage}.cntl"
        # VESPAW reads ROOT.strc and writes ROOT.rstrt, ROOT.prot: one root for all stages
        shutil.copy(sdir / cntl_name, sdir / "x.cntl")
        shutil.copy(sdir / strc, sdir / "x.strc")
        args = cmd.format(cntl="x.cntl").split()
        with open(sdir / f"{stage}.out", "w") as fo:
            p = subprocess.run(args, cwd=sdir, env=env, stdout=fo, stderr=subprocess.STDOUT,
                               timeout=timeout)
        if (sdir / "x.prot").exists():
            shutil.copy(sdir / "x.prot", sdir / f"{stage}.prot")
        h5 = sdir / "results.h5"
        if p.returncode != 0 or not h5.exists():
            out[stage] = dict(error=f"exit {p.returncode}, see {stage}.out")
            break
        shutil.move(h5, sdir / f"{stage}.h5")
        out[stage] = _summary(sdir / f"{stage}.h5")
    out["wall_s"] = round(time.time() - t0, 1)
    res_file.write_text(json.dumps(out, indent=1))
    return out


def run(expdir: Path, jobs: int = 1, threads: Optional[int] = None,
        command: Optional[str] = None, only: Optional[Sequence[str]] = None) -> None:
    from concurrent.futures import ThreadPoolExecutor
    expdir = Path(expdir)
    man = json.loads((expdir / "manifest.json").read_text())
    names = [n for n in man["seeds"] if not only or n in only]
    with ThreadPoolExecutor(max_workers=max(1, jobs)) as ex:
        futs = {ex.submit(run_seed, expdir / n, command, threads): n for n in names}
        for f in futs:
            n = futs[f]
            try:
                r = f.result()
                e = r.get("stage2", {}).get("energy")
                print(f"{n}: " + (f"E = {e:.6f} eV" if e is not None else "failed"), flush=True)
            except Exception as exc:          # one bad seed does not stop the others
                print(f"{n}: {exc}", flush=True)


def slurm(expdir: Path, submit: bool = False, command: Optional[str] = None,
          threads: Optional[int] = None, sbatch_args: Sequence[str] = (),
          preamble: str = "") -> Path:
    """Writes explore.sbatch, a job array with one seed per task."""
    expdir = Path(expdir).resolve()
    man = json.loads((expdir / "manifest.json").read_text())
    n = len(man["seeds"])
    cmd = f" --command '{command}'" if command else ""
    thr = f" --threads {threads}" if threads else ""
    script = "\n".join([
        "#!/bin/bash",
        f"#SBATCH --job-name=explore",
        f"#SBATCH --array=0-{n - 1}",
        f"#SBATCH --output={expdir}/slurm-%A_%a.out",
        *[f"#SBATCH {a}" for a in sbatch_args],
        preamble,
        f"cd {expdir}",
        f"python3 -m vespaw.explore run-one {expdir} --index $SLURM_ARRAY_TASK_ID{cmd}{thr}",
        ""])
    path = expdir / "explore.sbatch"
    path.write_text(script)
    if submit:
        subprocess.run(["sbatch", str(path)], check=True)
    return path


def _same_state(a: dict, b: dict, perms: List[np.ndarray], e_tol: float, m_tol: float) -> bool:
    if abs(a["energy"] - b["energy"]) > e_tol:
        return False
    ma, mb = a.get("moments"), b.get("moments")
    if ma is None or mb is None:
        return True
    ma, mb = np.asarray(ma), np.asarray(mb)
    for p in perms:
        q = np.empty_like(mb)
        q[p] = mb
        for s in (1, -1):
            if np.abs(ma - s * q).max() <= m_tol:
                return True
    return False


def report(expdir: Path, e_tol: float = 1e-3, m_tol: float = 0.1, out=sys.stdout) -> dict:
    """Groups the endpoints into states and writes report.json and report.md."""
    expdir = Path(expdir)
    man = json.loads((expdir / "manifest.json").read_text())
    deck = Deck.read(expdir / "deck.cntl")
    perms = _permutations(deck, man.get("symprec", 1e-3))
    mags = man["magnetic_index"]
    ends, failed = [], []
    for n in man["seeds"]:
        f = expdir / n / "result.json"
        if not f.exists():
            failed.append((n, "not run"))
            continue
        r = json.loads(f.read_text())
        st2 = r.get("stage2", {})
        if "energy" not in st2:
            failed.append((n, st2.get("error", "stage 1 failed")))
            continue
        c1 = r.get("c1", {})
        drop = (c1["energy"] - st2["energy"]) if "energy" in c1 else None
        # a failed C1 probe went further downhill: its endpoint is the better
        # estimate of where this seed leads, so it is the one that is grouped
        d = dict(seed=n, **(c1 if drop is not None and drop < 0 else st2))
        d["energy_stage2"] = st2["energy"]
        d["c1_drop"] = drop
        d["c1_pass"] = drop is not None and drop >= -man["c1_tol"]
        d["description"] = json.loads((expdir / n / "seed.json").read_text())["description"]
        ends.append(d)
    ends.sort(key=lambda d: d["energy"])
    states: List[dict] = []
    for d in ends:
        for s in states:
            if _same_state(s["endpoints"][0], d, perms, e_tol, m_tol):
                s["endpoints"].append(d)
                break
        else:
            states.append(dict(endpoints=[d]))
    e0 = states[0]["endpoints"][0]["energy"] if states else 0.0
    rows = []
    for i, s in enumerate(states):
        best = min(s["endpoints"], key=lambda d: d["energy"])
        mom = best.get("moments")
        rows.append(dict(
            state=i + 1, energy=best["energy"], delta_meV=1000 * (best["energy"] - e0),
            gap=best.get("gap"), metal=best.get("is_metal"),
            moments={man["names"][a]: (None if mom is None else
                                       (round(mom[a], 2) if np.ndim(mom[a]) == 0 else
                                        [round(x, 2) for x in mom[a]])) for a in mags},
            n_seeds=len(s["endpoints"]), seeds=[d["seed"] for d in s["endpoints"]],
            converged=all(d["converged"] for d in s["endpoints"]),
            # certified if at least one endpoint of the state passed C1
            c1_pass=any(d["c1_pass"] for d in s["endpoints"]),
            c1_fail=sum(not d["c1_pass"] for d in s["endpoints"]),
            c1_drop_meV=min((1000 * d["c1_drop"] for d in s["endpoints"]
                             if d["c1_drop"] is not None), default=None)))
    rep = dict(states=rows, failed=failed, n_seeds=len(man["seeds"]))
    (expdir / "report.json").write_text(json.dumps(rep, indent=1))
    lines = [f"# Electronic states of {man['root']}", "",
             f"{len(man['seeds'])} seeds, {len(ends)} endpoints, {len(rows)} distinct states "
             f"(energy within {1000 * e_tol:g} meV and moments within {m_tol} muB, up to symmetry).",
             "", "| state | dE (meV) | E (eV) | gap (eV) | moments (muB) | seeds | C1 |",
             "|---|---|---|---|---|---|---|"]
    for r in rows:
        gap = "metal" if r["metal"] else (f"{r['gap']:.3f}" if r["gap"] is not None else "-")
        mom = " ".join(f"{k} {v:+.2f}" if isinstance(v, float) else f"{k} {v}"
                       for k, v in r["moments"].items())
        c1 = (("pass" if not r["c1_fail"] else f"pass ({r['c1_fail']} unconverged)")
              if r["c1_pass"] else f"FAIL ({r['c1_drop_meV']:.2f} meV)")
        lines.append(f"| {r['state']} | {r['delta_meV']:.1f} | {r['energy']:.6f} | {gap} | {mom} | "
                     f"{r['n_seeds']}: {', '.join(r['seeds'])} | {c1} |")
    if failed:
        lines += ["", "Seeds without a result: " + ", ".join(f"{n} ({why})" for n, why in failed)]
    if rows and rows[0]["n_seeds"] == 1:
        lines += ["", "The lowest state was reached by one seed only: consider more seeds."]
    lines += ["", "Lowest state = lowest found, not a proven ground state."]
    text = "\n".join(lines) + "\n"
    (expdir / "report.md").write_text(text)
    out.write(text)
    return rep


# ----------------------------------------------------------------------
def _kv(items: Sequence[str]) -> Dict[str, str]:
    return dict(it.upper().split("=", 1) for it in items or [])


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="vespaw explore", description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("setup", help="write the seed directories")
    s.add_argument("cntl")
    s.add_argument("--strc")
    s.add_argument("-o", "--out", default="explore")
    s.add_argument("--magnetic", nargs="+", required=True, help="species names, e.g. CO NI")
    s.add_argument("--electrons", nargs="*", default=[], help="d electrons per species (CO=7), or f electrons (U=f2)")
    s.add_argument("--moments", nargs="*", default=[], help="nominal site moment in muB per "
                   "species (NI=2), sets the fixed total spin of each order (default from --electrons)")
    s.add_argument("--no-orbital", action="store_true")
    s.add_argument("--orbitals", nargs="*", help="orbital pool, e.g. DXY DYZ DXZ (default all)")
    s.add_argument("--max-seeds", type=int, default=24)
    s.add_argument("--max-orders", type=int, default=16)
    s.add_argument("--random-orbital", type=int, default=2)
    s.add_argument("--stage1-steps", type=int, default=300)
    s.add_argument("--stage2-steps", type=int, default=1000)
    s.add_argument("--stage2-psidyn", default=STAGE2_PSIDYN)
    s.add_argument("--spin-value", type=float, default=0.1, help="Hartree")
    s.add_argument("--orbital-value", type=float, default=0.05, help="Hartree")
    s.add_argument("--c1-tol", type=float, default=5e-4, help="eV")
    s.add_argument("--symprec", type=float, default=1e-3)
    s.add_argument("--seed", type=int, default=0)
    for name in ("run", "run-one", "slurm"):
        r = sub.add_parser(name)
        r.add_argument("dir")
        r.add_argument("--command", help="e.g. 'mpirun -np 4 vespaw {cntl}'")
        r.add_argument("--threads", type=int)
        if name == "run":
            r.add_argument("--jobs", type=int, default=1)
            r.add_argument("--only", nargs="*")
        if name == "run-one":
            r.add_argument("--index", type=int, required=True)
        if name == "slurm":
            r.add_argument("--submit", action="store_true")
            r.add_argument("--sbatch", default="", help="sbatch options in one string, "
                           "e.g. '--time=24:00:00 --partition=gpu'")
            r.add_argument("--preamble", default="", help="file with module loads etc.")
    rp = sub.add_parser("report")
    rp.add_argument("dir")
    rp.add_argument("--e-tol", type=float, default=1e-3, help="eV")
    rp.add_argument("--m-tol", type=float, default=0.1, help="muB")
    a = ap.parse_args(argv)
    if a.cmd == "setup":
        man = setup(Path(a.cntl), Path(a.out), a.magnetic, _kv(a.electrons), a.strc,
                    not a.no_orbital, a.max_seeds, a.max_orders, a.random_orbital,
                    a.stage1_steps, a.stage2_steps, a.stage2_psidyn, a.spin_value,
                    a.orbital_value, c1_tol=a.c1_tol, symprec=a.symprec, seed=a.seed,
                    orbital_pool=a.orbitals, moments=_kv(a.moments))
        print(f"{len(man['seeds'])} seeds in {a.out}: {' '.join(man['seeds'])}")
    elif a.cmd == "run":
        run(Path(a.dir), a.jobs, a.threads, a.command, a.only)
    elif a.cmd == "run-one":
        man = json.loads((Path(a.dir) / "manifest.json").read_text())
        run_seed(Path(a.dir) / man["seeds"][a.index], a.command, a.threads)
    elif a.cmd == "slurm":
        pre = Path(a.preamble).read_text() if a.preamble else ""
        print(slurm(Path(a.dir), a.submit, a.command, a.threads, a.sbatch.split(), pre))
    elif a.cmd == "report":
        report(Path(a.dir), a.e_tol, a.m_tol)
    return 0


if __name__ == "__main__":
    sys.exit(main())
