"""Pre-flight check of a VESPAW input deck (.cntl and its .strc).

    vespaw check FILE.cntl [--strc FILE.strc] [--quiet]
    python3 -m vespaw.check FILE.cntl

Finds mistakes that would otherwise stop a run after the setups have been
built, or let it run with an option that is silently ignored:

* leftover template placeholders (@NAME@), unbalanced !BLOCK ... !END;
* keywords and blocks that the input reader does not know, with a
  "did you mean" suggestion (the list of known names is extracted from
  the Fortran input reader, see python3 -m vespaw._extract_keys);
* combinations of options that the code refuses or that do not do what
  one expects (hybrids, GAMMASUPER, Mermin, SCAN, ...).

Every finding has a code (INP-nnn), a severity, the file and line, what
is wrong and what to do. Exit status: 0 no errors (warnings allowed),
2 at least one error, 1 the files could not be read.
"""
from __future__ import annotations

import difflib
import json
import os
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

# ---------------------------------------------------------------------------
#  catalog: code -> (severity, title, what to do)
# ---------------------------------------------------------------------------
CATALOG = {
    "INP-001": ("error", "template placeholder left in the input",
                "replace @NAME@ by a value (the deck was generated from a "
                "template and one substitution is missing)"),
    "INP-002": ("error", "block not closed",
                "add the missing !END (every !BLOCK needs one)"),
    "INP-003": ("error", "!END without an open block",
                "remove the extra !END or open the block it belongs to"),
    "INP-004": ("error", "structure file not found",
                "the run reads ROOT.strc next to ROOT.cntl; create it or "
                "pass --strc"),
    "INP-010": ("warning", "unknown keyword",
                "the input reader does not read this keyword, so it has no "
                "effect; check the spelling"),
    "INP-011": ("warning", "unknown block",
                "the input reader ignores this block (blocks are often "
                "renamed on purpose, e.g. !ORBPOT_OFF, to switch them off)"),
    "INP-020": ("error", "plane-wave hybrid with onsite hybrid",
                "!CONTROL!DFT!FOCK and !CONTROL!DFT!NTBO cannot be combined; "
                "use one of the two"),
    "INP-021": ("error", "plane-wave hybrid with GAMMASUPER=T",
                "remove GAMMASUPER=T; the standard Gamma-point storage works "
                "with hybrids"),
    "INP-022": ("error", "HSE screening with a functional other than PBE",
                "HFSCREEN (HSE06) is implemented for TYPE='PBE' only"),
    "INP-023": ("warning", "CDUAL below 4 with a plane-wave hybrid",
                "pair densities need CDUAL=4 (the default); smaller values "
                "truncate the exchange"),
    "INP-024": ("warning", "plane-wave hybrid from a cold start",
                "a hybrid iteration costs 100-200 semilocal iterations; "
                "converge PBE first and restart with START=F"),
    "INP-030": ("error", "SCAN or r2SCAN without TSCANDELOC=T",
                "add TSCANDELOC=T to !CONTROL!DFT (orbital-tau meta-GGA "
                "everywhere)"),
    "INP-031": ("error", "Mermin occupations with SAFEORTHO=T",
                "set SAFEORTHO=F in !CONTROL!PSIDYN; with SAFEORTHO=T the "
                "states are not eigenstates"),
    "INP-032": ("warning", "GAMMASUPER=T has no effect here",
                "half-sphere storage is used only at k=0 for scalar wave "
                "functions; it is ignored for spinors (NSPIN=3) and with "
                "TSCANDELOC=T"),
    "INP-033": ("warning", "GAMMASUPER=T on a mesh without k=0",
                "half-sphere storage applies only to the Gamma point"),
}


@dataclass
class Finding:
    code: str
    file: str
    line: int
    detail: str
    severity: str = ""

    def __post_init__(self):
        if not self.severity:
            self.severity = CATALOG[self.code][0]

    def render(self) -> str:
        sev, title, fix = CATALOG[self.code]
        where = f"{self.file}:{self.line}" if self.line else self.file
        return (f"{self.severity.upper()} {self.code} {title}\n"
                f"  where : {where}\n"
                f"  what  : {self.detail}\n"
                f"  fix   : {fix}")


# ---------------------------------------------------------------------------
#  parser for the CP-PAW linked-list input
# ---------------------------------------------------------------------------
@dataclass
class Block:
    name: str
    path: str
    line: int
    keys: dict = field(default_factory=dict)     # NAME -> (value string, line)
    children: list = field(default_factory=list)

    def find(self, path: str):
        """All blocks below this one whose path ends with PATH (e.g. 'DFT!FOCK').
        A block switched off with READ=F (and everything inside it) is skipped."""
        out = []
        if self.disabled():
            return out
        if self.path.endswith("!" + path) or self.path == path:
            out.append(self)
        for c in self.children:
            out.extend(c.find(path))
        return out

    def disabled(self) -> bool:
        v = self.get("READ")
        return v is not None and v.strip().strip(".").upper() in ("F", "FALSE")

    def get(self, key: str, default=None):
        k = _norm_key(key)
        for name, (val, _) in self.keys.items():
            if _norm_key(name) == k:
                return val
        return default


_KEY = re.compile(r"([A-Za-z][A-Za-z0-9_/\-\+]*(?:\[[^\]]*\])?)\s*=")
_BLOCK = re.compile(r"!([A-Za-z@][A-Za-z0-9_\-@]*)")


def _norm_key(k: str) -> str:
    return re.sub(r"\[.*?\]", "", k).upper()


def _strip_strings(s: str) -> str:
    """Blank out quoted strings so that '!' or '=' inside them are ignored."""
    return re.sub(r"'[^']*'", lambda m: "'" + " " * (len(m.group()) - 2) + "'", s)


def parse(path: Path, findings: list) -> Block:
    text = path.read_text(errors="replace").splitlines()
    root = Block("~", "", 0)
    stack = [root]
    fname = path.name
    for lineno, raw in enumerate(text, 1):
        if raw.lstrip().startswith("#"):
            continue
        for m in re.finditer(r"@[A-Za-z0-9_]+@", raw):
            findings.append(Finding("INP-001", fname, lineno,
                                    f"placeholder {m.group()}"))
        line = _strip_strings(raw)
        pos = 0
        tokens = []
        for m in _BLOCK.finditer(line):
            tokens.append((m.start(), "B", m.group(1)))
        for m in _KEY.finditer(line):
            tokens.append((m.start(), "K", m.group(1)))
        tokens.sort()
        eob = False
        for i, (start, kind, name) in enumerate(tokens):
            if kind == "B":
                up = name.upper()
                if up == "EOB":
                    eob = True
                    break
                if up == "END":
                    if len(stack) == 1:
                        findings.append(Finding("INP-003", fname, lineno, "!END"))
                    else:
                        stack.pop()
                    continue
                parent = stack[-1]
                b = Block(up, parent.path + "!" + up, lineno)
                parent.children.append(b)
                stack.append(b)
            else:
                end = tokens[i + 1][0] if i + 1 < len(tokens) else len(raw)
                val = raw[start:end].split("=", 1)[1].strip()
                stack[-1].keys[name] = (val, lineno)
        if eob:
            break
    for b in stack[1:]:
        findings.append(Finding("INP-002", fname, b.line, f"!{b.name} opened here"))
    return root


# ---------------------------------------------------------------------------
#  known names, extracted from the Fortran reader
# ---------------------------------------------------------------------------
def _known_names():
    p = Path(__file__).with_name("data") / "input_keys.json"
    try:
        d = json.loads(p.read_text())
        return set(d["keys"]), set(d["blocks"])
    except (OSError, ValueError, KeyError):
        return None, None


def _check_names(root: Block, fname: str, findings: list):
    keys, blocks = _known_names()
    if keys is None:
        return
    def walk(b: Block):
        for c in b.children:
            if c.name not in blocks and "@" not in c.name:
                if not re.search(r"_OFF$|^OFF_", c.name):
                    sug = difflib.get_close_matches(c.name, blocks, n=1, cutoff=0.75)
                    findings.append(Finding("INP-011", fname, c.line,
                        f"!{c.name}" + (f" (did you mean !{sug[0]}?)" if sug else "")))
                continue      # do not check keys of an ignored block
            for k, (_, ln) in c.keys.items():
                nk = _norm_key(k)
                if nk not in keys:
                    sug = difflib.get_close_matches(nk, keys, n=1, cutoff=0.75)
                    findings.append(Finding("INP-010", fname, ln,
                        f"{k} in !{c.path.lstrip('!')}"
                        + (f" (did you mean {sug[0]}?)" if sug else "")))
            walk(c)
    walk(root)


# ---------------------------------------------------------------------------
#  combinations of options
# ---------------------------------------------------------------------------
def _true(v) -> bool:
    return v is not None and v.strip().strip("'").upper().startswith(("T", ".T"))


def _num(v, default=None):
    try:
        return float(str(v).split()[0].replace("D", "E").replace("d", "e"))
    except (ValueError, IndexError, AttributeError):
        return default


def _line(b: Block, key: str) -> int:
    for name, (_, ln) in b.keys.items():
        if _norm_key(name) == _norm_key(key):
            return ln
    return b.line


def _check_combinations(cntl: Block, strc: Block | None, cf: str, sf: str,
                        findings: list):
    dft = (cntl.find("CONTROL!DFT") or [None])[0]
    if dft is None:
        return
    fock = (dft.find("DFT!FOCK") or [None])[0]
    ntbo = (dft.find("DFT!NTBO") or [None])[0]
    gen = (cntl.find("CONTROL!GENERIC") or [None])[0]
    four = (cntl.find("CONTROL!FOURIER") or [None])[0]
    psid = (cntl.find("CONTROL!PSIDYN") or [None])[0]
    merm = (cntl.find("CONTROL!MERMIN") or [None])[0]
    typ = (dft.get("TYPE") or "").strip("'\" ").upper()
    deloc = _true(dft.get("TSCANDELOC"))
    gsuper = _true(dft.get("GAMMASUPER"))

    if fock is not None:
        if ntbo is not None:
            findings.append(Finding("INP-020", cf, fock.line, "!FOCK and !NTBO"))
        if gsuper:
            findings.append(Finding("INP-021", cf, _line(dft, "GAMMASUPER"),
                                    "GAMMASUPER=T with !FOCK"))
        if (fock.get("HFSCREEN") or fock.get("MU")) and typ not in ("PBE", "10", ""):
            findings.append(Finding("INP-022", cf, fock.line, f"TYPE={typ}"))
        cdual = _num(four.get("CDUAL")) if four else None
        if cdual is not None and cdual < 4.0 - 1e-9:
            findings.append(Finding("INP-023", cf, _line(four, "CDUAL"),
                                    f"CDUAL={cdual:g}"))
        if gen is not None and _true(gen.get("START")):
            findings.append(Finding("INP-024", cf, _line(gen, "START"),
                                    "START=T with !FOCK"))
    if typ in ("SCAN", "R2SCAN", "21", "22") and not deloc:
        findings.append(Finding("INP-030", cf, _line(dft, "TYPE"), f"TYPE={typ}"))
    if merm is not None and psid is not None and _true(psid.get("SAFEORTHO")):
        findings.append(Finding("INP-031", cf, _line(psid, "SAFEORTHO"),
                                "!MERMIN with SAFEORTHO=T"))
    if gsuper and strc is not None:
        occ = (strc.find("STRUCTURE!OCCUPATIONS") or [None])[0]
        nspin = _num(occ.get("NSPIN"), 1) if occ else 1
        if nspin == 3 or deloc:
            findings.append(Finding("INP-032", cf, _line(dft, "GAMMASUPER"),
                                    "NSPIN=3" if nspin == 3 else "TSCANDELOC=T"))
        kp = (strc.find("STRUCTURE!KPOINTS") or [None])[0]
        if kp is not None:
            shift = (kp.get("SHIFT") or "0 0 0").split()
            if any(_num(s, 0) not in (0, None) for s in shift):
                findings.append(Finding("INP-033", cf, _line(dft, "GAMMASUPER"),
                                        f"SHIFT={' '.join(shift)}"))


# ---------------------------------------------------------------------------
#  driver
# ---------------------------------------------------------------------------
def check(cntl_path, strc_path=None):
    """Return the list of findings for a deck."""
    cntl_path = Path(cntl_path)
    findings: list = []
    cntl = parse(cntl_path, findings)
    if strc_path is None:
        strc_path = cntl_path.with_suffix(".strc")
    strc_path = Path(strc_path)
    strc = None
    if strc_path.exists():
        strc = parse(strc_path, findings)
    else:
        findings.append(Finding("INP-004", cntl_path.name, 0, str(strc_path)))
    _check_names(cntl, cntl_path.name, findings)
    if strc is not None:
        _check_names(strc, strc_path.name, findings)
    _check_combinations(cntl, strc, cntl_path.name, strc_path.name, findings)
    return findings


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    quiet = "--quiet" in argv          # errors only
    if quiet:
        argv.remove("--quiet")
    auto = "--auto" in argv            # called before a run: silent if clean
    if auto:
        argv.remove("--auto")
    strc = None
    if "--strc" in argv:
        i = argv.index("--strc")
        strc = argv[i + 1]
        del argv[i:i + 2]
    if len(argv) != 1 or argv[0] in ("-h", "--help"):
        print(__doc__.split("\n\n")[0] + "\n\n    vespaw check FILE.cntl "
              "[--strc FILE.strc] [--quiet]")
        return 1
    try:
        findings = check(argv[0], strc)
    except OSError as e:
        print(f"vespaw check: cannot read {e.filename}: {e.strerror}", file=sys.stderr)
        return 1
    nerr = sum(f.severity == "error" for f in findings)
    nwarn = len(findings) - nerr
    for f in sorted(findings, key=lambda f: (f.severity != "error", f.file, f.line)):
        if quiet and f.severity != "error":
            continue
        print(f.render(), file=sys.stderr)
    if (not quiet or nerr) and not (auto and not findings):
        print(f"vespaw check: {nerr} error(s), {nwarn} warning(s) in {argv[0]}",
              file=sys.stderr)
    return 2 if nerr else 0


if __name__ == "__main__":
    raise SystemExit(main())
