"""
The gqteashmd Input Builder's logic (no Toga): the job spec, gqteashmd's rules, the TOML text,
reading a .toml back, the geometry file and the optional `gqteashmd validate` through WSL.

Spec: docs/superpowers/specs/2026-11-30-gqteashmd-input-builder-design.md (sections 3 and 4).
The rules are ported from gqteashmd 0.5.0 (src/gqteashmd/config/schema.py and the stages'
check_config); the messages use its key names and wording. tools/check_gqteashmd_inputs.py runs
generated files through the real program.
"""
from __future__ import annotations

import json
import math
import os
import re
import shlex
import shutil
import subprocess
import sys
import tomllib
from dataclasses import dataclass, field, replace
from pathlib import Path, PureWindowsPath
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import gqteashmdKeywords as gk
from help import AtomicData

SCALAR_KINDS = (gk.INT, gk.FLOAT, gk.STR, gk.PATH, gk.BOOL, gk.CHOICE)
GEOMETRY_FILE_TYPES = ("xyz", "gjf", "com", "gau", "fchk", "fch", "log", "out", "pdb", "ent",
                       "mol", "sdf", "mol2")
STATE_LABEL = re.compile(r"^S([1-9][0-9]*)$")
NAME_PATTERN = re.compile(r"^[A-Za-z0-9_.-]+$")
DFT_GRID_MINIMUM = 5
SMALL_ENSEMBLE = 50
ACCEPTANCE_GUESS = 0.3
MAX_COUNTED_NCAS = 64          # above these the CASSCF state counts are estimated first
MAX_COUNTED_NELECAS = 128      # (_count_is_far_above)
# [dynamics] run length: "time" writes tmax_fs, "steps" writes n_steps (gqteashmd 0.4.0 takes
# exactly one of the two)
RUN_LENGTHS = ("time", "steps")
RUN_LENGTH_KEYS = {"dynamics.tmax_fs": "time", "dynamics.n_steps": "steps"}


def scalar_keys() -> Tuple[gk.KeySpec, ...]:
    """The keys with one control and one value (no lists, geometry or stage overrides)."""
    return tuple(k for k in gk.KEYS if k.kind in SCALAR_KINDS and k.table != "resources.stages")


SCALARS = scalar_keys()
OVERRIDE_SPECS = gk.table_keys("resources.stages")


# ----------------------------------------------------------------------
# The job spec
# ----------------------------------------------------------------------
@dataclass(frozen=True)
class Molecule:
    """Element symbols and Angstrom coordinates, in file order, and the file they came from."""
    atoms: Tuple[Tuple[str, float, float, float], ...]
    source: str = ""

    @property
    def formula(self) -> str:
        counts: Dict[str, int] = {}
        for element, *_ in self.atoms:
            counts[element] = counts.get(element, 0) + 1
        return "".join(e + (str(n) if n > 1 else "") for e, n in counts.items())


@dataclass(frozen=True)
class StageOverride:
    """One [resources.stages.<stage>] row; blank fields inherit the [resources] values."""
    stage: str
    max_parallel_tasks: str = ""
    threads_per_task: str = ""
    memory_mb_per_task: str = ""

    def text(self, key: str) -> str:
        return getattr(self, key)


@dataclass(frozen=True)
class GeometryCoordinate:
    """One [geometry] row: a kind (bond, angle, dihedral, pyramid), a name and the atom numbers
    as typed (1-based, separated by blanks and/or commas)."""
    kind: str = "bond"
    name: str = ""
    atoms: str = ""


@dataclass
class GqteashmdJobSpec:
    """The form as text: ``values`` maps every scalar KeySpec.name to its text; the rest are the
    lists, the energy window, the stage overrides, the [geometry] coordinates, the [dynamics]
    switch, the run length (one of RUN_LENGTHS) and the molecule."""
    values: Dict[str, str]
    states: Tuple[str, ...] = ()
    fit_states: Tuple[str, ...] = ()
    pause_after: Tuple[str, ...] = ()
    window: Tuple[str, str] = ("", "")
    overrides: Tuple[StageOverride, ...] = ()
    include_dynamics: bool = True
    molecule: Optional[Molecule] = None
    run_length: str = "time"
    coordinates: Tuple[GeometryCoordinate, ...] = ()

    def value(self, name: str) -> str:
        return (self.values.get(name) or "").strip()


def changed(spec: GqteashmdJobSpec, values: Optional[Dict[str, str]] = None,
            **fields: Any) -> GqteashmdJobSpec:
    """A copy with some values and/or fields replaced."""
    new = replace(spec, **fields)
    if values:
        new = replace(new, values={**new.values, **values})
    return new


def format_value(k: gk.KeySpec, value: Any) -> str:
    """The form text of a typed value (floats by repr, so a write-read round trip is exact)."""
    if value is None:
        return ""
    if k.kind == gk.BOOL:
        return "true" if value else "false"
    if k.kind == gk.FLOAT:
        return repr(float(value))
    if k.kind == gk.INT:
        return str(int(value))
    return str(value)


def defaults(cores: Optional[int] = None) -> GqteashmdJobSpec:
    """The builder's defaults (table 2.1); total_cores is this PC's core count."""
    values = {k.name: format_value(k, k.default) for k in SCALARS}
    values["resources.total_cores"] = str(cores if cores is not None else (os.cpu_count() or 1))
    return GqteashmdJobSpec(values=values)


def int_or_none(text: Optional[str]) -> Optional[int]:
    try:
        number = float((text or "").strip())
    except ValueError:
        return None
    return int(number) if math.isfinite(number) and number.is_integer() else None


def is_written(k: gk.KeySpec, method: Optional[str], include_dynamics: bool,
               run_length: str = "time") -> bool:
    """Whether a scalar key goes into the file: [dynamics] only when included, and of tmax_fs and
    n_steps only the one the run length names; [electronic.casscf] only for casscf, the functional
    never for casscf."""
    if k.table == "dynamics":
        return include_dynamics and RUN_LENGTH_KEYS.get(k.name, run_length) == run_length
    if k.table == "electronic.casscf":
        return method == "casscf"
    if k.name == "electronic.functional":
        return method != "casscf"
    return True


# ----------------------------------------------------------------------
# Parsing
# ----------------------------------------------------------------------
def _num(value: float) -> str:
    value = float(value)
    return str(int(value)) if value.is_integer() and abs(value) < 1e15 else repr(value)


def parse_scalar(k: gk.KeySpec, text: str) -> Any:
    """The typed value of one field; None when blank and blank is allowed; ValueError otherwise."""
    t = (text or "").strip()
    if not t:
        if k.default is None or k.optional:
            return None
        suffix = "" if k.required else f" (default {format_value(k, k.default)})"
        raise ValueError(f"{k.name} is required{suffix}")
    if k.kind == gk.INT:
        try:
            number = float(t)
        except ValueError:
            raise ValueError(f"{k.name} must be an integer (got '{t}')") from None
        if not math.isfinite(number) or not number.is_integer():
            raise ValueError(f"{k.name} must be an integer (got '{t}')")
        return int(number)
    if k.kind == gk.FLOAT:
        try:
            number = float(t)
        except ValueError:
            raise ValueError(f"{k.name} must be a number (got '{t}')") from None
        if not math.isfinite(number):
            raise ValueError(f"{k.name} must be a finite number (got '{t}')")
        return number
    if k.kind == gk.BOOL:
        if t not in ("true", "false"):
            raise ValueError(f"{k.name} must be true or false (got '{t}')")
        return t == "true"
    if k.kind == gk.CHOICE:
        if t not in k.choices:
            raise ValueError(f"{k.name} must be one of {', '.join(k.choices)} (got '{t}')")
        return t
    return t


def range_problem(k: gk.KeySpec, value: Any) -> Optional[str]:
    if k.kind not in (gk.INT, gk.FLOAT) or value is None:
        return None
    low_bad = k.low is not None and (value <= k.low if k.low_open else value < k.low)
    high_bad = k.high is not None and (value >= k.high if k.high_open else value > k.high)
    if not (low_bad or high_bad):
        return None
    parts = []
    if k.low is not None:
        parts.append(f"{'>' if k.low_open else '>='} {_num(k.low)}")
    if k.high is not None:
        parts.append(f"{'<' if k.high_open else '<='} {_num(k.high)}")
    return f"{k.name} = {_num(value)} must be {' and '.join(parts)}"


def pattern_problem(k: gk.KeySpec, value: Any) -> Optional[str]:
    if k.pattern and isinstance(value, str) and not re.fullmatch(k.pattern, value):
        return f"{k.name} = '{value}' may contain only letters, digits and _ . -"
    return None


def parse_values(spec: GqteashmdJobSpec) -> Tuple[Dict[str, Any], List[str], List[str]]:
    """Typed values of the keys that are written: (values, parse errors, range errors)."""
    values: Dict[str, Any] = {}
    parse_errors: List[str] = []
    range_errors: List[str] = []
    method = spec.value("electronic.method")
    for k in SCALARS:
        if not is_written(k, method, spec.include_dynamics, spec.run_length):
            continue
        try:
            value = parse_scalar(k, spec.values.get(k.name, ""))
        except ValueError as exc:
            parse_errors.append(str(exc))
            values[k.name] = None
            continue
        values[k.name] = value
        problem = range_problem(k, value) or pattern_problem(k, value)
        if problem:
            range_errors.append(problem)
    return values, parse_errors, range_errors


def parse_window(spec: GqteashmdJobSpec) -> Tuple[Optional[Tuple[float, float]], List[str]]:
    name = "selection.energy_window_eV"
    low, high = (s.strip() for s in spec.window)
    if not low and not high:
        return None, []
    if not low or not high:
        return None, [f"{name} needs both the low and the high value (or neither)"]
    try:
        lo, hi = float(low), float(high)
    except ValueError:
        return None, [f"{name} must be two numbers (got '{low}', '{high}')"]
    if not (math.isfinite(lo) and math.isfinite(hi)) or not 0 <= lo < hi:
        return (lo, hi), [f"{name} needs finite values with 0 <= lo < hi (got {low}, {high})"]
    return (lo, hi), []


def parse_overrides(spec: GqteashmdJobSpec):
    """([(stage, {key: int | None})], parse errors, range errors); rows with no value are skipped."""
    rows: List[Tuple[str, Dict[str, Optional[int]]]] = []
    parse_errors: List[str] = []
    range_errors: List[str] = []
    seen = set()
    for row in spec.overrides:
        texts = {k.key: row.text(k.key).strip() for k in OVERRIDE_SPECS}
        if not any(texts.values()):
            continue
        if row.stage not in gk.STAGE_NAMES:
            parse_errors.append(f"[resources.stages] '{row.stage}' is not a stage (one of "
                                f"{', '.join(gk.STAGE_NAMES)})")
            continue
        if row.stage in seen:
            parse_errors.append(f"[resources.stages.{row.stage}] appears twice")
            continue
        seen.add(row.stage)
        parsed: Dict[str, Optional[int]] = {}
        for k in OVERRIDE_SPECS:
            named = replace(k, table=f"resources.stages.{row.stage}")
            try:
                parsed[k.key] = parse_scalar(named, texts[k.key])
            except ValueError as exc:
                parse_errors.append(str(exc))
                parsed[k.key] = None
                continue
            problem = range_problem(named, parsed[k.key])
            if problem:
                range_errors.append(problem)
        rows.append((row.stage, parsed))
    return rows, parse_errors, range_errors


def parse_geometry(spec: GqteashmdJobSpec):
    """([(kind, name, [atom numbers])], parse errors); rows with no name and no atoms are skipped,
    a row that does not parse is left out of the list."""
    rows: List[Tuple[str, str, List[int]]] = []
    errors_: List[str] = []
    for row in spec.coordinates:
        name, text = row.name.strip(), row.atoms.strip()
        if not name and not text:
            continue
        label = f"geometry.{row.kind}.{name}"
        if row.kind not in gk.GEOMETRY_KINDS:
            errors_.append(f"{label}: '{row.kind}' is not a coordinate kind (one of "
                           f"{', '.join(gk.GEOMETRY_KINDS)})")
            continue
        atoms: List[int] = []
        try:
            for token in [t for t in re.split(r"[\s,]+", text) if t]:
                if not re.fullmatch(r"[+-]?[0-9]+", token):
                    raise ValueError
                atoms.append(int(token))
        except ValueError:
            errors_.append(f"{label}: atom numbers must be integers (got '{text}')")
            continue
        rows.append((row.kind, name, atoms))
    return rows, errors_


def geometry_written(spec: GqteashmdJobSpec) -> List[Tuple[str, str, List[int]]]:
    """The rows the file holds: gqteashmd's column order (bond, angle, dihedral, pyramid; input
    order within a kind), a repeated name within a kind left out (the first stays)."""
    rows = parse_geometry(spec)[0]
    kept, seen = [], set()
    for kind in gk.GEOMETRY_KINDS:
        for row_kind, name, atoms in rows:
            if row_kind == kind and (kind, name) not in seen:
                seen.add((kind, name))
                kept.append((kind, name, atoms))
    return kept


def _geometry_problems(spec: GqteashmdJobSpec) -> List[str]:
    """gqteashmd's [geometry] rules (GeometrySection, ShmdConfig, GeometryStage.check_config)."""
    rows, problems = parse_geometry(spec)
    if not rows and not problems:
        return []
    molecule = spec.molecule
    n_atoms = len(molecule.atoms) if molecule is not None else None
    file_name = (Path(molecule.source).name if molecule is not None and molecule.source
                 else "the geometry file")
    seen = set()
    for kind in gk.GEOMETRY_KINDS:
        for row_kind, name, atoms in rows:
            if row_kind != kind:
                continue
            label = f"geometry.{kind}.{name}"
            if not re.fullmatch(gk.GEOMETRY_NAME, name):
                problems.append(f"{label}: the name may contain only letters, digits, _ and -")
            if len(atoms) != gk.GEOMETRY_ATOMS[kind]:
                problems.append(f"{label} needs {gk.GEOMETRY_ATOMS[kind]} atom numbers, got "
                                f"{len(atoms)}")
            if any(a < 1 for a in atoms):
                problems.append(f"{label}: atom numbers start at 1 (got {atoms})")
            if len(set(atoms)) != len(atoms):
                problems.append(f"{label}: an atom appears twice ({atoms})")
            if (kind, name) in seen:
                problems.append(f"{label} appears twice in [geometry.{kind}]")
            seen.add((kind, name))
            if n_atoms is not None:
                beyond = [a for a in atoms if a > n_atoms]
                if beyond:
                    problems.append(f"{label}: atom {beyond[0]} does not exist; {file_name} has "
                                    f"{n_atoms} atoms")
    if not spec.include_dynamics:
        problems.append("[geometry] needs a [dynamics] table: the geometry analysis reads the "
                        "trajectories")
    return problems


def state_problems(name: str, states: Sequence[str]) -> List[str]:
    problems, seen = [], set()
    for s in states:
        if not STATE_LABEL.match(s):
            problems.append(f"{name}: '{s}' is not an excited singlet label (S1, S2, ...)")
        elif s in seen:
            problems.append(f"duplicate state {s} in {name}")
        seen.add(s)
    return problems


# ----------------------------------------------------------------------
# The checks (spec section 3)
# ----------------------------------------------------------------------
@dataclass
class Checked:
    errors: List[str] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return not self.errors


def _resource_problems(v: Dict[str, Any], rows) -> List[str]:
    cores, memory = v.get("resources.total_cores"), v.get("resources.total_memory_mb")
    base = (v.get("resources.max_parallel_tasks"), v.get("resources.threads_per_task"),
            v.get("resources.memory_mb_per_task"))
    checks = [("[resources]", base)]
    for stage, parsed in rows:
        own = (parsed.get("max_parallel_tasks"), parsed.get("threads_per_task"),
               parsed.get("memory_mb_per_task"))
        checks.append((f"[resources.stages.{stage}]",
                       tuple(o if o is not None else b for o, b in zip(own, base))))
    problems = []
    for label, (p, t, m) in checks:
        if None in (p, t, m, cores, memory):
            continue
        if p * t > cores:
            problems.append(f"{label}: max_parallel_tasks × threads_per_task = {p} × {t} = {p * t} "
                            f"exceeds total_cores = {cores}")
        if p * m > memory:
            problems.append(f"{label}: max_parallel_tasks × memory_mb_per_task = {p} × {m} = "
                            f"{p * m} MB exceeds total_memory_mb = {memory}")
    return problems


def _count_is_far_above(requested: int, ncas: int, nelecas: int, spin: str) -> bool:
    """Whether the Weyl count of a large active space (above MAX_COUNTED_NCAS orbitals or
    MAX_COUNTED_NELECAS electrons) is far above the requested states, from a log-gamma estimate.

    Above those sizes the exact binomials of an absurd active space (ncas = 10**6) take minutes,
    and the count is astronomically larger than any singlets or triplets value a user types, so
    the exact count is skipped. The estimate decides only with a margin of a factor e, and a large
    ncas with few electrons (CAS(2,65) has 2145 singlet states) still gets the exact count, so
    skipping cannot accept a file that gqteashmd refuses for the count."""
    if ncas <= MAX_COUNTED_NCAS and nelecas <= MAX_COUNTED_NELECAS:
        return False
    n, half = ncas, nelecas // 2

    def log_comb(a: int, b: int) -> float:
        return math.lgamma(a + 1) - math.lgamma(b + 1) - math.lgamma(a - b + 1)
    if spin == "singlet":
        log_count = log_comb(n + 1, half) + log_comb(n + 1, half + 1) - math.log(n + 1)
    elif half < 1 or half + 2 > n + 1:
        return False
    else:
        log_count = (math.log(3) + log_comb(n + 1, half - 1) + log_comb(n + 1, half + 2)
                     - math.log(n + 1))
    return requested < 1 or math.log(requested) < log_count - 1


def _electronic_problems(v: Dict[str, Any]) -> List[str]:
    problems = []
    method = v.get("electronic.method")
    singlets, triplets = v.get("electronic.singlets"), v.get("electronic.triplets")
    if method in ("tda", "tddft") and v.get("electronic.functional") is None:
        problems.append(f"electronic.functional is required for method = '{method}' "
                        "(use 'hf' for CIS/TDHF)")
    if method == "casscf":
        ncas, nel = v.get("electronic.casscf.ncas"), v.get("electronic.casscf.nelecas")
        # Below gqteashmd's bounds (>= 1) the range check reports it; the counts would raise.
        if ncas is not None and nel is not None and ncas >= 1 and nel >= 1:
            if nel % 2:
                problems.append("electronic.casscf.nelecas must be even for singlet states")
            if nel > 2 * ncas:
                problems.append(f"electronic.casscf.nelecas = {nel} must be at most 2 × ncas = "
                                f"{2 * ncas}")
            if not nel % 2 and nel <= 2 * ncas:
                for requested, count, spin in ((singlets, gk.n_singlet_csfs, "singlet"),
                                               (triplets, gk.n_triplet_csfs, "triplet")):
                    if requested is None or _count_is_far_above(requested, ncas, nel, spin):
                        continue
                    available = count(ncas, nel)
                    if requested > available:
                        problems.append(f"electronic.{spin}s = {requested} exceeds the "
                                        f"{available} {spin} states of CAS({nel},{ncas}) "
                                        f"(nelecas = {nel}, ncas = {ncas})")
    if singlets is not None and singlets < 2:
        problems.append("the excitations stage needs at least one excited state: [electronic] "
                        "singlets must be >= 2")
    return problems


def _selected_state_problems(v: Dict[str, Any], spec: GqteashmdJobSpec) -> List[str]:
    problems = []
    singlets = v.get("electronic.singlets")
    for name, states in (("selection.states", spec.states), ("analysis.fit_states", spec.fit_states)):
        if singlets is None:
            continue
        for s in states:
            match = STATE_LABEL.match(s)
            if match and int(match.group(1)) >= singlets:
                problems.append(f"{name}: {s} does not exist with [electronic] singlets = "
                                f"{singlets} (S0..S{singlets - 1})")
    if v.get("selection.mode") == "fixed" and len(spec.states) != 1:
        problems.append("selection.mode = 'fixed' needs exactly one state in selection.states")
    return problems


def _dynamics_problems(v: Dict[str, Any], molecule: Optional[Molecule]) -> List[str]:
    problems = []
    dt, tmax = v.get("dynamics.dt_fs"), v.get("dynamics.tmax_fs")
    if dt and tmax and dt > 0 and tmax > 0:
        if not dt < tmax:
            problems.append(f"dynamics.dt_fs = {_num(dt)} must be smaller than tmax_fs")
        else:
            ratio = tmax / dt
            if abs(ratio - round(ratio)) > 1e-9 * ratio:
                problems.append(f"dynamics.tmax_fs = {_num(tmax)} must be an integer multiple of "
                                f"dt_fs = {_num(dt)}")
    coupling = v.get("dynamics.coupling")
    if v.get("dynamics.hopping") == "fssh" and coupling != "nacdr":
        problems.append("dynamics.hopping = 'fssh' needs coupling = 'nacdr'")
    if v.get("dynamics.ekin_correction") == "parallel_nac" and coupling != "nacdr":
        problems.append("dynamics.ekin_correction = 'parallel_nac' needs coupling = 'nacdr'")
    method = v.get("electronic.method")
    if coupling == "nacdr" and method not in (None, "casscf"):
        problems.append("dynamics.coupling = 'nacdr' needs analytic NACs, which exist for "
                        "[electronic] method = 'casscf' only; use coupling = 'overlap'")
    triplets = v.get("electronic.triplets") or 0
    if triplets > 0:
        with_triplets = f"with [electronic] triplets = {triplets}"
        if coupling not in (None, "overlap"):
            problems.append(f"dynamics.coupling = '{coupling}' is not available {with_triplets} "
                            "(no triplet-triplet NACs); use coupling = 'overlap'")
        transformation = v.get("dynamics.gradient_transformation")
        if transformation not in (None, "none"):
            problems.append(f"dynamics.gradient_transformation = '{transformation}' is not "
                            f"available {with_triplets} (its NAC term needs the NACs between all "
                            "states); set gradient_transformation = 'none'")
        if v.get("dynamics.hopping") == "fssh":
            problems.append(f"dynamics.hopping = 'fssh' does not work with spin-orbit coupling "
                            f"({with_triplets}); use hopping = 'sharc'")
        if v.get("dynamics.ekin_correction") == "parallel_nac":
            problems.append("dynamics.ekin_correction = 'parallel_nac' does not work with "
                            f"spin-orbit coupling ({with_triplets}); use ekin_correction = "
                            "'parallel_vel'")
        if v.get("electronic.soc_operator") == "effective_charge" and molecule is not None:
            missing = sorted({e for e, *_ in molecule.atoms} - set(gk.EFFECTIVE_CHARGE_ELEMENTS))
            if missing:
                problems.append(f"Stage 'dynamics' with [electronic] triplets = {triplets} and "
                                "soc_operator = 'effective_charge': no established effective "
                                f"nuclear charge for {', '.join(missing)} (available: "
                                f"{', '.join(gk.EFFECTIVE_CHARGE_ELEMENTS)}); use soc_operator = "
                                "'somf'")
    return problems


def _other_problems(v: Dict[str, Any]) -> List[str]:
    problems = []
    if v.get("analysis.fit_population") == "quantum" and v.get("analysis.estimator") == "censored":
        problems.append('fit_population = "quantum" needs estimator = "complete" (the censored '
                        "estimator applies to the classical populations only)")
    if v.get("electronic.method") == "casscf" and v.get("frequencies.method") == "analytic":
        problems.append("frequencies.method = 'analytic': there is no analytic SA-CASSCF Hessian "
                        "in PySCF; use 'auto' or 'finite_difference'")
    if v.get("molecule.multiplicity") not in (None, 1):
        problems.append("the PySCF backend supports closed-shell singlet molecules only "
                        "(molecule.multiplicity = 1)")
    return problems


def _molecule_problems(molecule: Optional[Molecule], v: Dict[str, Any]) -> List[str]:
    if molecule is None:
        return ["Load a geometry (Load geometry...): [molecule] geometry needs a molecule"]
    if not molecule.atoms:
        return ["the geometry has no atoms"]
    problems = []
    unknown = sorted({e for e, *_ in molecule.atoms if e not in AtomicData.atomic_numbers})
    if unknown:
        problems.append(f"the geometry has unknown element(s): {', '.join(unknown)}")
    if any(not math.isfinite(c) for _, *xyz in molecule.atoms for c in xyz):
        problems.append("the geometry has non-finite coordinates")
    charge = v.get("molecule.charge")
    if not unknown and charge is not None:
        n_electrons = sum(AtomicData.atomic_numbers[e] for e, *_ in molecule.atoms) - charge
        if n_electrons <= 0 or n_electrons % 2:
            problems.append(f"charge {charge} and multiplicity 1 are inconsistent with "
                            f"{n_electrons} electrons (N_e = sum of Z - charge must be positive "
                            "and even)")
    return problems


def directory_problems(text: str) -> Tuple[List[str], List[str]]:
    """gqteashmd's preflight refuses a project directory on a Windows drive or under OneDrive."""
    t = (text or "").strip()
    if not t:
        return [], []
    if "\\" in t or re.match(r"^[A-Za-z]:", t):
        return [f"project.directory = '{t}' is a Windows path; gqteashmd runs under Linux: use a "
                "Linux path such as ~/gqteashmd-runs/<name>"], []
    if re.match(r"^/mnt/[A-Za-z](/|$)", t):
        return [f"project.directory = '{t}' is on a Windows drive (/mnt/<letter>), which "
                "gqteashmd refuses: use a Linux disk, such as ~/gqteashmd-runs/<name>"], []
    if any(part.lower() == "onedrive" or part.lower().startswith("onedrive - ")
           for part in t.split("/")):
        return [f"project.directory = '{t}' is under OneDrive, which gqteashmd refuses: use a "
                "Linux disk, such as ~/gqteashmd-runs/<name>"], []
    if not (t.startswith("/") or t.startswith("~")):
        return [], [f"project.directory = '{t}' is relative: gqteashmd puts it next to the input "
                    "file and refuses it if that is on a Windows drive (/mnt/c) or OneDrive"]
    return [], []


def machine_resources() -> Tuple[Optional[int], Optional[int]]:
    """This PC's cores and physical memory (MB; None when unknown)."""
    cores, memory = os.cpu_count(), None
    if sys.platform == "win32":
        import ctypes

        class _MemoryStatus(ctypes.Structure):
            _fields_ = [("dwLength", ctypes.c_ulong), ("dwMemoryLoad", ctypes.c_ulong),
                        ("ullTotalPhys", ctypes.c_ulonglong), ("ullAvailPhys", ctypes.c_ulonglong),
                        ("ullTotalPageFile", ctypes.c_ulonglong),
                        ("ullAvailPageFile", ctypes.c_ulonglong),
                        ("ullTotalVirtual", ctypes.c_ulonglong),
                        ("ullAvailVirtual", ctypes.c_ulonglong),
                        ("ullAvailExtendedVirtual", ctypes.c_ulonglong)]

        status = _MemoryStatus()
        status.dwLength = ctypes.sizeof(_MemoryStatus)
        if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(status)):
            memory = int(status.ullTotalPhys // (1024 * 1024))
    return cores, memory


def _warnings(spec: GqteashmdJobSpec, v: Dict[str, Any],
              machine: Tuple[Optional[int], Optional[int]]) -> List[str]:
    found = []
    dynamics = spec.include_dynamics
    functional = v.get("electronic.functional")
    grid = v.get("electronic.grid_level")
    if (dynamics and v.get("electronic.method") in ("tda", "tddft") and functional
            and functional.lower() != "hf" and grid is not None and grid < DFT_GRID_MINIMUM):
        found.append(f"electronic.grid_level = {grid} with the DFT functional {functional}: use "
                     f"{DFT_GRID_MINIMUM} or more for dynamics (PySCF's DFT gradients leave out "
                     "the grid response)")
    samples, trajectories = v.get("sampling.n_samples"), v.get("selection.n_trajectories")
    singlets = v.get("electronic.singlets")
    if (v.get("selection.mode") == "bright" and not v.get("selection.allow_fewer")
            and None not in (samples, trajectories, singlets)):
        candidates = len(spec.states) if spec.states else max(singlets - 1, 0)
        expected = samples * candidates * ACCEPTANCE_GUESS
        if expected < trajectories:
            found.append(f"sampling.n_samples × candidate states × {ACCEPTANCE_GUESS} = {samples} × "
                         f"{candidates} × {ACCEPTANCE_GUESS} = {expected:g} is below "
                         f"selection.n_trajectories = {trajectories}: the selection will probably "
                         "stop (raise n_samples or set allow_fewer = true)")
    if dynamics and trajectories is not None and trajectories < SMALL_ENSEMBLE:
        found.append(f"selection.n_trajectories = {trajectories}: the analysis flags ensembles of "
                     f"fewer than {SMALL_ENSEMBLE} trajectories as not statistically reliable")
    if dynamics and spec.run_length == "steps":
        found.append("dynamics.n_steps needs gqteashmd 0.4.0 or later: 0.3.0 and earlier refuse "
                     "it (use the total time, tmax_fs, for them)")
    if dynamics and (v.get("electronic.triplets") or 0) > 0:
        found.append("dynamics with triplets and spin-orbit coupling is new in gqteashmd 0.2.0: "
                     "not yet for reported results (see the student guide)")
    cores, memory = machine
    total_cores, total_memory = v.get("resources.total_cores"), v.get("resources.total_memory_mb")
    if cores and total_cores and total_cores > cores:
        found.append(f"resources.total_cores = {total_cores} is more than this PC's {cores} cores")
    if memory and total_memory and total_memory > memory:
        found.append(f"resources.total_memory_mb = {total_memory} is more than this PC's {memory} "
                     "MB (WSL usually gets about half of it)")
    return found


def check(spec: GqteashmdJobSpec, *,
          machine: Optional[Tuple[Optional[int], Optional[int]]] = None) -> Checked:
    """Every problem of the form (spec section 3): errors block a save, warnings do not."""
    values, parse_errors, range_errors = parse_values(spec)
    errors = parse_errors + range_errors
    errors += parse_window(spec)[1]
    rows, override_parse, override_range = parse_overrides(spec)
    errors += override_parse + override_range
    errors += state_problems("selection.states", spec.states)
    errors += state_problems("analysis.fit_states", spec.fit_states)
    errors += [f"workflow.pause_after: '{s}' is not a stage" for s in spec.pause_after
               if s not in gk.STAGE_NAMES]
    errors += _resource_problems(values, rows)
    errors += _electronic_problems(values)
    errors += _selected_state_problems(values, spec)
    if spec.include_dynamics:
        errors += _dynamics_problems(values, spec.molecule)
    errors += _other_problems(values)
    errors += _geometry_problems(spec)
    errors += _molecule_problems(spec.molecule, values)
    directory_errors, directory_warnings = directory_problems(spec.value("project.directory"))
    errors += directory_errors
    warnings = directory_warnings + _warnings(spec, values,
                                              machine if machine is not None else machine_resources())
    return Checked(errors, warnings)


# ----------------------------------------------------------------------
# The TOML text (spec sections 1 and 4)
# ----------------------------------------------------------------------
HEADER_LINES = (
    f"# gqteashmd {gk.GQTEASHMD_VERSION} input written by the gqteaWinToga gqteashmd Input Builder.",
    "# Check it with `gqteashmd validate <file>`, run it with `gqteashmd run <file>` (Linux/WSL).",
)
COMMENT_COLUMN = 40


def toml_string(text: str) -> str:
    """A TOML basic string (JSON's escapes are a subset of TOML's)."""
    return json.dumps(text, ensure_ascii=False)


def toml_list(items: Sequence[str]) -> str:
    return "[" + ", ".join(toml_string(s) for s in items) + "]"


def toml_value(k: gk.KeySpec, value: Any) -> str:
    if k.kind == gk.BOOL:
        return "true" if value else "false"
    if k.kind == gk.INT:
        return str(int(value))
    if k.kind == gk.FLOAT:
        return repr(float(value))
    return toml_string(str(value))


def _line(assignment: str, comment: str) -> str:
    return f"{assignment.ljust(COMMENT_COLUMN)}  # {comment}" if comment else assignment


def _key_line(k: gk.KeySpec, values: Dict[str, Any], spec: GqteashmdJobSpec, stem: str,
              method: Optional[str]) -> Optional[str]:
    if k.kind == gk.GEOMETRY:
        return _line(f"{k.key} = {toml_string(stem + '.xyz')}", k.comment)
    if k.kind == gk.STATES:
        states = spec.states if k.name == "selection.states" else spec.fit_states
        return _line(f"{k.key} = {toml_list(states)}", k.comment) if states else None
    if k.kind == gk.STAGES:
        return _line(f"{k.key} = {toml_list(spec.pause_after)}", k.comment)
    if k.kind == gk.WINDOW:
        window = parse_window(spec)[0]
        if window is None:
            return None
        return _line(f"{k.key} = [{repr(window[0])}, {repr(window[1])}]", k.comment)
    if (not is_written(k, method, spec.include_dynamics, spec.run_length)
            or values.get(k.name) is None):
        return None
    return _line(f"{k.key} = {toml_value(k, values[k.name])}", k.comment)


def toml_text(spec: GqteashmdJobSpec, stem: str) -> str:
    """The input file text; ValueError only when a value cannot be parsed (rules are check's)."""
    values, parse_errors, _ = parse_values(spec)
    window, window_errors = parse_window(spec)
    unparsable = list(parse_errors)
    if window is None:
        unparsable += window_errors
    rows, override_parse, _ = parse_overrides(spec)
    unparsable += override_parse
    unparsable += parse_geometry(spec)[1]
    if unparsable:
        raise ValueError("\n".join(f"- {e}" for e in unparsable))
    method = values.get("electronic.method")
    out = [*HEADER_LINES, "schema_version = 1", ""]
    for table in gk.TABLE_ORDER:
        if table == "resources.stages":
            for stage, parsed in rows:
                out.append(f"[resources.stages.{stage}]")
                out += [_line(f"{k.key} = {toml_value(k, parsed[k.key])}", k.comment)
                        for k in OVERRIDE_SPECS if parsed.get(k.key) is not None]
                out.append("")
            continue
        if table == "dynamics" and not spec.include_dynamics:
            continue
        if table == "electronic.casscf" and method != "casscf":
            continue
        out.append(f"[{table}]")
        for k in gk.table_keys(table):
            line = _key_line(k, values, spec, stem, method)
            if line is not None:
                out.append(line)
        out.append("")
    coordinates = geometry_written(spec)
    if coordinates:
        out.append("[geometry]")
        for kind, name, atoms in coordinates:
            key = name if re.fullmatch(gk.GEOMETRY_NAME, name) else toml_string(name)
            out.append(_line(f"{kind}.{key} = [{', '.join(str(a) for a in atoms)}]",
                             gk.GEOMETRY_MEANING[kind]))
        out.append("")
    return "\n".join(out).rstrip("\n") + "\n"


# ----------------------------------------------------------------------
# Reopening (spec section 4)
# ----------------------------------------------------------------------
KNOWN_TABLES = ("project", "molecule", "resources", "execution", "workflow", "electronic",
                "optimize", "frequencies", "sampling", "excitations", "selection", "dynamics",
                "analysis", "geometry")
_LIST_FIELDS = {"selection.states": "states", "analysis.fit_states": "fit_states",
                "workflow.pause_after": "pause_after"}
_EMPTY_LIST_MEANS = {"selection.states": "all excited singlets are candidates",
                     "analysis.fit_states": "gqteashmd's default fitted states"}


@dataclass
class Reopened:
    spec: GqteashmdJobSpec
    problems: List[str]
    geometry: Optional[str] = None


def _from_toml(k: gk.KeySpec, value: Any) -> str:
    """The form text of a TOML value; ValueError when its type does not fit the key."""
    if k.kind == gk.BOOL:
        if not isinstance(value, bool):
            raise ValueError
        return format_value(k, value)
    if k.kind == gk.INT:
        if isinstance(value, bool) or not isinstance(value, int):
            raise ValueError
        return str(value)
    if k.kind == gk.FLOAT:
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            raise ValueError
        return repr(float(value))
    if not isinstance(value, str) or (k.kind == gk.CHOICE and value not in k.choices):
        raise ValueError
    return value


def read_toml_text(text: str, name: str = "the input") -> Reopened:
    """A gqteashmd input into a spec; unknown keys and invalid values become problems."""
    try:
        data = tomllib.loads(text)
    except tomllib.TOMLDecodeError as exc:
        raise ValueError(f"{name} is not a valid TOML file: {exc}") from exc
    values = {k.name: "" if (k.required or k.optional) else format_value(k, k.default)
              for k in SCALARS}
    lists: Dict[str, Tuple[str, ...]] = {"states": (), "fit_states": (), "pause_after": ()}
    window = ("", "")
    overrides: List[StageOverride] = []
    coordinates: List[GeometryCoordinate] = []
    geometry: Optional[str] = None
    problems: List[str] = []
    version = gk.GQTEASHMD_VERSION

    def read_table(table_name: str, table: dict) -> None:
        nonlocal window, geometry
        specs = {k.key: k for k in gk.table_keys(table_name)}
        for key, value in table.items():
            if table_name == "resources" and key == "stages":
                read_stages(value)
                continue
            if table_name == "electronic" and key == "casscf" and isinstance(value, dict):
                read_table("electronic.casscf", value)
                continue
            k = specs.get(key)
            if k is None:
                problems.append(f"[{table_name}] {key} is not a gqteashmd {version} key")
                continue
            where = f"[{table_name}] {key} = {value!r}"
            if k.kind == gk.GEOMETRY:
                if isinstance(value, str):
                    geometry = value
                else:
                    problems.append(f"{where} is not a file name")
            elif k.kind in (gk.STATES, gk.STAGES):
                if isinstance(value, list) and all(isinstance(s, str) for s in value):
                    lists[_LIST_FIELDS[k.name]] = read_list(table_name, k, value)
                else:
                    problems.append(f"{where} is not a list of names; it is left out")
            elif k.kind == gk.WINDOW:
                numbers = isinstance(value, list) and len(value) == 2 and all(
                    isinstance(x, (int, float)) and not isinstance(x, bool) for x in value)
                if numbers:
                    window = (repr(float(value[0])), repr(float(value[1])))
                else:
                    problems.append(f"{where} is not two numbers; it is left out")
            else:
                try:
                    values[k.name] = _from_toml(k, value)
                except ValueError:
                    choices = f" (one of {', '.join(k.choices)})" if k.choices else ""
                    problems.append(f"{where} is not a valid {k.kind}{choices}; the default is kept")

    def read_list(table_name: str, k: gk.KeySpec, value: List[str]) -> Tuple[str, ...]:
        """The valid entries: stage names (pause_after) or excited-singlet labels, upper-cased;
        every other entry and a repeat is left out with a problem."""
        if not value and k.kind == gk.STATES:
            problems.append(f"[{table_name}] {k.key} = [] is empty, which gqteashmd refuses; it "
                            f"is left out (unset: {_EMPTY_LIST_MEANS[k.name]})")
            return ()
        kept: List[str] = []
        for entry in value:
            entry = entry.strip().upper() if k.kind == gk.STATES else entry.strip()
            where = f"[{table_name}] {k.key}: '{entry}'"
            if k.kind == gk.STAGES and entry not in gk.STAGE_NAMES:
                problems.append(f"{where} is not a stage (one of {', '.join(gk.STAGE_NAMES)}); "
                                "it is left out")
            elif k.kind == gk.STATES and not STATE_LABEL.match(entry):
                problems.append(f"{where} is not an excited singlet label (S1, S2, ...); it is "
                                "left out")
            elif entry in kept:
                problems.append(f"{where} is listed twice; the second is left out")
            else:
                kept.append(entry)
        return tuple(kept)

    def read_stages(value: Any) -> None:
        if not isinstance(value, dict):
            problems.append("[resources] stages is not a table of stages; it is left out")
            return
        for stage, row in value.items():
            if stage not in gk.STAGE_NAMES or not isinstance(row, dict):
                problems.append(f"[resources.stages] '{stage}' is not a stage; it is left out")
                continue
            texts = {}
            for key, number in row.items():
                if key not in {k.key for k in OVERRIDE_SPECS}:
                    problems.append(f"[resources.stages.{stage}] {key} is not a gqteashmd "
                                    f"{version} key")
                elif isinstance(number, bool) or not isinstance(number, int):
                    problems.append(f"[resources.stages.{stage}] {key} = {number!r} is not an "
                                    "integer; it is left out")
                else:
                    texts[key] = str(number)
            overrides.append(StageOverride(stage, **texts))

    def read_coordinates(table: dict) -> None:
        counted = 0
        for kind, entries in table.items():
            if kind not in gk.GEOMETRY_KINDS:
                problems.append(f"[geometry] {kind} is not a gqteashmd {version} key")
            elif not isinstance(entries, dict):
                problems.append(f"[geometry] {kind} is not a table of coordinates; it is left out")
            else:
                for name, atoms in entries.items():
                    counted += 1
                    if (isinstance(atoms, list) and all(
                            isinstance(a, int) and not isinstance(a, bool) for a in atoms)):
                        coordinates.append(GeometryCoordinate(
                            kind, name, " ".join(str(a) for a in atoms)))
                    else:
                        problems.append(f"[geometry.{kind}] {name} = {atoms!r} is not a list of "
                                        "integers; it is left out")
        if counted == 0:
            problems.append("[geometry] lists no coordinate, which gqteashmd refuses; it is left "
                            "out")

    if data.get("schema_version", 1) != 1:
        problems.append(f"schema_version = {data['schema_version']!r}: gqteashmd {version} reads "
                        "version 1 only")
    for table_name, table in data.items():
        if table_name == "schema_version":
            continue
        if table_name not in KNOWN_TABLES or not isinstance(table, dict):
            problems.append(f"'{table_name}' is not a gqteashmd {version} table")
            continue
        if table_name == "geometry":
            read_coordinates(table)
        else:
            read_table(table_name, table)
    run_length = "time"
    dynamics = data.get("dynamics")
    if isinstance(dynamics, dict):
        has_time, has_steps = "tmax_fs" in dynamics, "n_steps" in dynamics
        if has_time and has_steps:
            problems.append("[dynamics] give either tmax_fs or n_steps, not both; tmax_fs is kept")
        elif has_steps:
            run_length = "steps"
        elif not has_time:
            problems.append("[dynamics] needs tmax_fs or n_steps (the length of each trajectory); "
                            "the default tmax_fs is used")
    spec = GqteashmdJobSpec(values=values, states=lists["states"], fit_states=lists["fit_states"],
                            pause_after=lists["pause_after"], window=window,
                            overrides=tuple(overrides), include_dynamics="dynamics" in data,
                            run_length=run_length, coordinates=tuple(coordinates))
    return Reopened(spec, problems, geometry)


def comparable(spec: GqteashmdJobSpec) -> Dict[str, Any]:
    """What the file holds of a spec, typed: equal for a spec and its written-and-read copy."""
    values, _, _ = parse_values(spec)
    method = values.get("electronic.method")
    out: Dict[str, Any] = {k.name: values.get(k.name) for k in SCALARS
                           if is_written(k, method, spec.include_dynamics, spec.run_length)}
    out["selection.states"] = tuple(spec.states)
    out["analysis.fit_states"] = tuple(spec.fit_states)
    out["workflow.pause_after"] = tuple(spec.pause_after)
    out["selection.energy_window_eV"] = parse_window(spec)[0]
    out["resources.stages"] = tuple(
        (stage, tuple(sorted((key, v) for key, v in parsed.items() if v is not None)))
        for stage, parsed in parse_overrides(spec)[0])
    out["geometry"] = tuple((kind, name, tuple(atoms))
                            for kind, name, atoms in geometry_written(spec))
    out["include_dynamics"] = spec.include_dynamics
    out["run_length"] = spec.run_length if spec.include_dynamics else None
    return out


# ----------------------------------------------------------------------
# The files (spec section 4)
# ----------------------------------------------------------------------
def xyz_text(molecule: Molecule, comment: str) -> str:
    lines = [str(len(molecule.atoms)), comment]
    lines += [f"{e:<2s} {x:16.10f} {y:16.10f} {z:16.10f}" for e, x, y, z in molecule.atoms]
    return "\n".join(lines) + "\n"


def output_paths(folder, stem: str) -> Tuple[Path, Path]:
    stem = (stem or "").strip()
    if not NAME_PATTERN.match(stem):
        raise ValueError(f"The file name '{stem}' may contain only letters, digits and _ . -")
    text = str(folder or "").strip()
    if not text or not Path(text).is_dir():
        raise ValueError(f"The output folder '{text}' does not exist")
    return Path(text) / f"{stem}.toml", Path(text) / f"{stem}.xyz"


def geometry_text(molecule: Molecule, stem: str) -> str:
    """The text of the <stem>.xyz that Save writes."""
    return xyz_text(molecule, f"{stem}: written by the gqteaWinToga gqteashmd Input Builder")


def write_files(spec: GqteashmdJobSpec, folder, stem: str, *,
                write_xyz: bool = True) -> Tuple[Path, Path, str]:
    """Write <stem>.xyz and <stem>.toml (UTF-8, LF), then read the .toml back (spec 3.6).
    write_xyz=False leaves an existing <stem>.xyz alone (the window passes it when that file
    already holds exactly geometry_text)."""
    if spec.molecule is None:
        raise ValueError("Load a geometry first: the .xyz file is written from it")
    toml_path, xyz_path = output_paths(folder, stem)
    text = toml_text(spec, toml_path.stem)
    xyz = geometry_text(spec.molecule, toml_path.stem)
    try:
        if write_xyz:
            xyz_path.write_text(xyz, encoding="utf-8", newline="\n")
        toml_path.write_text(text, encoding="utf-8", newline="\n")
        written = toml_path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError) as exc:
        raise ValueError(f"Cannot write or read back {toml_path.name}: {exc}") from exc
    back = read_toml_text(written, toml_path.name)
    ours, theirs = comparable(spec), comparable(back.spec)
    differences = [name for name in ours if ours[name] != theirs.get(name)] + back.problems
    if differences:
        raise ValueError("Program error: the written file reads back differently ("
                         + ", ".join(differences) + "). Please report it.")
    return toml_path, xyz_path, text


def load_molecule(path) -> Tuple[Molecule, Optional[int], Optional[int], List[str]]:
    """A structure file the app reads (gaussianInput.load_geometry_file) as a Molecule, with the
    charge and multiplicity the file gives (None otherwise) and the loader's notes."""
    import gaussianInput    # its readers need numpy/scipy: loaded when a file is opened
    path = Path(path)
    geometry = gaussianInput.load_geometry_file(path)
    atoms = []
    for line in geometry.text.splitlines():
        tokens = line.split()
        if not tokens:
            continue
        if len(tokens) != 4:
            raise ValueError(f"{path.name}: unexpected geometry line '{line}'")
        element = tokens[0][:1].upper() + tokens[0][1:].lower()
        atoms.append((element, float(tokens[1]), float(tokens[2]), float(tokens[3])))
    if not atoms:
        raise ValueError(f"{path.name} contains no atoms")
    return Molecule(tuple(atoms), path.name), geometry.charge, geometry.multiplicity, list(
        geometry.notes)


def read_toml_file(path) -> Reopened:
    """Open input: the .toml into a spec, with the geometry it names loaded from beside it."""
    path = Path(path)
    try:
        text = path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError) as exc:
        raise ValueError(f"Cannot read {path.name}: {exc}") from exc
    reopened = read_toml_text(text, path.name)
    if not reopened.geometry:
        reopened.problems.append(f"{path.name} names no [molecule] geometry; load one")
        return reopened
    target = path.parent / reopened.geometry
    if not target.is_file():
        reopened.problems.append(f"the geometry file {reopened.geometry} named in {path.name} was "
                                 "not found next to it; load the geometry again")
        return reopened
    try:
        reopened.spec.molecule = load_molecule(target)[0]
    except ValueError as exc:
        reopened.problems.append(f"the geometry file {reopened.geometry} could not be read: {exc}")
    return reopened


# ----------------------------------------------------------------------
# The optional check with the real gqteashmd through WSL (spec section 4)
# ----------------------------------------------------------------------
DEFAULT_COMMAND = "conda activate gqteashmd-0.5.0 && gqteashmd"
DEFAULT_DISTRIBUTION = "(default distribution)"
VALIDATE_TIMEOUT_S = 60
COMMAND_HINT = ("The gqteashmd command was not found: check the 'gqteashmd command' field (for "
                "example: conda activate <environment> && gqteashmd).")


def linux_path(path) -> str:
    r"""The path as WSL sees it: 'C:\x\y' -> '/mnt/c/x/y', '\\wsl.localhost\Distro\home\y' -> '/home/y'."""
    p = PureWindowsPath(str(path))
    if re.fullmatch(r"[A-Za-z]:", p.drive):
        return "/mnt/" + p.drive[0].lower() + "/" + "/".join(p.parts[1:])
    if re.match(r"^\\\\(wsl\.localhost|wsl\$)\\[^\\]+$", p.drive, re.IGNORECASE):
        return "/" + "/".join(p.parts[1:])
    raise ValueError(f"{path} is not on a Windows drive or in a WSL distribution; WSL cannot reach it")


def next_steps(toml_path) -> str:
    toml_path = Path(toml_path)
    try:
        folder = linux_path(toml_path.parent)
    except ValueError:
        folder = str(toml_path.parent)
    return ("Next, in WSL (or Linux, after copying the folder):\n"
            f"  cd {shlex.quote(folder)}\n"
            f"  gqteashmd validate {toml_path.name}\n"
            f"  gqteashmd run {toml_path.name}")


def wsl_executable() -> Optional[str]:
    return shutil.which("wsl")


def parse_distributions(raw: bytes) -> List[str]:
    """`wsl -l -q` output (UTF-16 on Windows) as distribution names."""
    text = raw.decode("utf-16-le", errors="ignore") if raw[1:2] == b"\x00" else raw.decode(
        "utf-8", errors="ignore")
    names = [line.strip().strip("\x00").strip() for line in text.splitlines()]
    return [name for name in names if name]


def list_distributions(run: Callable = subprocess.run) -> List[str]:
    exe = wsl_executable()
    if not exe:
        return []
    try:
        done = run([exe, "-l", "-q"], capture_output=True, timeout=15)
    except (OSError, subprocess.TimeoutExpired):
        return []
    return parse_distributions(done.stdout) if done.returncode == 0 else []


def validate_command(exe: str, distro: str, command: str, toml_path) -> List[str]:
    """wsl.exe runs bash directly (--exec, no shell between): the user's command text is the
    script and the Linux path its own argument "$1", so a $, backtick or quote in a folder name
    reaches gqteashmd unchanged."""
    chosen = [] if distro in ("", DEFAULT_DISTRIBUTION) else ["-d", distro]
    return [exe, *chosen, "--exec", "bash", "-lc", f'{command} validate "$1"', "_",
            linux_path(toml_path)]


def environment_hint(command: str) -> str:
    """The hint for a conda environment that `conda activate` did not find."""
    match = re.search(r"conda\s+activate\s+(\S+)", command or "")
    name = f"The conda environment '{match.group(1)}'" if match else "The conda environment"
    return (f"{name} was not found: check the 'gqteashmd command' field (`conda env list` in WSL "
            "lists the environments; for example: conda activate <environment> && gqteashmd).")


@dataclass
class ValidateResult:
    ok: bool
    exit_code: Optional[int]
    text: str


def run_validate(distro: str, command: str, toml_path, run: Callable = subprocess.run,
                 exe: Optional[str] = None) -> ValidateResult:
    """`gqteashmd validate` on a saved file in WSL; its output unchanged, plus a hint when the
    command itself was not found."""
    exe = exe or wsl_executable()
    if not exe:
        return ValidateResult(False, None, "wsl.exe was not found: the gqteashmd check needs WSL "
                                           "with gqteashmd installed.")
    try:
        args = validate_command(exe, distro, command, toml_path)
        done = run(args, capture_output=True, timeout=VALIDATE_TIMEOUT_S)
    except subprocess.TimeoutExpired:
        return ValidateResult(False, None, f"gqteashmd validate did not finish in "
                                           f"{VALIDATE_TIMEOUT_S} s.")
    except (OSError, ValueError) as exc:
        return ValidateResult(False, None, f"gqteashmd validate could not be started: {exc}")
    output = (done.stdout or b"").decode("utf-8", errors="replace") + (done.stderr or b"").decode(
        "utf-8", errors="replace")
    text = output.strip() or f"(no output; exit code {done.returncode})"
    if "EnvironmentNameNotFound" in output or "Could not find conda environment" in output:
        text += "\n\n" + environment_hint(command)
    elif done.returncode == 127 or "command not found" in output:
        text += "\n\n" + COMMAND_HINT
    return ValidateResult(done.returncode == 0 and "is valid" in output, done.returncode, text)
