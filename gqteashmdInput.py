"""
The gqteashmd Input Builder's logic (no Toga): the job spec, gqteashmd's rules, the TOML text,
reading a .toml back, the geometry file and the optional `gqteashmd validate` through WSL.

Spec: docs/superpowers/specs/2026-11-30-gqteashmd-input-builder-design.md (sections 3 and 4).
The rules are ported from gqteashmd 0.2.0 (src/gqteashmd/config/schema.py and the stages'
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


@dataclass
class GqteashmdJobSpec:
    """The form as text: ``values`` maps every scalar KeySpec.name to its text; the rest are the
    lists, the energy window, the stage overrides, the [dynamics] switch and the molecule."""
    values: Dict[str, str]
    states: Tuple[str, ...] = ()
    fit_states: Tuple[str, ...] = ()
    pause_after: Tuple[str, ...] = ()
    window: Tuple[str, str] = ("", "")
    overrides: Tuple[StageOverride, ...] = ()
    include_dynamics: bool = True
    molecule: Optional[Molecule] = None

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


def is_written(k: gk.KeySpec, method: Optional[str], include_dynamics: bool) -> bool:
    """Whether a scalar key goes into the file: [dynamics] only when included, [electronic.casscf]
    only for casscf, the functional never for casscf."""
    if k.table == "dynamics":
        return include_dynamics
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
        if not is_written(k, method, spec.include_dynamics):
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


def _electronic_problems(v: Dict[str, Any]) -> List[str]:
    problems = []
    method = v.get("electronic.method")
    singlets, triplets = v.get("electronic.singlets"), v.get("electronic.triplets")
    if method in ("tda", "tddft") and v.get("electronic.functional") is None:
        problems.append(f"electronic.functional is required for method = '{method}' "
                        "(use 'hf' for CIS/TDHF)")
    if method == "casscf":
        ncas, nel = v.get("electronic.casscf.ncas"), v.get("electronic.casscf.nelecas")
        if ncas is not None and nel is not None:
            if nel % 2:
                problems.append("electronic.casscf.nelecas must be even for singlet states")
            if nel > 2 * ncas:
                problems.append(f"electronic.casscf.nelecas = {nel} must be at most 2 × ncas = "
                                f"{2 * ncas}")
            if not nel % 2 and nel <= 2 * ncas:
                available = gk.n_singlet_csfs(ncas, nel)
                if singlets is not None and singlets > available:
                    problems.append(f"electronic.singlets = {singlets} exceeds the {available} "
                                    f"singlet states of CAS({nel},{ncas}) (nelecas = {nel}, "
                                    f"ncas = {ncas})")
                available_t = gk.n_triplet_csfs(ncas, nel)
                if triplets is not None and triplets > available_t:
                    problems.append(f"electronic.triplets = {triplets} exceeds the {available_t} "
                                    f"triplet states of CAS({nel},{ncas}) (nelecas = {nel}, "
                                    f"ncas = {ncas})")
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
    errors += _molecule_problems(spec.molecule, values)
    directory_errors, directory_warnings = directory_problems(spec.value("project.directory"))
    errors += directory_errors
    warnings = directory_warnings + _warnings(spec, values,
                                              machine if machine is not None else machine_resources())
    return Checked(errors, warnings)
