# gqteashmd Input Builder Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** An Inputs-tab tool that writes a valid gqteashmd 0.2.0 TOML input (every key, dropdowns for the choices, defaults filled in), copies the geometry beside it, reopens existing inputs, applies gqteashmd's rules itself and can run the real `gqteashmd validate` through WSL.

**Architecture:** Table-driven, like the Gaussian 16 Input Builder. `gqteashmdKeywords.py` holds one `KeySpec` per key; `gqteashmdInput.py` (no Toga) holds the job spec, the checks, the TOML writer and reader, the geometry file and the WSL helpers; `gqteashmdInputBuilder.py` is the Toga window built from the table. A dev-time export of gqteashmd's own schema pins the table, and a dev-time script runs generated files through the real program.

**Tech Stack:** Python 3.13 (`tomllib`), Toga 0.5 (WinForms), pytest; gqteashmd 0.2.0 in WSL (Oracle Linux 9.5) for the dev-time scripts only.

**Spec:** [docs/superpowers/specs/2026-11-30-gqteashmd-input-builder-design.md](../specs/2026-11-30-gqteashmd-input-builder-design.md)

## Global Constraints

- Flat module tree, one tool per file; only the window imports Toga (`gqteashmdKeywords` and `gqteashmdInput` must import without it — subprocess tests).
- No new dependency: `tomllib` reads TOML, the TOML text is written by hand (no `tomli_w` in the venv).
- Target **gqteashmd 0.2.0**; `GQTEASHMD_VERSION = "0.2.0"`.
- Written files: UTF-8, LF line endings (`newline="\n"`), because gqteashmd reads them under Linux.
- Problems are collected, never raised one at a time; dialogs show one line per problem starting with `- `.
- Messages use gqteashmd's key names (`dynamics.tmax_fs`) and, where gqteashmd has one, its wording.
- Widgets are written only when a value changes (`_assign`); handlers are synchronous and `_syncing`-guarded (the Gaussian builder's rules).
- Tests run headless from `venv/src`: `..\Scripts\python.exe -m pytest tests/<file> -q` (PowerShell) or `cd /c/AJCamargo/gqteaWinToga/venv/src && ../Scripts/python.exe -m pytest tests/<file> -q` (Git Bash). The whole suite: `python -m pytest tests/ -q`; four tests fail on `main` already (CLAUDE.md: one in `test_meanResidenceTime.py`, three in `test_plotter.py`) — compare against that baseline.
- Commits: conventional subjects (`feat(gqteashmd): ...`, `test(gqteashmd): ...`, `docs(gqteashmd): ...`), one per task, ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`, on branch `feature/gqteashmd-input-builder`. Git runs from Windows in this repository.

## Plan rulings (binding where they differ from the spec)

- **PR1 (Save, spec §4):** Save uses the Gaussian builder's **File name (stem)** and **Output folder** fields with a Browse button instead of a save dialog (the user asked for the project's existing GUI patterns, and it is testable headless). The stem defaults to the project name and follows it until edited.
- **PR2 (Preview, spec §4):** Preview fills a **Preview** tab (preview text + messages), as the Gaussian builder does, instead of a separate window; a Help tab shows the help text.
- **PR3 (spec §1):** with `[dynamics]` left out, the dynamics and analysis **controls are disabled one by one** (not the tabs: tab disabling cannot be driven headless).
- **PR4 (spec §4):** the Windows → Linux path conversion is `gqteashmdInput.linux_path` (drive letters and `\\wsl.localhost\<distro>\...`), not `gaussianInput.wsl_path` (drive letters only); `wslpath` is not called.
- **PR5 (spec §3.5):** the machine warning compares `total_cores` and `total_memory_mb` with this PC (gqteashmd's own D17 warning compares those two).
- **PR6 (spec §5):** the dev-time export and check use the clean gqteashmd 0.2.0 environment of the release check, `~/release_check/0.2.0/env` in WSL (`gqteashmd 0.2.0 (commit 320bda1)`; the development environment is already 0.3.0.dev0).

---

### Task 1: The key table

**Files:**
- Create: `gqteashmdKeywords.py`
- Test: `tests/test_gqteashmdKeywords.py`

**Interfaces:**
- Produces: `GQTEASHMD_VERSION`; kind constants `INT, FLOAT, STR, PATH, BOOL, CHOICE, GEOMETRY, STATES, STAGES, WINDOW`; `STAGE_NAMES`, `TABLE_ORDER`, `TABS`, `CUSTOM`, `BASES`, `FUNCTIONALS`, `EFFECTIVE_CHARGE_ELEMENTS`, `CONVERGENCE_SETS`; `KeySpec` (frozen dataclass, `.name`); `KEYS: Tuple[KeySpec, ...]`; `BY_NAME: Dict[str, KeySpec]`; `table_keys(table) -> Tuple[KeySpec, ...]`; `n_singlet_csfs(ncas, nelecas) -> int`; `n_triplet_csfs(ncas, nelecas) -> int`.

- [ ] **Step 1: Write the failing test**

`tests/test_gqteashmdKeywords.py`:

```python
"""The gqteashmd Input Builder's key table (gqteashmdKeywords), against itself."""
import subprocess
import sys
from pathlib import Path

import pytest

import gqteashmdKeywords as gk

SRC = Path(__file__).resolve().parents[1]
KINDS = {gk.INT, gk.FLOAT, gk.STR, gk.PATH, gk.BOOL, gk.CHOICE, gk.GEOMETRY, gk.STATES, gk.STAGES,
         gk.WINDOW}


def test_names_are_unique_and_tables_known():
    names = [k.name for k in gk.KEYS]
    assert len(names) == len(set(names)) == 83
    assert {k.table for k in gk.KEYS} == set(gk.TABLE_ORDER)
    assert set(gk.BY_NAME) == set(names)


def test_every_key_has_a_kind_and_a_comment():
    for k in gk.KEYS:
        assert k.kind in KINDS, k.name
        assert k.comment, k.name


def test_choices_hold_their_default():
    for k in gk.KEYS:
        if k.kind == gk.CHOICE:
            assert k.choices and k.default in k.choices, k.name
        else:
            assert not k.choices, k.name


def test_numeric_defaults_lie_in_their_bounds():
    for k in gk.KEYS:
        if k.kind not in (gk.INT, gk.FLOAT) or k.default is None:
            continue
        if k.low is not None:
            assert k.default > k.low if k.low_open else k.default >= k.low, k.name
        if k.high is not None:
            assert k.default < k.high if k.high_open else k.default <= k.high, k.name


def test_tabs_cover_every_table_but_the_overrides():
    tables = [t for _, group in gk.TABS for t in group]
    assert sorted(tables) == sorted(t for t in gk.TABLE_ORDER if t != "resources.stages")


def test_table_keys_keep_the_table_order():
    assert [k.key for k in gk.table_keys("resources.stages")] == [
        "max_parallel_tasks", "threads_per_task", "memory_mb_per_task"]


@pytest.mark.parametrize("ncas, nelecas, singlets, triplets", [
    (2, 2, 3, 1), (4, 4, 20, 15), (3, 4, 6, 3), (1, 0, 1, 0)])
def test_cas_state_counts(ncas, nelecas, singlets, triplets):
    """The Weyl counts gqteashmd uses (CAS(4,4): 15 triplets, its CLAUDE.md)."""
    assert gk.n_singlet_csfs(ncas, nelecas) == singlets
    assert gk.n_triplet_csfs(ncas, nelecas) == triplets


def test_the_table_imports_no_toga():
    code = "import sys, gqteashmdKeywords; print('toga' in sys.modules)"
    done = subprocess.run([sys.executable, "-c", code], cwd=SRC, capture_output=True, text=True)
    assert done.stdout.strip() == "False", done.stderr
```

- [ ] **Step 2: Run test to verify it fails**

Run: `../Scripts/python.exe -m pytest tests/test_gqteashmdKeywords.py -q`
Expected: FAIL with `ModuleNotFoundError: No module named 'gqteashmdKeywords'`.

- [ ] **Step 3: Write the module**

`gqteashmdKeywords.py`:

```python
"""
The keys of the gqteashmd 0.2.0 input file as one table (no Toga).

Spec: docs/superpowers/specs/2026-11-30-gqteashmd-input-builder-design.md (section 2.1). The window
(gqteashmdInputBuilder) builds one control per entry and gqteashmdInput checks, writes and reads
them, so a new gqteashmd key is one entry here. tests/test_gqteashmdKeywords.py and
tests/test_gqteashmdSchema.py compare the table with itself and with an export of gqteashmd's own
schema (tests/data/gqteashmd/schema_0.2.0.json, written by tools/export_gqteashmd_schema.py).
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any, Dict, Optional, Tuple

GQTEASHMD_VERSION = "0.2.0"

INT, FLOAT, STR, PATH, BOOL, CHOICE = "int", "float", "str", "path", "bool", "choice"
GEOMETRY, STATES, STAGES, WINDOW = "geometry", "states", "stages", "window"

STAGE_NAMES = ("prepare", "optimize", "frequencies", "sampling", "excitations", "selection",
               "dynamics", "analysis")
TABLE_ORDER = ("project", "molecule", "resources", "resources.stages", "execution", "workflow",
               "electronic", "electronic.casscf", "optimize", "frequencies", "sampling",
               "excitations", "selection", "dynamics", "analysis")
TABS = (
    ("Project & resources", ("project", "molecule", "resources", "execution", "workflow")),
    ("Electronic structure", ("electronic", "electronic.casscf")),
    ("Geometry & frequencies", ("optimize", "frequencies")),
    ("Sampling & excitations", ("sampling", "excitations", "selection")),
    ("Dynamics", ("dynamics",)),
    ("Analysis", ("analysis",)),
)
CUSTOM = "Custom..."
BASES = ("sto-3g", "6-31g", "6-31g*", "6-31+g*", "def2-svp", "def2-tzvp", "cc-pvdz", "aug-cc-pvdz")
FUNCTIONALS = ("hf", "b3lyp", "pbe0", "cam-b3lyp", "wb97x-d")
EFFECTIVE_CHARGE_ELEMENTS = ("H", "C", "O", "S")
CONVERGENCE_SETS = ("GAU", "GAU_LOOSE", "GAU_TIGHT", "GAU_VERYTIGHT", "NWCHEM_LOOSE", "TURBOMOLE",
                    "INTERFRAG_TIGHT")


@dataclass(frozen=True)
class KeySpec:
    """One key of the input file.

    ``default`` is the builder's default (None = left out of the file); ``required`` marks the keys
    gqteashmd has no default for; an ``optional`` key may be left blank (unset); bounds are
    ``low``/``high`` with ``*_open`` for strict inequalities; ``fixed`` keys are shown read-only.
    """
    table: str
    key: str
    kind: str
    default: Any
    comment: str
    advanced: bool = False
    choices: Tuple[str, ...] = ()
    low: Optional[float] = None
    low_open: bool = False
    high: Optional[float] = None
    high_open: bool = False
    required: bool = False
    optional: bool = False
    pattern: Optional[str] = None
    min_length: Optional[int] = None
    fixed: bool = False

    @property
    def name(self) -> str:
        return f"{self.table}.{self.key}"


def _k(table: str, key: str, kind: str, default: Any, comment: str, **options: Any) -> KeySpec:
    return KeySpec(table, key, kind, default, comment, **options)


KEYS: Tuple[KeySpec, ...] = (
    # [project]
    _k("project", "name", STR, "my_molecule", "letters, digits, _ . - only", required=True,
       pattern=r"^[A-Za-z0-9_.-]+$"),
    _k("project", "directory", PATH, "~/gqteashmd-runs/my_molecule",
       "results; a Linux disk, not /mnt/c or OneDrive", required=True),
    _k("project", "seed", INT, 12345, "master random seed of the whole workflow", low=0),
    # [molecule]
    _k("molecule", "geometry", GEOMETRY, "", "XYZ file in Angstrom, written next to this file",
       required=True),
    _k("molecule", "charge", INT, 0, "total charge"),
    _k("molecule", "multiplicity", INT, 1, "closed-shell singlets only", low=1, fixed=True),
    # [resources]
    _k("resources", "total_cores", INT, 8, "cores of the workstation gqteashmd may use",
       required=True, low=1),
    _k("resources", "total_memory_mb", INT, 4000,
       "RAM (MB) gqteashmd may use; WSL gets about half the PC's", required=True, low=100),
    _k("resources", "max_parallel_tasks", INT, 1, "tasks running at the same time", low=1),
    _k("resources", "threads_per_task", INT, 1, "OpenMP/BLAS threads per task", low=1),
    _k("resources", "memory_mb_per_task", INT, 2000, "PySCF max_memory per task (MB)", low=100),
    # [resources.stages.<stage>] (rows of the window, not single controls)
    _k("resources.stages", "max_parallel_tasks", INT, None,
       "per-stage override (blank = the [resources] value)", advanced=True, low=1),
    _k("resources.stages", "threads_per_task", INT, None, "per-stage override", advanced=True,
       low=1),
    _k("resources.stages", "memory_mb_per_task", INT, None, "per-stage override (MB)",
       advanced=True, low=100),
    # [execution]
    _k("execution", "max_attempts", INT, 2, "attempts per task for retryable failures",
       advanced=True, low=1),
    _k("execution", "poll_interval_s", FLOAT, 0.5, "controller polling interval", advanced=True,
       low=0, low_open=True),
    _k("execution", "stop_grace_period_s", FLOAT, 30.0, "time running tasks get to stop",
       advanced=True, low=0),
    _k("execution", "min_free_disk_mb", INT, 1000, "refuse to start with less free disk (MB)",
       advanced=True, low=0),
    # [workflow]
    _k("workflow", "pause_after", STAGES, (), "stages to pause after for review"),
    # [electronic]
    _k("electronic", "method", CHOICE, "tda", "casscf = SA-CASSCF; tda/tddft = linear response",
       required=True, choices=("casscf", "tda", "tddft")),
    _k("electronic", "basis", STR, "def2-svp", "PySCF basis set name", required=True,
       min_length=1),
    _k("electronic", "functional", STR, "b3lyp", "tda/tddft only; hf = CIS/TDHF", optional=True),
    _k("electronic", "singlets", INT, 3, "singlet states INCLUDING S0", required=True, low=1),
    _k("electronic", "triplets", INT, 0, "triplet states (spin-orbit coupling)", low=0),
    _k("electronic", "grid_level", INT, 3, "DFT grid; use 5 or more for dynamics", advanced=True,
       low=0, high=9),
    _k("electronic", "scf_conv_tol", FLOAT, 1e-10, "SCF energy convergence (Eh)", advanced=True,
       low=0, low_open=True),
    _k("electronic", "scf_max_cycle", INT, 100, "SCF iterations", advanced=True, low=1),
    _k("electronic", "td_conv_tol", FLOAT, 1e-8, "TDA/TDDFT convergence", advanced=True, low=0,
       low_open=True),
    _k("electronic", "overlap_norm_kept", FLOAT, 0.9999, "norm kept when truncating determinants",
       advanced=True, low=0.9, low_open=True, high=1.0),
    _k("electronic", "soc_operator", CHOICE, "somf", "spin-orbit operator (with triplets)",
       advanced=True, choices=("somf", "effective_charge")),
    # [electronic.casscf]
    _k("electronic.casscf", "ncas", INT, 2, "active orbitals", required=True, low=1),
    _k("electronic.casscf", "nelecas", INT, 2, "active electrons (even)", required=True, low=1),
    _k("electronic.casscf", "conv_tol", FLOAT, 1e-10, "CASSCF energy convergence", advanced=True,
       low=0, low_open=True),
    _k("electronic.casscf", "conv_tol_grad", FLOAT, 1e-6, "CASSCF gradient convergence",
       advanced=True, low=0, low_open=True),
    # [optimize]
    _k("optimize", "enabled", BOOL, True, "false: use the input geometry as it is"),
    _k("optimize", "convergence", CHOICE, "GAU", "geomeTRIC convergence set",
       choices=CONVERGENCE_SETS),
    _k("optimize", "max_steps", INT, 100, "optimization steps", advanced=True, low=1),
    # [frequencies]
    _k("frequencies", "method", CHOICE, "auto", "analytic Hessian or finite differences",
       choices=("auto", "analytic", "finite_difference")),
    _k("frequencies", "fd_step_bohr", FLOAT, 0.005, "finite-difference displacement",
       advanced=True, low=0, low_open=True, high=0.1),
    _k("frequencies", "imaginary_cutoff_cm1", FLOAT, 20.0, "imaginary modes above this are errors",
       advanced=True, low=0),
    # [sampling]
    _k("sampling", "n_samples", INT, 200, "Wigner-sampled geometries and velocities", low=1),
    _k("sampling", "temperature_K", FLOAT, 0.0, "0 = zero-point distribution", low=0),
    _k("sampling", "low_frequency_cutoff_cm1", FLOAT, 10.0, "modes below this are not sampled",
       advanced=True, low=0, low_open=True),
    # [excitations]
    _k("excitations", "include_reference", BOOL, True, "also excite the reference geometry"),
    _k("excitations", "broadening_fwhm_eV", FLOAT, 0.1, "Gaussian width of the spectrum", low=0,
       low_open=True),
    _k("excitations", "samples_per_task", INT, 1, "samples per task", advanced=True, low=1),
    _k("excitations", "max_failed_fraction", FLOAT, 0.05, "stop if more samples than this fail",
       advanced=True, low=0, high=1, high_open=True),
    _k("excitations", "spectrum_step_eV", FLOAT, 0.01, "energy grid step of the spectrum",
       advanced=True, low=0, low_open=True),
    # [selection]
    _k("selection", "mode", CHOICE, "bright", "bright: by oscillator strength; fixed: one state",
       choices=("bright", "fixed")),
    _k("selection", "states", STATES, None, "candidate initial states (none = all excited singlets)"),
    _k("selection", "energy_window_eV", WINDOW, None, "accepted excitation energies (blank = all)"),
    _k("selection", "n_trajectories", INT, 100, "trajectories to start (50 or more)", low=1),
    _k("selection", "weighting", CHOICE, "f_over_dE2", "bright-mode weight", advanced=True,
       choices=("f_over_dE2", "f")),
    _k("selection", "allow_fewer", BOOL, False, "accept fewer trajectories than requested",
       advanced=True),
    # [dynamics]
    _k("dynamics", "tmax_fs", FLOAT, 100.0, "length of each trajectory; a multiple of dt_fs",
       required=True, low=0, low_open=True),
    _k("dynamics", "dt_fs", FLOAT, 0.5, "time step", low=0, low_open=True),
    _k("dynamics", "coupling", CHOICE, "overlap", "overlap: every method; nacdr: casscf only",
       choices=("overlap", "nacdr")),
    _k("dynamics", "hopping", CHOICE, "sharc", "surface-hopping probability",
       choices=("sharc", "fssh", "none")),
    _k("dynamics", "decoherence", CHOICE, "edc", "decoherence correction", choices=("edc", "none")),
    _k("dynamics", "hop_energy", CHOICE, "current", "energy kept at a hop (previous = SHARC's rule)",
       choices=("current", "previous")),
    _k("dynamics", "energy_drift_limit_eV", FLOAT, 0.5, "stop a trajectory beyond this drift",
       low=0, low_open=True),
    _k("dynamics", "energy_jump_limit_eV", FLOAT, 0.1, "reject a step whose total energy jumps more",
       low=0, low_open=True),
    _k("dynamics", "stop_after_s0_fs", FLOAT, None, "stop after this long in S0 (blank = never)",
       low=0, low_open=True),
    _k("dynamics", "nsubsteps", INT, 25, "electronic substeps per step", advanced=True, low=1),
    _k("dynamics", "ekin_correction", CHOICE, "parallel_vel", "velocity adjustment at a hop",
       advanced=True, choices=("parallel_vel", "parallel_nac")),
    _k("dynamics", "frustrated", CHOICE, "keep", "frustrated hops", advanced=True,
       choices=("keep", "reflect")),
    _k("dynamics", "decoherence_param_Eh", FLOAT, 0.1, "EDC parameter C", advanced=True, low=0,
       low_open=True),
    _k("dynamics", "edc_convention", CHOICE, "sharc", "EDC convention", advanced=True,
       choices=("sharc", "granucci_persico")),
    _k("dynamics", "substep_interpolation", CHOICE, "midpoint", "substep interpolation",
       advanced=True, choices=("midpoint", "endpoint")),
    _k("dynamics", "gradient_transformation", CHOICE, "ngt", "none is required with triplets",
       advanced=True, choices=("ngt", "none")),
    _k("dynamics", "eselect_eV", FLOAT, None, "gradients only within this energy (blank = all)",
       advanced=True, low=0, low_open=True),
    _k("dynamics", "overlap_threshold", FLOAT, 0.5, "smallest accepted overlap", advanced=True,
       low=0, low_open=True, high=1, high_open=True),
    _k("dynamics", "max_step_halvings", INT, 3, "step halvings before a trajectory ends",
       advanced=True, low=0, high=6),
    _k("dynamics", "output_every", INT, 1, "keep every n-th step in output.h5", advanced=True,
       low=1),
    _k("dynamics", "max_failed_fraction", FLOAT, 0.1, "tolerated fraction of failed tasks",
       advanced=True, low=0, high=1, high_open=True),
    # [analysis]
    _k("analysis", "enabled", BOOL, True, "run the analysis after the dynamics"),
    _k("analysis", "estimator", CHOICE, "censored", "how ended-early trajectories enter",
       choices=("censored", "complete")),
    _k("analysis", "fit_states", STATES, None, "fitted population (none = gqteashmd's default)"),
    _k("analysis", "fit_population", CHOICE, "classical", "quantum needs estimator = complete",
       choices=("classical", "quantum")),
    _k("analysis", "n_bootstrap", INT, 1000, "bootstrap resamples", advanced=True, low=100),
    _k("analysis", "energy_jump_eV", FLOAT, 0.1, "flag trajectories with a larger jump",
       advanced=True, low=0, low_open=True),
    _k("analysis", "exclude_energy_jumps", BOOL, False, "leave flagged trajectories out",
       advanced=True),
    _k("analysis", "warn_excluded_fraction", FLOAT, 0.2, "warn above this excluded fraction",
       advanced=True, low=0, high=1),
)

BY_NAME: Dict[str, KeySpec] = {k.name: k for k in KEYS}


def table_keys(table: str) -> Tuple[KeySpec, ...]:
    """The keys of one table, in table order."""
    return tuple(k for k in KEYS if k.table == table)


def n_singlet_csfs(ncas: int, nelecas: int) -> int:
    """Singlet CSFs of CAS(nelecas, ncas), nelecas even (Weyl formula; gqteashmd's own)."""
    n, half = ncas, nelecas // 2
    return math.comb(n + 1, half) * math.comb(n + 1, half + 1) // (n + 1)


def n_triplet_csfs(ncas: int, nelecas: int) -> int:
    """Triplet CSFs of CAS(nelecas, ncas), nelecas even (Weyl formula with S = 1)."""
    n, half = ncas, nelecas // 2
    if half < 1:
        return 0
    return 3 * math.comb(n + 1, half - 1) * math.comb(n + 1, half + 2) // (n + 1)
```

- [ ] **Step 4: Run test to verify it passes**

Run: `../Scripts/python.exe -m pytest tests/test_gqteashmdKeywords.py -q`
Expected: 11 passed.

- [ ] **Step 5: Commit**

```bash
git add gqteashmdKeywords.py tests/test_gqteashmdKeywords.py
git commit -m "feat(gqteashmd): the key table of the gqteashmd 0.2.0 input" -m "Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 2: The table against gqteashmd's own schema

**Files:**
- Create: `tools/export_gqteashmd_schema.py`
- Create (generated): `tests/data/gqteashmd/schema_0.2.0.json`
- Test: `tests/test_gqteashmdSchema.py`

**Interfaces:**
- Consumes: `gk.KEYS`, `gk.BY_NAME`, kind constants (Task 1).
- Produces: the JSON export `{"gqteashmd": "0.2.0", "tables": {table: {key: {"type", "choices", "default", "required", "bounds"}}}}`.

- [ ] **Step 1: Write the export script**

`tools/export_gqteashmd_schema.py`:

```python
"""Dev-time: export gqteashmd's input schema for the gqteashmd Input Builder's table test.

Never run by the suite. Run it in WSL, with the gqteashmd release the builder targets, from
venv/src (paths as WSL sees them):

    ~/release_check/0.2.0/env/bin/python tools/export_gqteashmd_schema.py \
        tests/data/gqteashmd/schema_0.2.0.json

It writes every table, key, type, default, choices and bounds of gqteashmd's pydantic models;
tests/test_gqteashmdSchema.py then requires gqteashmdKeywords.KEYS to agree with it.
"""
import json
import sys
import types
import typing
from pathlib import Path

import gqteashmd
from gqteashmd.config import schema as s
from pydantic_core import PydanticUndefined

TABLES = {
    "project": (s.ProjectSection, ()),
    "molecule": (s.MoleculeSection, ()),
    "resources": (s.ResourcesSection, ("stages",)),
    "resources.stages": (s.StageResources, ()),
    "execution": (s.ExecutionSection, ()),
    "workflow": (s.WorkflowSection, ()),
    "electronic": (s.ElectronicSection, ("casscf",)),
    "electronic.casscf": (s.CasscfSection, ()),
    "optimize": (s.OptimizeSection, ()),
    "frequencies": (s.FrequenciesSection, ()),
    "sampling": (s.SamplingSection, ()),
    "excitations": (s.ExcitationsSection, ()),
    "selection": (s.SelectionSection, ()),
    "dynamics": (s.DynamicsStageSection, ()),
    "analysis": (s.AnalysisSection, ()),
}
BOUND_NAMES = ("ge", "gt", "le", "lt", "min_length", "pattern")


def describe_type(annotation):
    """('choice', [choices]) or (type name, None); an Optional is its inner type."""
    origin, args = typing.get_origin(annotation), typing.get_args(annotation)
    if origin in (typing.Union, types.UnionType) and type(None) in args:
        annotation = next(a for a in args if a is not type(None))
        origin, args = typing.get_origin(annotation), typing.get_args(annotation)
    if origin is typing.Literal:
        return "choice", list(args)
    simple = {bool: "bool", int: "int", float: "float", str: "str", Path: "path"}
    if annotation in simple:
        return simple[annotation], None
    if origin is list:
        return "list[str]", None
    if origin is tuple:
        return "tuple[float, float]", None
    raise TypeError(f"unexpected annotation {annotation!r}")


def describe_field(field) -> dict:
    kind, choices = describe_type(field.annotation)
    bounds = {}
    for item in field.metadata:
        for name in BOUND_NAMES:
            value = getattr(item, name, None)
            if value is not None:
                bounds[name] = value
    required = field.is_required()
    if required:
        default = None
    elif field.default_factory is not None:
        default = field.default_factory()
    else:
        default = field.default
    if isinstance(default, tuple):
        default = list(default)
    if default is PydanticUndefined:
        default = None
    return {"type": kind, "choices": choices, "default": default, "required": required,
            "bounds": bounds}


def export() -> dict:
    tables = {}
    for table, (model, skipped) in TABLES.items():
        tables[table] = {name: describe_field(field) for name, field in model.model_fields.items()
                         if name not in skipped}
    return {"gqteashmd": gqteashmd.__version__, "tables": tables}


def main(argv):
    if len(argv) != 2:
        print(__doc__)
        return 2
    target = Path(argv[1])
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(export(), indent=1) + "\n", encoding="utf-8", newline="\n")
    print(f"wrote {target}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
```

- [ ] **Step 2: Run it in WSL to write the export**

Run (Git Bash):

```bash
MSYS_NO_PATHCONV=1 wsl -d OracleLinux_9_5 -- bash -lc 'cd /mnt/c/AJCamargo/gqteaWinToga/venv/src && ~/release_check/0.2.0/env/bin/python tools/export_gqteashmd_schema.py tests/data/gqteashmd/schema_0.2.0.json && head -c 600 tests/data/gqteashmd/schema_0.2.0.json'
```

Expected: `wrote tests/data/gqteashmd/schema_0.2.0.json`, and the file starts with `"gqteashmd": "0.2.0"`. If `export()` raises `TypeError: unexpected annotation`, a gqteashmd field has a type the mapping does not know: add it to `describe_type` (and to `EXPORT_TYPE` in the test below) rather than skipping the field.

- [ ] **Step 3: Write the comparison test**

`tests/test_gqteashmdSchema.py`:

```python
"""gqteashmdKeywords.KEYS against gqteashmd 0.2.0's own schema (tools/export_gqteashmd_schema.py)."""
import json
from pathlib import Path

import gqteashmdKeywords as gk

EXPORT = json.loads((Path(__file__).parent / "data" / "gqteashmd" / "schema_0.2.0.json")
                    .read_text(encoding="utf-8"))
EXPORT_TYPE = {gk.INT: "int", gk.FLOAT: "float", gk.STR: "str", gk.PATH: "path",
               gk.GEOMETRY: "path", gk.BOOL: "bool", gk.CHOICE: "choice", gk.STATES: "list[str]",
               gk.STAGES: "list[str]", gk.WINDOW: "tuple[float, float]"}
# gqteashmd requires these keys (no default) or, for functional, defaults to None and requires it
# for tda/tddft; the builder fills the form with its own defaults (spec table 2.1).
OWN_DEFAULTS = {"project.name", "project.directory", "molecule.geometry", "resources.total_cores",
                "resources.total_memory_mb", "electronic.method", "electronic.basis",
                "electronic.functional", "electronic.singlets", "electronic.casscf.ncas",
                "electronic.casscf.nelecas", "dynamics.tmax_fs"}


def exported():
    return {f"{table}.{key}": entry for table, keys in EXPORT["tables"].items()
            for key, entry in keys.items()}


def test_the_export_is_of_the_targeted_release():
    assert EXPORT["gqteashmd"] == gk.GQTEASHMD_VERSION


def test_the_table_has_exactly_gqteashmds_keys():
    assert sorted(gk.BY_NAME) == sorted(exported())


def test_types_and_choices_agree():
    for name, entry in exported().items():
        k = gk.BY_NAME[name]
        assert EXPORT_TYPE[k.kind] == entry["type"], name
        if k.kind == gk.CHOICE:
            assert list(k.choices) == entry["choices"], name


def test_defaults_agree_except_the_builders_own():
    for name, entry in exported().items():
        k = gk.BY_NAME[name]
        if name in OWN_DEFAULTS:
            continue
        default = list(k.default) if isinstance(k.default, tuple) else k.default
        assert default == entry["default"], name


def test_required_keys_agree():
    for name, entry in exported().items():
        k = gk.BY_NAME[name]
        if name == "electronic.functional":
            assert k.optional and not entry["required"]
        else:
            assert k.required == entry["required"], name


def test_bounds_agree():
    for name, entry in exported().items():
        k = gk.BY_NAME[name]
        ours = {}
        if k.low is not None:
            ours["gt" if k.low_open else "ge"] = k.low
        if k.high is not None:
            ours["lt" if k.high_open else "le"] = k.high
        if k.pattern is not None:
            ours["pattern"] = k.pattern
        if k.min_length is not None:
            ours["min_length"] = k.min_length
        assert ours == entry["bounds"], name
```

Note on `molecule.multiplicity`: gqteashmd has `ge=1` only; the builder's `fixed=True` and rule 11 (Task 3) keep it at 1, so its bounds still compare equal.

- [ ] **Step 4: Run the test**

Run: `../Scripts/python.exe -m pytest tests/test_gqteashmdSchema.py -q`
Expected: 6 passed. A failure names a key whose table entry differs from gqteashmd 0.2.0: fix the entry in `gqteashmdKeywords.py` to match the export (the export is the authority), then re-run Task 1's test too.

- [ ] **Step 5: Commit**

```bash
git add tools/export_gqteashmd_schema.py tests/data/gqteashmd/schema_0.2.0.json tests/test_gqteashmdSchema.py
git commit -m "test(gqteashmd): pin the key table against gqteashmd 0.2.0's own schema" -m "Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 3: The job spec, the parsing and the checks

**Files:**
- Create: `gqteashmdInput.py` (first part: everything above the "TOML text" section)
- Create: `tests/gqteashmd_shapes.py` (shared job shapes; not a test file)
- Test: `tests/test_gqteashmdInput.py`

**Interfaces:**
- Consumes: Task 1.
- Produces (used by Tasks 4-8): `Molecule(atoms, source)` with `.formula`; `StageOverride(stage, max_parallel_tasks="", threads_per_task="", memory_mb_per_task="")`; `GqteashmdJobSpec(values: Dict[str, str], states=(), fit_states=(), pause_after=(), window=("", ""), overrides=(), include_dynamics=True, molecule=None)` with `.value(name) -> str`; `SCALARS`; `OVERRIDE_SPECS`; `format_value(k, value) -> str`; `defaults(cores=None) -> GqteashmdJobSpec`; `changed(spec, values=None, **fields) -> GqteashmdJobSpec`; `is_written(k, method, include_dynamics) -> bool`; `parse_values(spec) -> (values, parse_errors, range_errors)`; `parse_window(spec) -> (window | None, errors)`; `parse_overrides(spec) -> (rows, parse_errors, range_errors)`; `int_or_none(text)`; `Checked(errors, warnings)` with `.ok`; `check(spec, *, machine=None) -> Checked`; `directory_problems(text) -> (errors, warnings)`; `machine_resources() -> (cores, memory_mb)`; constants `STATE_LABEL`, `GEOMETRY_FILE_TYPES`, `TRIPLET_NOTE` text is in the window (Task 6).

- [ ] **Step 1: Write the shared shapes**

`tests/gqteashmd_shapes.py`:

```python
"""Job shapes for the gqteashmd Input Builder tests and tools/check_gqteashmd_inputs.py.

SHAPES are valid inputs (the builder's checks pass and gqteashmd 0.2.0 must accept them),
NEGATIVES break one rule each (name, spec, a fragment that both the builder's message and
gqteashmd's must contain), RUNS are small inputs that tools/check_gqteashmd_inputs.py --runs runs
through `gqteashmd run`.
"""
import gqteashmdInput as gi


def _molecule(text: str, source: str) -> gi.Molecule:
    atoms = []
    for line in text.strip().splitlines():
        element, x, y, z = line.split()
        atoms.append((element, float(x), float(y), float(z)))
    return gi.Molecule(tuple(atoms), source)


WATER = _molecule("""
O 0.000000 0.000000 0.117300
H 0.000000 0.757200 -0.469200
H 0.000000 -0.757200 -0.469200
""", "water.xyz")
ETHYLENE = _molecule("""
C 0.000000 0.000000 0.669500
C 0.000000 0.000000 -0.669500
H 0.000000 0.928900 1.232100
H 0.000000 -0.928900 1.232100
H 0.000000 0.928900 -1.232100
H 0.000000 -0.928900 -1.232100
""", "ethylene.xyz")
THIOFORMALDEHYDE = _molecule("""
S 0.000000 0.000000 0.595200
C 0.000000 0.000000 -1.016100
H 0.000000 0.923100 -1.593400
H 0.000000 -0.923100 -1.593400
""", "thioformaldehyde.xyz")
AMMONIA = _molecule("""
N 0.000000 0.000000 0.116200
H 0.000000 0.937700 -0.271100
H 0.812100 -0.468900 -0.271100
H -0.812100 -0.468900 -0.271100
""", "ammonia.xyz")

WATER_CIS = {"electronic.method": "tda", "electronic.functional": "hf", "electronic.basis": "sto-3g",
             "electronic.singlets": "3"}
ETHYLENE_CASSCF = {"electronic.method": "casscf", "electronic.basis": "6-31g*",
                   "electronic.singlets": "2", "electronic.casscf.ncas": "2",
                   "electronic.casscf.nelecas": "2"}


def shape(name: str, values: dict, molecule: gi.Molecule = WATER, **fields) -> gi.GqteashmdJobSpec:
    base = gi.defaults(cores=8)
    merged = {**base.values, "project.name": name, "project.directory": f"~/gqteashmd-check/{name}",
              "resources.total_memory_mb": "8000", **values}
    return gi.GqteashmdJobSpec(values=merged, molecule=molecule, **fields)


SHAPES = {
    "water_cis_no_dynamics": shape("water_cis_no_dynamics", {
        **WATER_CIS, "sampling.n_samples": "20", "selection.n_trajectories": "5",
        "selection.allow_fewer": "true"}, include_dynamics=False),
    "ethylene_casscf_dynamics": shape("ethylene_casscf_dynamics", {
        **ETHYLENE_CASSCF, "electronic.singlets": "3", "dynamics.coupling": "nacdr",
        "sampling.n_samples": "500"}, molecule=ETHYLENE, states=("S1",)),
    "h2cs_soc_dynamics": shape("h2cs_soc_dynamics", {
        "electronic.method": "casscf", "electronic.basis": "6-31g", "electronic.singlets": "2",
        "electronic.triplets": "2", "electronic.casscf.ncas": "3", "electronic.casscf.nelecas": "4",
        "dynamics.gradient_transformation": "none", "sampling.n_samples": "500"},
        molecule=THIOFORMALDEHYDE),
    "water_fixed_selection": shape("water_fixed_selection", {**WATER_CIS, "selection.mode": "fixed"},
                                   states=("S1",)),
    "stage_overrides": shape("stage_overrides", {
        **WATER_CIS, "resources.max_parallel_tasks": "2", "resources.threads_per_task": "2"},
        overrides=(gi.StageOverride("excitations", "4", "1", "1000"),
                   gi.StageOverride("dynamics", "", "2", ""))),
    "pause_after": shape("pause_after", WATER_CIS, pause_after=("selection", "dynamics")),
    "energy_window": shape("energy_window", WATER_CIS, window=("4.5", "9.0")),
    "non_default_choices": shape("non_default_choices", {
        "electronic.method": "tddft", "electronic.functional": "pbe0", "electronic.grid_level": "5",
        "electronic.soc_operator": "effective_charge", "optimize.enabled": "false",
        "optimize.convergence": "GAU_TIGHT", "frequencies.method": "finite_difference",
        "excitations.include_reference": "false", "selection.weighting": "f",
        "selection.allow_fewer": "true", "dynamics.hopping": "none", "dynamics.decoherence": "none",
        "dynamics.hop_energy": "previous", "dynamics.frustrated": "reflect",
        "dynamics.edc_convention": "granucci_persico", "dynamics.substep_interpolation": "endpoint",
        "dynamics.gradient_transformation": "none", "analysis.estimator": "complete",
        "analysis.fit_population": "quantum", "analysis.exclude_energy_jumps": "true"}),
    "analysis_disabled": shape("analysis_disabled", {**WATER_CIS, "analysis.enabled": "false"}),
    "custom_names": shape("custom_names", {"electronic.basis": "cc-pvtz",
                                           "electronic.functional": "m06-2x",
                                           "electronic.grid_level": "5"}),
}

RUNS = {
    "run_water_selection": shape("run_water_selection", {
        **WATER_CIS, "sampling.n_samples": "20", "selection.n_trajectories": "5",
        "selection.allow_fewer": "true", "resources.total_cores": "4"}, include_dynamics=False),
    "run_water_dynamics": shape("run_water_dynamics", {
        **WATER_CIS, "sampling.n_samples": "10", "selection.mode": "fixed",
        "selection.n_trajectories": "2", "selection.allow_fewer": "true",
        "dynamics.tmax_fs": "2.0", "resources.total_cores": "4",
        "resources.max_parallel_tasks": "2"}, states=("S1",)),
}

_NEG = shape("neg", WATER_CIS)
_NEG_CASSCF = shape("neg_casscf", ETHYLENE_CASSCF, molecule=ETHYLENE)
NEGATIVES = (
    ("cores", gi.changed(_NEG, {"resources.total_cores": "2", "resources.max_parallel_tasks": "2",
                                "resources.threads_per_task": "2"}), "exceeds total_cores"),
    ("functional_missing", gi.changed(_NEG, {"electronic.functional": ""}),
     "functional is required"),
    ("nelecas_odd", gi.changed(_NEG_CASSCF, {"electronic.casscf.nelecas": "3"}), "must be even"),
    ("too_many_singlets", gi.changed(_NEG_CASSCF, {"electronic.singlets": "4"}),
     "singlet states of CAS(2,2)"),
    ("one_singlet", gi.changed(_NEG, {"electronic.singlets": "1"}), "singlets must be >= 2"),
    ("state_missing", gi.changed(_NEG, states=("S5",)), "does not exist"),
    ("fixed_two_states", gi.changed(_NEG, {"selection.mode": "fixed"}, states=("S1", "S2")),
     "exactly one state"),
    ("tmax_multiple", gi.changed(_NEG, {"dynamics.tmax_fs": "1.2"}), "integer multiple"),
    ("fssh_overlap", gi.changed(_NEG, {"dynamics.hopping": "fssh"}), "needs coupling = 'nacdr'"),
    ("nacdr_tda", gi.changed(_NEG, {"dynamics.coupling": "nacdr"}), "needs analytic NACs"),
    ("triplets_ngt", gi.changed(_NEG_CASSCF, {"electronic.triplets": "1"}),
     "gradient_transformation = 'ngt' is not available"),
    ("effective_charge_nitrogen", gi.changed(shape("neg_nh3", WATER_CIS, molecule=AMMONIA), {
        "electronic.triplets": "1", "dynamics.gradient_transformation": "none",
        "electronic.soc_operator": "effective_charge"}), "effective nuclear charge"),
    ("quantum_censored", gi.changed(_NEG, {"analysis.fit_population": "quantum"}),
     "needs estimator"),
    ("analytic_casscf", gi.changed(_NEG_CASSCF, {"frequencies.method": "analytic"}),
     "no analytic SA-CASSCF Hessian"),
    ("overlap_norm_kept", gi.changed(_NEG, {"electronic.overlap_norm_kept": "0.9"}),
     "overlap_norm_kept"),
    ("max_step_halvings", gi.changed(_NEG, {"dynamics.max_step_halvings": "7"}),
     "max_step_halvings"),
    ("n_bootstrap", gi.changed(_NEG, {"analysis.n_bootstrap": "50"}), "n_bootstrap"),
    ("window_order", gi.changed(_NEG, window=("6.0", "4.0")), "energy_window_eV"),
    ("name_pattern", gi.changed(_NEG, {"project.name": "my molecule"}), "project.name"),
)
```

- [ ] **Step 2: Write the failing tests**

`tests/test_gqteashmdInput.py` (this task's part; Tasks 4 and 5 append to it):

```python
"""gqteashmdInput: the spec, the checks, the TOML text, reopening, the files and the WSL helpers."""
import subprocess
import sys
from pathlib import Path

import pytest

import gqteashmdInput as gi
import gqteashmdKeywords as gk
from gqteashmd_shapes import (AMMONIA, ETHYLENE, ETHYLENE_CASSCF, NEGATIVES, SHAPES, WATER,
                              WATER_CIS, shape)

SRC = Path(__file__).resolve().parents[1]
NO_MACHINE = (None, None)


def errors(spec):
    return gi.check(spec, machine=NO_MACHINE).errors


def warnings(spec):
    return gi.check(spec, machine=NO_MACHINE).warnings


def one_error(spec, fragment):
    found = [e for e in errors(spec) if fragment in e]
    assert found, f"no error with {fragment!r} in {errors(spec)}"
    return found[0]


class TestSpec:
    def test_defaults_hold_every_scalar_key_as_text(self):
        spec = gi.defaults(cores=6)
        assert set(spec.values) == {k.name for k in gi.SCALARS}
        assert spec.value("resources.total_cores") == "6"
        assert spec.value("dynamics.dt_fs") == "0.5"
        assert spec.value("electronic.scf_conv_tol") == "1e-10"
        assert spec.value("optimize.enabled") == "true"
        assert spec.value("dynamics.stop_after_s0_fs") == ""
        assert spec.include_dynamics and spec.molecule is None

    def test_scalars_leave_out_lists_geometry_and_overrides(self):
        kinds = {k.kind for k in gi.SCALARS}
        assert not kinds & {gk.STATES, gk.STAGES, gk.WINDOW, gk.GEOMETRY}
        assert all(k.table != "resources.stages" for k in gi.SCALARS)

    def test_changed_replaces_values_and_fields(self):
        spec = gi.changed(gi.defaults(cores=8), {"dynamics.dt_fs": "0.25"}, states=("S1",))
        assert spec.value("dynamics.dt_fs") == "0.25" and spec.states == ("S1",)
        assert gi.defaults(cores=8).value("dynamics.dt_fs") == "0.5"

    def test_formula(self):
        assert WATER.formula == "OH2" and ETHYLENE.formula == "C2H4"


class TestShapes:
    @pytest.mark.parametrize("name", sorted(SHAPES))
    def test_every_shape_passes_the_checks(self, name):
        assert errors(SHAPES[name]) == []

    @pytest.mark.parametrize("name, spec, fragment", NEGATIVES, ids=[n[0] for n in NEGATIVES])
    def test_every_negative_is_refused_by_the_builder(self, name, spec, fragment):
        one_error(spec, fragment)


class TestSingleValues:
    def test_a_required_blank(self):
        spec = gi.changed(shape("w", WATER_CIS), {"resources.total_cores": ""})
        assert "resources.total_cores is required" in errors(spec)

    def test_a_blank_key_with_a_default_names_it(self):
        spec = gi.changed(shape("w", WATER_CIS), {"dynamics.dt_fs": ""})
        assert "dynamics.dt_fs is required (default 0.5)" in errors(spec)

    def test_an_optional_blank_is_unset(self):
        spec = gi.changed(shape("w", WATER_CIS), {"dynamics.stop_after_s0_fs": ""})
        values, parse_errors, _ = gi.parse_values(spec)
        assert values["dynamics.stop_after_s0_fs"] is None and not parse_errors

    @pytest.mark.parametrize("name, text, message", [
        ("sampling.n_samples", "2.5", "sampling.n_samples must be an integer (got '2.5')"),
        ("dynamics.dt_fs", "fast", "dynamics.dt_fs must be a number (got 'fast')"),
        ("dynamics.dt_fs", "inf", "dynamics.dt_fs must be a finite number (got 'inf')"),
        ("optimize.enabled", "yes", "optimize.enabled must be true or false (got 'yes')"),
        ("dynamics.hopping", "tully",
         "dynamics.hopping must be one of sharc, fssh, none (got 'tully')"),
    ])
    def test_types(self, name, text, message):
        assert message in errors(gi.changed(shape("w", WATER_CIS), {name: text}))

    def test_an_integer_written_as_a_float_is_accepted(self):
        values, _, _ = gi.parse_values(gi.changed(shape("w", WATER_CIS),
                                                  {"sampling.n_samples": "20.0"}))
        assert values["sampling.n_samples"] == 20

    @pytest.mark.parametrize("name, text, message", [
        ("electronic.overlap_norm_kept", "0.9",
         "electronic.overlap_norm_kept = 0.9 must be > 0.9 and <= 1"),
        ("dynamics.overlap_threshold", "1", "dynamics.overlap_threshold = 1 must be > 0 and < 1"),
        ("resources.memory_mb_per_task", "50", "resources.memory_mb_per_task = 50 must be >= 100"),
        ("electronic.grid_level", "10", "electronic.grid_level = 10 must be >= 0 and <= 9"),
    ])
    def test_ranges(self, name, text, message):
        assert message in errors(gi.changed(shape("w", WATER_CIS), {name: text}))

    def test_the_project_name_pattern(self):
        one_error(gi.changed(shape("w", WATER_CIS), {"project.name": "a b"}),
                  "project.name = 'a b' may contain only letters, digits and _ . -")

    def test_keys_that_are_not_written_are_not_checked(self):
        spec = gi.changed(shape("w", WATER_CIS), {"electronic.casscf.ncas": "x",
                                                  "dynamics.dt_fs": "x"}, include_dynamics=False)
        assert errors(spec) == []

    @pytest.mark.parametrize("window, message", [
        (("4", ""), "needs both the low and the high value"),
        (("a", "b"), "must be two numbers"),
        (("-1", "4"), "needs finite values with 0 <= lo < hi"),
    ])
    def test_the_energy_window(self, window, message):
        one_error(gi.changed(shape("w", WATER_CIS), window=window), message)

    def test_state_labels(self):
        one_error(gi.changed(shape("w", WATER_CIS), states=("T1",)), "is not an excited singlet label")
        one_error(gi.changed(shape("w", WATER_CIS), states=("S1", "S1")), "duplicate state S1")

    def test_overrides(self):
        spec = gi.changed(shape("w", WATER_CIS), overrides=(
            gi.StageOverride("nonsense", "1"), gi.StageOverride("dynamics", "x"),
            gi.StageOverride("sampling", "1"), gi.StageOverride("sampling", "1"),
            gi.StageOverride("optimize")))
        problems = errors(spec)
        assert any("'nonsense' is not a stage" in p for p in problems)
        assert any("resources.stages.dynamics.max_parallel_tasks must be an integer" in p
                   for p in problems)
        assert any("[resources.stages.sampling] appears twice" in p for p in problems)
        assert not any("resources.stages.optimize" in p for p in problems)   # an empty row is ignored


class TestCrossFieldRules:
    def test_resources_with_the_factors(self):
        message = one_error(NEGATIVES[0][1], "exceeds total_cores")
        assert message == ("[resources]: max_parallel_tasks × threads_per_task = 2 × 2 = 4 exceeds "
                           "total_cores = 2")

    def test_an_override_merges_with_the_global_values(self):
        spec = gi.changed(shape("w", WATER_CIS), {"resources.total_memory_mb": "4000"},
                          overrides=(gi.StageOverride("excitations", "3"),))
        one_error(spec, "[resources.stages.excitations]: max_parallel_tasks × memory_mb_per_task "
                        "= 3 × 2000 = 6000 MB exceeds total_memory_mb = 4000")

    def test_casscf_state_counts(self):
        spec = gi.changed(shape("e", ETHYLENE_CASSCF, molecule=ETHYLENE), {"electronic.triplets": "2"},
                          include_dynamics=False)
        one_error(spec, "electronic.triplets = 2 exceeds the 1 triplet states of CAS(2,2)")

    def test_nelecas_at_most_twice_ncas(self):
        spec = gi.changed(shape("e", ETHYLENE_CASSCF, molecule=ETHYLENE),
                          {"electronic.casscf.nelecas": "6"})
        one_error(spec, "electronic.casscf.nelecas = 6 must be at most 2 × ncas = 4")

    def test_dt_smaller_than_tmax(self):
        one_error(gi.changed(shape("w", WATER_CIS), {"dynamics.tmax_fs": "0.5"}),
                  "dynamics.dt_fs = 0.5 must be smaller than tmax_fs")

    def test_parallel_nac_needs_nacdr(self):
        one_error(gi.changed(shape("w", WATER_CIS), {"dynamics.ekin_correction": "parallel_nac"}),
                  "dynamics.ekin_correction = 'parallel_nac' needs coupling = 'nacdr'")

    def test_the_four_spin_orbit_rules(self):
        spec = gi.changed(shape("e", ETHYLENE_CASSCF, molecule=ETHYLENE), {
            "electronic.triplets": "1", "dynamics.coupling": "nacdr", "dynamics.hopping": "fssh",
            "dynamics.ekin_correction": "parallel_nac"})
        problems = errors(spec)
        for fragment in ("dynamics.coupling = 'nacdr' is not available with [electronic] triplets = 1",
                         "dynamics.gradient_transformation = 'ngt' is not available",
                         "dynamics.hopping = 'fssh' does not work with spin-orbit coupling",
                         "dynamics.ekin_correction = 'parallel_nac' does not work with spin-orbit"):
            assert any(fragment in p for p in problems), fragment

    def test_triplets_without_dynamics_are_fine(self):
        spec = gi.changed(shape("e", ETHYLENE_CASSCF, molecule=ETHYLENE),
                          {"electronic.triplets": "1"}, include_dynamics=False)
        assert errors(spec) == []

    def test_effective_charges_need_known_elements(self):
        message = one_error(NEGATIVES[11][1], "effective nuclear charge")
        assert "for N (available: H, C, O, S)" in message

    def test_multiplicity_must_be_one(self):
        one_error(gi.changed(shape("w", WATER_CIS), {"molecule.multiplicity": "3"}),
                  "closed-shell singlet molecules only")


class TestGeometryAndDirectory:
    def test_a_geometry_is_needed(self):
        one_error(gi.changed(shape("w", WATER_CIS), molecule=None), "Load a geometry")

    def test_the_electron_rule(self):
        one_error(gi.changed(shape("w", WATER_CIS), {"molecule.charge": "1"}),
                  "inconsistent with 9 electrons")

    def test_unknown_elements(self):
        bad = gi.Molecule((("Xx", 0.0, 0.0, 0.0),), "x.xyz")
        one_error(gi.changed(shape("w", WATER_CIS), molecule=bad), "unknown element(s): Xx")

    @pytest.mark.parametrize("text, fragment", [
        (r"C:\runs\water", "is a Windows path"),
        ("/mnt/c/runs/water", "is on a Windows drive"),
        ("/home/me/OneDrive - UEG/runs", "is under OneDrive"),
    ])
    def test_directories_gqteashmd_refuses(self, text, fragment):
        one_error(gi.changed(shape("w", WATER_CIS), {"project.directory": text}), fragment)

    def test_linux_directories_pass_and_a_relative_one_warns(self):
        for text in ("~/gqteashmd-runs/water", "/home/me/runs", "/mnt/data/runs"):
            assert gi.directory_problems(text) == ([], [])
        errs, warns = gi.directory_problems("run")
        assert errs == [] and "is relative" in warns[0]


class TestWarnings:
    def test_dft_grid_with_dynamics(self):
        spec = gi.changed(shape("w", WATER_CIS), {"electronic.functional": "b3lyp"})
        assert any("grid_level = 3 with the DFT functional b3lyp" in w for w in warnings(spec))
        assert not any("grid_level" in w for w in warnings(shape("w", WATER_CIS)))

    def test_too_few_samples_for_the_trajectories(self):
        spec = gi.changed(shape("w", WATER_CIS), {"sampling.n_samples": "20"})
        assert any("the selection will probably stop" in w for w in warnings(spec))

    def test_small_ensembles_and_triplets(self):
        spec = gi.changed(shape("w", WATER_CIS), {"selection.n_trajectories": "20",
                                                  "electronic.triplets": "1",
                                                  "dynamics.gradient_transformation": "none"})
        text = " | ".join(warnings(spec))
        assert "fewer than 50 trajectories" in text and "not yet for reported results" in text

    def test_more_than_this_pc(self):
        checked = gi.check(gi.changed(shape("w", WATER_CIS), {"resources.total_cores": "64"}),
                           machine=(8, 16000))
        assert any("more than this PC's 8 cores" in w for w in checked.warnings)


def test_the_logic_imports_no_toga():
    code = "import sys, gqteashmdInput; print('toga' in sys.modules)"
    done = subprocess.run([sys.executable, "-c", code], cwd=SRC, capture_output=True, text=True)
    assert done.stdout.strip() == "False", done.stderr
```

- [ ] **Step 3: Run the tests to verify they fail**

Run: `../Scripts/python.exe -m pytest tests/test_gqteashmdInput.py -q`
Expected: collection error, `ModuleNotFoundError: No module named 'gqteashmdInput'`.

- [ ] **Step 4: Write the first part of `gqteashmdInput.py`**

```python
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
    if any(part.lower().startswith("onedrive") for part in t.split("/")):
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
```

- [ ] **Step 5: Run the tests to verify they pass**

Run: `../Scripts/python.exe -m pytest tests/test_gqteashmdInput.py -q`
Expected: all pass (about 60). If a shape fails `test_every_shape_passes_the_checks`, print `errors(SHAPES[name])`: a shape must stay valid (fix the shape only if it breaks a gqteashmd rule; never loosen a rule to make a shape pass).

- [ ] **Step 6: Commit**

```bash
git add gqteashmdInput.py tests/gqteashmd_shapes.py tests/test_gqteashmdInput.py
git commit -m "feat(gqteashmd): the job spec and gqteashmd's rules as checks" -m "Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 4: The TOML text, reopening and the files

**Files:**
- Modify: `gqteashmdInput.py` (append the sections below)
- Test: `tests/test_gqteashmdInput.py` (append)

**Interfaces:**
- Consumes: Task 3.
- Produces: `HEADER_LINES`; `toml_string(text)`; `toml_value(k, value)`; `toml_text(spec, stem) -> str` (ValueError only when a value cannot be parsed); `Reopened(spec, problems, geometry)`; `read_toml_text(text, name="the input") -> Reopened`; `comparable(spec) -> dict`; `xyz_text(molecule, comment) -> str`; `output_paths(folder, stem) -> (toml_path, xyz_path)`; `write_files(spec, folder, stem) -> (toml_path, xyz_path, text)`; `load_molecule(path) -> (Molecule, charge, multiplicity, notes)`; `read_toml_file(path) -> Reopened` (with `spec.molecule` loaded).

- [ ] **Step 1: Append the failing tests**

Append to `tests/test_gqteashmdInput.py`:

```python
import tomllib

GJF = """%Chk=cation.chk
# HF/STO-3G

cation

1 2
O 0.000000 0.000000 0.117300
H 0.000000 0.757200 -0.469200
H 0.000000 -0.757200 -0.469200

"""


class TestTomlText:
    @pytest.mark.parametrize("name", sorted(SHAPES))
    def test_every_shape_writes_valid_toml_with_every_written_key(self, name):
        spec = SHAPES[name]
        data = tomllib.loads(gi.toml_text(spec, name))
        values, _, _ = gi.parse_values(spec)
        method = values["electronic.method"]
        for k in gi.SCALARS:
            if not gi.is_written(k, method, spec.include_dynamics) or values.get(k.name) is None:
                continue
            table = data
            for part in k.table.split("."):
                table = table[part]
            assert table[k.key] == values[k.name], k.name
        assert data["molecule"]["geometry"] == f"{name}.xyz"
        assert data["schema_version"] == 1
        assert ("dynamics" in data) == spec.include_dynamics

    def test_left_out_parts(self):
        spec = SHAPES["water_cis_no_dynamics"]
        data = tomllib.loads(gi.toml_text(spec, "w"))
        assert "casscf" not in data["electronic"] and "states" not in data["selection"]
        assert "energy_window_eV" not in data["selection"] and "stages" not in data["resources"]
        casscf = tomllib.loads(gi.toml_text(SHAPES["ethylene_casscf_dynamics"], "e"))
        assert "functional" not in casscf["electronic"] and casscf["electronic"]["casscf"]["ncas"] == 2
        assert "stop_after_s0_fs" not in casscf["dynamics"]

    def test_lists_window_and_overrides(self):
        data = tomllib.loads(gi.toml_text(SHAPES["stage_overrides"], "s"))
        assert data["resources"]["stages"] == {
            "excitations": {"max_parallel_tasks": 4, "threads_per_task": 1, "memory_mb_per_task": 1000},
            "dynamics": {"threads_per_task": 2}}
        assert tomllib.loads(gi.toml_text(SHAPES["energy_window"], "w"))["selection"][
            "energy_window_eV"] == [4.5, 9.0]
        assert tomllib.loads(gi.toml_text(SHAPES["pause_after"], "p"))["workflow"][
            "pause_after"] == ["selection", "dynamics"]

    def test_the_header_and_comments(self):
        text = gi.toml_text(SHAPES["pause_after"], "p")
        assert text.startswith("# gqteashmd 0.2.0 input written by the gqteaWinToga gqteashmd "
                               "Input Builder.")
        assert "dt_fs = 0.5" in text and "# time step" in text and text.endswith("\n")

    def test_strings_are_escaped(self):
        spec = gi.changed(SHAPES["pause_after"], {"electronic.basis": 'a"b\\c'})
        assert tomllib.loads(gi.toml_text(spec, "p"))["electronic"]["basis"] == 'a"b\\c'

    def test_an_unparsable_value_refuses(self):
        with pytest.raises(ValueError, match="dynamics.dt_fs must be a number"):
            gi.toml_text(gi.changed(SHAPES["pause_after"], {"dynamics.dt_fs": "x"}), "p")

    def test_negatives_are_still_written(self):
        """Range and rule errors do not stop toml_text (tools/check_gqteashmd_inputs.py needs it)."""
        for name, spec, _ in NEGATIVES:
            tomllib.loads(gi.toml_text(spec, name))


class TestReopening:
    @pytest.mark.parametrize("name", sorted(SHAPES))
    def test_every_shape_reads_back_to_the_same_form(self, name):
        spec = SHAPES[name]
        back = gi.read_toml_text(gi.toml_text(spec, name))
        assert back.problems == [] and back.geometry == f"{name}.xyz"
        assert gi.comparable(back.spec) == gi.comparable(spec)

    def test_typed_text_is_normalised(self):
        spec = gi.changed(SHAPES["pause_after"], {"dynamics.tmax_fs": "100"})
        back = gi.read_toml_text(gi.toml_text(spec, "p"))
        assert back.spec.value("dynamics.tmax_fs") == "100.0"
        assert gi.comparable(back.spec) == gi.comparable(spec)

    def test_unknown_and_invalid_entries_are_listed(self):
        text = ("schema_version = 1\n[project]\nname = 'w'\nflavour = 'x'\n[colour]\na = 1\n"
                "[dynamics]\ntmax_fs = 10\nhopping = 'tully'\ndt_fs = true\neselect_Eh = 0.1\n")
        back = gi.read_toml_text(text)
        problems = " | ".join(back.problems)
        assert "[project] flavour is not a gqteashmd 0.2.0 key" in problems
        assert "'colour' is not a gqteashmd 0.2.0 table" in problems
        assert "[dynamics] hopping = 'tully'" in problems and "(one of sharc, fssh, none)" in problems
        assert "[dynamics] dt_fs = True is not a valid float" in problems
        assert "[dynamics] eselect_Eh is not a gqteashmd 0.2.0 key" in problems
        assert back.spec.value("dynamics.hopping") == "sharc"          # the default is kept
        assert back.spec.value("dynamics.tmax_fs") == "10.0" and back.spec.include_dynamics

    def test_missing_required_keys_read_blank(self):
        back = gi.read_toml_text("[project]\nname = 'w'\n")
        assert back.spec.value("resources.total_cores") == ""
        assert back.spec.value("electronic.functional") == ""
        assert not back.spec.include_dynamics

    def test_gqteashmds_own_init_template_reads_without_problems(self):
        template = (SRC / "tests" / "data" / "gqteashmd" / "init_template.toml").read_text(
            encoding="utf-8")
        back = gi.read_toml_text(template)
        assert back.problems == []
        assert back.geometry == "molecule.xyz"

    def test_not_toml(self):
        with pytest.raises(ValueError, match="is not a valid TOML file"):
            gi.read_toml_text("[project\n", "x.toml")


class TestFiles:
    def test_write_files_writes_both_with_lf_and_reads_back(self, tmp_path):
        toml_path, xyz_path, text = gi.write_files(SHAPES["pause_after"], tmp_path, "water")
        assert toml_path == tmp_path / "water.toml" and xyz_path == tmp_path / "water.xyz"
        assert b"\r\n" not in toml_path.read_bytes() and b"\r\n" not in xyz_path.read_bytes()
        assert toml_path.read_text(encoding="utf-8") == text
        lines = xyz_path.read_text(encoding="utf-8").splitlines()
        assert lines[0] == "3" and lines[2].split()[0] == "O"
        assert float(lines[2].split()[3]) == pytest.approx(0.1173)

    def test_bad_names_and_folders(self, tmp_path):
        with pytest.raises(ValueError, match="may contain only"):
            gi.output_paths(tmp_path, "a b")
        with pytest.raises(ValueError, match="does not exist"):
            gi.output_paths(tmp_path / "missing", "w")

    def test_read_toml_file_loads_the_geometry_beside_it(self, tmp_path):
        gi.write_files(SHAPES["ethylene_casscf_dynamics"], tmp_path, "eth")
        back = gi.read_toml_file(tmp_path / "eth.toml")
        assert back.problems == [] and back.spec.molecule.formula == "C2H4"
        assert gi.comparable(back.spec) == gi.comparable(SHAPES["ethylene_casscf_dynamics"])

    def test_a_missing_geometry_is_a_problem(self, tmp_path):
        gi.write_files(SHAPES["pause_after"], tmp_path, "w")
        (tmp_path / "w.xyz").unlink()
        back = gi.read_toml_file(tmp_path / "w.toml")
        assert "the geometry file w.xyz named in w.toml was not found" in back.problems[0]

    def test_load_molecule_from_xyz_and_gjf(self, tmp_path):
        xyz = tmp_path / "water.xyz"
        xyz.write_text("3\nwater\nO 0 0 0.1173\nH 0 0.7572 -0.4692\nH 0 -0.7572 -0.4692\n")
        molecule, charge, multiplicity, _ = gi.load_molecule(xyz)
        assert molecule.formula == "OH2" and charge is None and multiplicity is None
        gjf = tmp_path / "cation.gjf"
        gjf.write_text(GJF)
        molecule, charge, multiplicity, _ = gi.load_molecule(gjf)
        assert molecule.source == "cation.gjf" and (charge, multiplicity) == (1, 2)

    def test_load_molecule_from_a_gaussian_output(self):
        log = SRC / "tests" / "data" / "gaussian_output" / "h2o_opt.log"
        molecule, charge, multiplicity, _ = gi.load_molecule(log)
        assert molecule.formula.count("H") and len(molecule.atoms) == 3 and charge == 0
```

Also create the fixture `tests/data/gqteashmd/init_template.toml` with gqteashmd 0.2.0's `init` output (Step 2).

- [ ] **Step 2: Write the init-template fixture**

Run (Git Bash; writes gqteashmd 0.2.0's own template):

```bash
MSYS_NO_PATHCONV=1 wsl -d OracleLinux_9_5 -- bash -lc 'source ~/miniforge3/etc/profile.d/conda.sh && conda activate ~/release_check/0.2.0/env && cd /tmp && rm -f init_template.toml && gqteashmd init init_template.toml && cp init_template.toml /mnt/c/AJCamargo/gqteaWinToga/venv/src/tests/data/gqteashmd/init_template.toml'
```

Expected: the file exists and starts with `# gqteashmd input file.`

- [ ] **Step 3: Run the tests to verify they fail**

Run: `../Scripts/python.exe -m pytest tests/test_gqteashmdInput.py -q`
Expected: the new classes fail with `AttributeError: module 'gqteashmdInput' has no attribute 'toml_text'` (and the others).

- [ ] **Step 4: Append the TOML, reading and file sections to `gqteashmdInput.py`**

```python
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
    if not is_written(k, method, spec.include_dynamics) or values.get(k.name) is None:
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
    return "\n".join(out).rstrip("\n") + "\n"


# ----------------------------------------------------------------------
# Reopening (spec section 4)
# ----------------------------------------------------------------------
KNOWN_TABLES = ("project", "molecule", "resources", "execution", "workflow", "electronic",
                "optimize", "frequencies", "sampling", "excitations", "selection", "dynamics",
                "analysis")
_LIST_FIELDS = {"selection.states": "states", "analysis.fit_states": "fit_states",
                "workflow.pause_after": "pause_after"}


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
                    cleaned = [s.strip().upper() if k.kind == gk.STATES else s.strip() for s in value]
                    lists[_LIST_FIELDS[k.name]] = tuple(cleaned)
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

    if data.get("schema_version", 1) != 1:
        problems.append(f"schema_version = {data['schema_version']!r}: gqteashmd {version} reads "
                        "version 1 only")
    for table_name, table in data.items():
        if table_name == "schema_version":
            continue
        if table_name not in KNOWN_TABLES or not isinstance(table, dict):
            problems.append(f"'{table_name}' is not a gqteashmd {version} table")
            continue
        read_table(table_name, table)
    spec = GqteashmdJobSpec(values=values, states=lists["states"], fit_states=lists["fit_states"],
                            pause_after=lists["pause_after"], window=window,
                            overrides=tuple(overrides), include_dynamics="dynamics" in data)
    return Reopened(spec, problems, geometry)


def comparable(spec: GqteashmdJobSpec) -> Dict[str, Any]:
    """What the file holds of a spec, typed: equal for a spec and its written-and-read copy."""
    values, _, _ = parse_values(spec)
    method = values.get("electronic.method")
    out: Dict[str, Any] = {k.name: values.get(k.name) for k in SCALARS
                           if is_written(k, method, spec.include_dynamics)}
    out["selection.states"] = tuple(spec.states)
    out["analysis.fit_states"] = tuple(spec.fit_states)
    out["workflow.pause_after"] = tuple(spec.pause_after)
    out["selection.energy_window_eV"] = parse_window(spec)[0]
    out["resources.stages"] = tuple(
        (stage, tuple(sorted((key, v) for key, v in parsed.items() if v is not None)))
        for stage, parsed in parse_overrides(spec)[0])
    out["include_dynamics"] = spec.include_dynamics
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


def write_files(spec: GqteashmdJobSpec, folder, stem: str) -> Tuple[Path, Path, str]:
    """Write <stem>.xyz and <stem>.toml (UTF-8, LF), then read the .toml back (spec 3.6)."""
    if spec.molecule is None:
        raise ValueError("Load a geometry first: the .xyz file is written from it")
    toml_path, xyz_path = output_paths(folder, stem)
    text = toml_text(spec, toml_path.stem)
    xyz = xyz_text(spec.molecule, f"{toml_path.stem}: written by the gqteaWinToga gqteashmd "
                                  "Input Builder")
    try:
        xyz_path.write_text(xyz, encoding="utf-8", newline="\n")
        toml_path.write_text(text, encoding="utf-8", newline="\n")
    except OSError as exc:
        raise ValueError(f"Cannot write {toml_path.name}: {exc}") from exc
    back = read_toml_text(toml_path.read_text(encoding="utf-8"), toml_path.name)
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
```

- [ ] **Step 5: Run the tests to verify they pass**

Run: `../Scripts/python.exe -m pytest tests/test_gqteashmdInput.py -q`
Expected: all pass. If `test_gqteashmds_own_init_template_reads_without_problems` fails, its problems name the template keys the reader does not know: the key table (Task 1/2) or the reader is wrong; the template is gqteashmd's own text and is not edited.

- [ ] **Step 6: Commit**

```bash
git add gqteashmdInput.py tests/test_gqteashmdInput.py tests/data/gqteashmd/init_template.toml
git commit -m "feat(gqteashmd): write, read back and reopen gqteashmd inputs" -m "Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 5: The gqteashmd check through WSL

**Files:**
- Modify: `gqteashmdInput.py` (append)
- Test: `tests/test_gqteashmdInput.py` (append)

**Interfaces:**
- Produces: `DEFAULT_COMMAND`, `DEFAULT_DISTRIBUTION`, `VALIDATE_TIMEOUT_S`; `linux_path(path) -> str`; `next_steps(toml_path) -> str`; `wsl_executable() -> Optional[str]`; `parse_distributions(raw: bytes) -> List[str]`; `list_distributions(run=subprocess.run) -> List[str]`; `validate_command(exe, distro, command, toml_path) -> List[str]`; `ValidateResult(ok, exit_code, text)`; `run_validate(distro, command, toml_path, run=subprocess.run, exe=None) -> ValidateResult`.

- [ ] **Step 1: Append the failing tests**

```python
from types import SimpleNamespace


class TestWsl:
    @pytest.mark.parametrize("path, expected", [
        (r"C:\runs\water\water.toml", "/mnt/c/runs/water/water.toml"),
        (r"\\wsl.localhost\OracleLinux_9_5\home\me\w.toml", "/home/me/w.toml"),
        (r"\\wsl$\Ubuntu\tmp\w.toml", "/tmp/w.toml"),
    ])
    def test_linux_path(self, path, expected):
        assert gi.linux_path(path) == expected

    def test_a_network_share_is_refused(self):
        with pytest.raises(ValueError, match="WSL cannot reach it"):
            gi.linux_path(r"\\server\share\w.toml")

    def test_distributions_from_utf16(self):
        raw = "OracleLinux_9_5\r\nUbuntu\r\n".encode("utf-16-le")
        assert gi.parse_distributions(raw) == ["OracleLinux_9_5", "Ubuntu"]
        assert gi.parse_distributions(b"Debian\n") == ["Debian"]

    def test_the_command_line(self):
        args = gi.validate_command("wsl.exe", "OracleLinux_9_5", gi.DEFAULT_COMMAND,
                                   r"C:\runs\my water\w.toml")
        assert args[:5] == ["wsl.exe", "-d", "OracleLinux_9_5", "--", "bash"]
        assert args[5:] == ["-lc", "conda activate gqteashmd-0.2.0 && gqteashmd validate "
                                   "'/mnt/c/runs/my water/w.toml'"]
        assert gi.validate_command("wsl.exe", "", "gqteashmd", r"C:\w.toml")[1] == "--"

    def fake_run(self, code, stdout=b"", stderr=b""):
        calls = []

        def run(args, **kwargs):
            calls.append((args, kwargs))
            return SimpleNamespace(returncode=code, stdout=stdout, stderr=stderr)
        return run, calls

    def test_valid(self):
        run, calls = self.fake_run(0, b"Input file /mnt/c/w.toml is valid.\n  project directory: x\n")
        result = gi.run_validate("Oracle", "gqteashmd", r"C:\w.toml", run=run, exe="wsl.exe")
        assert result.ok and result.exit_code == 0 and "is valid" in result.text
        assert calls[0][1]["timeout"] == gi.VALIDATE_TIMEOUT_S

    def test_invalid(self):
        run, _ = self.fake_run(2, stderr=b"gqteashmd: error: Invalid input file /mnt/c/w.toml:\n"
                                         b"  - dynamics: Value error, ...\n")
        result = gi.run_validate("Oracle", "gqteashmd", r"C:\w.toml", run=run, exe="wsl.exe")
        assert not result.ok and result.exit_code == 2 and "Invalid input file" in result.text

    def test_command_not_found_adds_a_hint(self):
        run, _ = self.fake_run(127, stderr=b"bash: gqteashmd: command not found\n")
        result = gi.run_validate("Oracle", "gqteashmd", r"C:\w.toml", run=run, exe="wsl.exe")
        assert "check the 'gqteashmd command' field" in result.text

    def test_timeout_and_no_wsl(self, monkeypatch):
        def run(args, **kwargs):
            raise subprocess.TimeoutExpired(args, 60)
        result = gi.run_validate("Oracle", "gqteashmd", r"C:\w.toml", run=run, exe="wsl.exe")
        assert not result.ok and "did not finish in 60 s" in result.text
        monkeypatch.setattr(gi.shutil, "which", lambda name: None)
        assert "wsl.exe was not found" in gi.run_validate("", "gqteashmd", r"C:\w.toml").text

    def test_next_steps(self):
        text = gi.next_steps(r"C:\runs\w.toml")
        assert "cd /mnt/c/runs" in text and "gqteashmd validate w.toml" in text
```

- [ ] **Step 2: Run to verify they fail**

Run: `../Scripts/python.exe -m pytest tests/test_gqteashmdInput.py::TestWsl -q`
Expected: FAIL with `AttributeError: module 'gqteashmdInput' has no attribute 'linux_path'`.

- [ ] **Step 3: Append the WSL section to `gqteashmdInput.py`**

```python
# ----------------------------------------------------------------------
# The optional check with the real gqteashmd through WSL (spec section 4)
# ----------------------------------------------------------------------
DEFAULT_COMMAND = "conda activate gqteashmd-0.2.0 && gqteashmd"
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
    target = shlex.quote(linux_path(toml_path))
    chosen = [] if distro in ("", DEFAULT_DISTRIBUTION) else ["-d", distro]
    return [exe, *chosen, "--", "bash", "-lc", f"{command} validate {target}"]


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
    if done.returncode == 127 or "command not found" in output:
        text += "\n\n" + COMMAND_HINT
    return ValidateResult(done.returncode == 0 and "is valid" in output, done.returncode, text)
```

- [ ] **Step 4: Run the tests**

Run: `../Scripts/python.exe -m pytest tests/test_gqteashmdInput.py -q`
Expected: all pass.

- [ ] **Step 5: Commit**

```bash
git add gqteashmdInput.py tests/test_gqteashmdInput.py
git commit -m "feat(gqteashmd): optional gqteashmd validate through WSL" -m "Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 6: The window

**Files:**
- Create: `gqteashmdInputBuilder.py`
- Test: `tests/test_gqteashmdInputBuilder.py`

**Interfaces:**
- Consumes: Tasks 1, 3, 4, 5; `help.HelpGqteaWin.help_gqteashmd_input` (Task 7 adds the text; until then the window uses `getattr(HelpGqteaWin, "help_gqteashmd_input", "")`).
- Produces: `GqteashmdInputBuilderUI` (for `toolLoader`), `WIDGETS`, `CONTROL_ATTRIBUTES`, `TAB_TITLES`, `PREVIEW_TAB`, `widget_attr(name)`, `main()` (standalone app for a manual look).

- [ ] **Step 1: Write the failing tests**

`tests/test_gqteashmdInputBuilder.py`:

```python
"""The gqteashmd Input Builder window, headless (stub widgets, no window)."""
import asyncio
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

import gqteashmdInput as gi
import gqteashmdInputBuilder as gb
import gqteashmdKeywords as gk
from gqteashmd_shapes import SHAPES, WATER

SRC = Path(__file__).resolve().parents[1]


def stub(**kw):
    return SimpleNamespace(**{"value": None, "items": [], "enabled": True, "text": "", **kw})


class StubBox(SimpleNamespace):
    def __init__(self):
        super().__init__(children=[], enabled=True)

    def add(self, *widgets):
        self.children.extend(widgets)

    def remove(self, *widgets):
        for widget in widgets:
            self.children.remove(widget)

    def clear(self):
        self.children.clear()


def make_ui(tmp_path):
    ui = gb.GqteashmdInputBuilderUI.__new__(gb.GqteashmdInputBuilderUI)
    ui._init_state()
    for attr, _ in gb.WIDGETS.values():
        setattr(ui, attr, stub())
    for attr in gb.CUSTOM_INPUTS.values():
        setattr(ui, attr, stub(value=""))
    for attr in gb.CONTROL_ATTRIBUTES:
        setattr(ui, attr, stub(current_tab=0))
    for attr in ("states_box", "fit_states_box", "overrides_box", "casscf_slot"):
        setattr(ui, attr, StubBox())
    ui.pause_switches = {s: stub(text=s, value=False) for s in gk.STAGE_NAMES}
    ui._new_switch = lambda text: stub(text=text, value=False)
    ui._new_override_row = lambda: SimpleNamespace(
        box=stub(), stage=stub(value="prepare"), max_parallel_tasks=stub(value=""),
        threads_per_task=stub(value=""), memory_mb_per_task=stub(value=""))
    ui.dialogs, ui.answers = [], []

    async def record(title, message):
        ui.dialogs.append((title, message))

    async def confirm(title, message):
        ui.dialogs.append((title, message))
        return ui.answers.pop(0) if ui.answers else True
    ui._show_error = record
    ui._show_info = record
    ui._confirm = confirm
    ui.load(gi.defaults(cores=8))
    ui.output_dir_input.value = str(tmp_path)
    return ui


def change(ui, name, value):
    widget = getattr(ui, gb.WIDGETS[name][0]) if name in gb.WIDGETS else getattr(ui, name)
    widget.value = value
    ui.on_field_change(widget)


class TestWidgetTable:
    def test_every_scalar_key_has_one_widget(self):
        assert set(gb.WIDGETS) == {k.name for k in gi.SCALARS}
        attrs = [attr for attr, _ in gb.WIDGETS.values()]
        assert len(attrs) == len(set(attrs))

    def test_defaults_round_trip(self, tmp_path):
        spec = make_ui(tmp_path).collect()
        assert spec.values == gi.defaults(cores=8).values and spec.include_dynamics

    @pytest.mark.parametrize("name", sorted(SHAPES))
    def test_every_shape_round_trips_through_the_widgets(self, tmp_path, name):
        ui = make_ui(tmp_path)
        ui.load(SHAPES[name])
        assert gi.comparable(ui.collect()) == gi.comparable(SHAPES[name])
        assert ui.collect().molecule == SHAPES[name].molecule

    def test_a_custom_basis(self, tmp_path):
        ui = make_ui(tmp_path)
        ui.load(SHAPES["custom_names"])
        assert ui.w_electronic_basis.value == gk.CUSTOM and ui.basis_custom_input.value == "cc-pvtz"
        assert ui.collect().value("electronic.basis") == "cc-pvtz"


class TestControls:
    def test_casscf_shows_its_box_and_limits_the_choices(self, tmp_path):
        ui = make_ui(tmp_path)
        change(ui, "electronic.method", "casscf")
        assert ui.casscf_box in ui.casscf_slot.children
        assert ui.w_electronic_functional.enabled is False
        assert "analytic" not in ui.w_frequencies_method.items
        assert "nacdr" in ui.w_dynamics_coupling.items
        change(ui, "electronic.method", "tda")
        assert ui.casscf_box not in ui.casscf_slot.children
        assert ui.w_dynamics_coupling.items == ["overlap"]

    def test_triplets_with_dynamics_restrict_and_explain(self, tmp_path):
        ui = make_ui(tmp_path)
        change(ui, "electronic.triplets", "2")
        assert ui.w_dynamics_gradient_transformation.value == "none"
        assert ui.w_dynamics_hopping.items == ["sharc", "none"]
        assert "gradient_transformation" in ui.status_label.text
        assert ui.triplet_note_label.text == gb.TRIPLET_NOTE

    def test_quantum_fit_needs_complete(self, tmp_path):
        ui = make_ui(tmp_path)
        assert ui.w_analysis_fit_population.items == ["classical"]
        change(ui, "analysis.estimator", "complete")
        assert ui.w_analysis_fit_population.items == ["classical", "quantum"]

    def test_leaving_out_dynamics_disables_dynamics_and_analysis(self, tmp_path):
        ui = make_ui(tmp_path)
        change(ui, "dynamics_switch", False)
        assert ui.w_dynamics_dt_fs.enabled is False and ui.w_analysis_estimator.enabled is False
        assert ui.collect().include_dynamics is False

    def test_singlets_rebuild_the_state_switches(self, tmp_path):
        ui = make_ui(tmp_path)
        change(ui, "electronic.singlets", "4")
        assert [s.text for s in ui.states_box.children] == ["S1", "S2", "S3"]
        ui.state_switches["selection.states"][1].value = True
        change(ui, "electronic.singlets", "3")
        assert [s.text for s in ui.states_box.children] == ["S1", "S2"]
        assert ui.collect().states == ("S2",)

    def test_a_state_beyond_the_singlets_is_kept_for_the_check(self, tmp_path):
        ui = make_ui(tmp_path)
        ui.load(gi.changed(SHAPES["pause_after"], states=("S5",)))
        assert ui.collect().states == ("S5",)
        assert "problem" in ui.status_label.text

    def test_the_name_drives_directory_and_file_name_until_edited(self, tmp_path):
        ui = make_ui(tmp_path)
        change(ui, "project.name", "water")
        assert ui.w_project_directory.value == "~/gqteashmd-runs/water"
        assert ui.stem_input.value == "water"
        change(ui, "project.directory", "/data/runs")
        change(ui, "project.name", "water2")
        assert ui.w_project_directory.value == "/data/runs"

    def test_overrides(self, tmp_path):
        ui = make_ui(tmp_path)
        ui.add_override_row(None)
        row = ui.override_rows[0]
        row.stage.value, row.threads_per_task.value = "dynamics", "2"
        assert ui.collect().overrides == (gi.StageOverride("dynamics", "", "2", ""),)
        ui.remove_override_row(None)
        assert ui.collect().overrides == () and ui.overrides_box.children == []


class TestFilesAndActions:
    def test_apply_geometry_fills_name_folder_and_charge(self, tmp_path):
        ui = make_ui(tmp_path)
        gjf = tmp_path / "cation.gjf"
        gjf.write_text("# HF/STO-3G\n\ncation\n\n1 2\nO 0 0 0.1173\nH 0 0.7572 -0.4692\n"
                       "H 0 -0.7572 -0.4692\n\n")
        notes = ui.apply_geometry_file(gjf)
        assert ui.molecule.formula == "OH2" and ui.w_molecule_charge.value == "1"
        assert ui.w_project_name.value == "cation" and ui.stem_input.value == "cation"
        assert any("multiplicity 2" in n for n in notes)
        assert ui.w_molecule_multiplicity.value == "1"

    def test_preview_errors_go_to_a_dialog(self, tmp_path):
        ui = make_ui(tmp_path)
        asyncio.run(ui.preview(None))
        assert ui.dialogs[0][0] == "Input Error" and "Load a geometry" in ui.dialogs[0][1]

    def test_preview_fills_the_preview_tab(self, tmp_path):
        ui = make_ui(tmp_path)
        ui.load(SHAPES["pause_after"])
        asyncio.run(ui.preview(None))
        assert ui.preview_output.value.startswith("# gqteashmd 0.2.0 input")
        assert ui.tabs.current_tab == gb.PREVIEW_TAB and not ui.dialogs

    def test_save_writes_both_files_and_says_what_next(self, tmp_path):
        ui = make_ui(tmp_path)
        ui.load(SHAPES["pause_after"])
        ui.stem_input.value = "water"
        assert asyncio.run(ui.save_input(None)) is True
        assert (tmp_path / "water.toml").is_file() and (tmp_path / "water.xyz").is_file()
        assert "gqteashmd validate water.toml" in ui.messages_output.value
        assert ui.saved[0] == tmp_path / "water.toml"

    def test_existing_files_are_kept_unless_confirmed(self, tmp_path):
        ui = make_ui(tmp_path)
        ui.load(SHAPES["pause_after"])
        ui.stem_input.value = "water"
        (tmp_path / "water.toml").write_text("mine")
        ui.answers = [False]
        assert asyncio.run(ui.save_input(None)) is False
        assert (tmp_path / "water.toml").read_text() == "mine"

    def test_open_input_restores_the_form(self, tmp_path):
        gi.write_files(SHAPES["h2cs_soc_dynamics"], tmp_path, "h2cs")
        ui = make_ui(tmp_path)
        problems = ui.apply_input_file(tmp_path / "h2cs.toml")
        assert problems == []
        assert gi.comparable(ui.collect()) == gi.comparable(SHAPES["h2cs_soc_dynamics"])
        assert ui.stem_input.value == "h2cs" and ui.molecule.formula == "SCH2"

    def test_validate_saves_first_then_shows_gqteashmd(self, tmp_path, monkeypatch):
        ui = make_ui(tmp_path)
        ui.load(SHAPES["pause_after"])
        ui.stem_input.value = "water"
        monkeypatch.setattr(gi, "wsl_executable", lambda: "wsl.exe")
        seen = []

        def fake(distro, command, path):
            seen.append(Path(path))
            return gi.ValidateResult(True, 0, "Input file /mnt/x/water.toml is valid.")
        monkeypatch.setattr(gi, "run_validate", fake)
        ui.answers = [True]
        asyncio.run(ui.validate_with_gqteashmd(None))
        assert seen == [tmp_path / "water.toml"]
        assert ui.dialogs[-1] == ("gqteashmd: valid", "Input file /mnt/x/water.toml is valid.")

    def test_validate_without_wsl(self, tmp_path, monkeypatch):
        ui = make_ui(tmp_path)
        monkeypatch.setattr(gi, "wsl_executable", lambda: None)
        asyncio.run(ui.validate_with_gqteashmd(None))
        assert ui.dialogs[0][0] == "WSL Not Found"


def test_the_window_imports_toga():
    code = "import sys, gqteashmdInputBuilder; print('toga' in sys.modules)"
    done = subprocess.run([sys.executable, "-c", code], cwd=SRC, capture_output=True, text=True)
    assert done.stdout.strip() == "True", done.stderr
```

- [ ] **Step 2: Run to verify they fail**

Run: `../Scripts/python.exe -m pytest tests/test_gqteashmdInputBuilder.py -q`
Expected: collection error, `ModuleNotFoundError: No module named 'gqteashmdInputBuilder'`.

- [ ] **Step 3: Write the window**

`gqteashmdInputBuilder.py`:

```python
"""
Inputs > gqteashmd Input Builder: the window over ``gqteashmdInput``.

One tab per group of input tables (gqteashmdKeywords.TABS), each with its common keys first and an
Advanced box below, built from the key table: dropdowns for choices and booleans, text fields for
numbers and names. The window only moves values between widgets and a GqteashmdJobSpec (through
the WIDGETS table) and shows the checks; the rules, the TOML text, reopening and the WSL check
live in ``gqteashmdInput``. Handlers are synchronous and ``_syncing``-guarded, and widgets are
written only when a value changes (the Gaussian 16 Input Builder's rules).
Spec: docs/superpowers/specs/2026-11-30-gqteashmd-input-builder-design.md; plan rulings PR1-PR6.
"""
import asyncio
from pathlib import Path
from types import SimpleNamespace
from typing import Dict, List, Optional, Sequence, Tuple

import toga
from toga.style import Pack
from toga.style.pack import COLUMN, ROW

import gqteashmdInput as gi
import gqteashmdKeywords as gk
from help import HelpGqteaWin


def widget_attr(name: str) -> str:
    """'dynamics.dt_fs' -> 'w_dynamics_dt_fs'."""
    return "w_" + name.replace(".", "_")


# KeySpec.name -> (widget attribute, kind) for every scalar key; collect/load go through it, and a
# test checks it names every scalar key, so a new key in the table gets a control.
WIDGETS: Dict[str, Tuple[str, str]] = {k.name: (widget_attr(k.name), k.kind) for k in gi.SCALARS}
CUSTOM_INPUTS = {"electronic.basis": "basis_custom_input",
                 "electronic.functional": "functional_custom_input"}
LISTED = {"electronic.basis": gk.BASES, "electronic.functional": gk.FUNCTIONALS}
STATE_LISTS = ("selection.states", "analysis.fit_states")
RESTRICTED = ("dynamics.coupling", "frequencies.method", "dynamics.gradient_transformation",
              "dynamics.hopping", "dynamics.ekin_correction", "analysis.fit_population")
CONTROL_ATTRIBUTES = ("stem_input", "output_dir_input", "dynamics_switch", "window_low_input",
                      "window_high_input", "molecule_label", "status_label", "triplet_note_label",
                      "preview_output", "messages_output", "tabs", "casscf_box",
                      "distro_selection", "command_input", "validate_button")
TAB_TITLES = tuple(title for title, _ in gk.TABS) + ("Preview", "Help")
PREVIEW_TAB = TAB_TITLES.index("Preview")
DEFAULT_NAME = gk.BY_NAME["project.name"].default
RUNS_DIR = "~/gqteashmd-runs/"
MAX_STATE_SWITCHES = 30
TRIPLET_NOTE = ("With triplets, gqteashmd's dynamics needs coupling = overlap, "
                "gradient_transformation = none, hopping sharc or none and ekin_correction = "
                "parallel_vel (PySCF 2.14 gives no couplings between two triplets); the other "
                "choices are not offered.")


def _assign(widget, attr: str, value) -> None:
    """Write a widget property only when it changes (on WinForms every write re-lays out the window)."""
    if getattr(widget, attr, None) != value:
        setattr(widget, attr, value)


def _item_names(selection) -> List[str]:
    """The strings a Toga Selection holds (its rows carry them as ``.value``)."""
    return [getattr(item, "value", item) for item in selection.items]


class GqteashmdInputBuilderUI:
    LABEL_WIDTH = 220
    HINT_COLOR = "#666666"

    def __init__(self, *args, **kwargs):
        # gqteaWinToga passes the Button that was pressed; ignore it.
        self._init_state()
        self.machine = gi.machine_resources()
        self.window = toga.Window(title="gqteashmd Input Builder", size=(1000, 760))
        self.layout_main_window()
        self.window.show()

    def _init_state(self):
        """Everything but widgets (shared with the headless tests)."""
        self.molecule: Optional[gi.Molecule] = None
        self.saved: Optional[Tuple[Path, str]] = None
        self.machine: Optional[Tuple[Optional[int], Optional[int]]] = None
        self.pause_switches: Dict[str, object] = {}
        self.state_switches: Dict[str, List[object]] = {name: [] for name in STATE_LISTS}
        self._extra_states: Dict[str, List[str]] = {name: [] for name in STATE_LISTS}
        self._extra_pause: List[str] = []
        self.override_rows: List[SimpleNamespace] = []
        self._syncing = False
        self._last_name = DEFAULT_NAME

    # --- widget factories -------------------------------------------------
    def _label(self, text, width=None):
        return toga.Label(text, style=Pack(width=width or self.LABEL_WIDTH, margin=(6, 6, 0, 0)))

    def _row(self, *children):
        return toga.Box(children=list(children), style=Pack(direction=ROW, margin_bottom=4))

    def _heading(self, text):
        return toga.Label(text, style=Pack(font_weight="bold", margin=(10, 0, 4, 0)))

    def _hint(self, text):
        return toga.Label(text, style=Pack(color=self.HINT_COLOR, font_size=9, margin=(6, 0, 4, 8)))

    def _panel(self, *children):
        return toga.ScrollContainer(content=toga.Box(children=list(children),
                                                     style=Pack(direction=COLUMN, margin=10)),
                                    horizontal=False, style=Pack(flex=1))

    def _field(self, label, widget, hint=None):
        return self._row(self._label(label), widget, *([self._hint(hint)] if hint else []))

    def _text(self, attr, width=None, placeholder=""):
        widget = toga.TextInput(placeholder=placeholder,
                                style=Pack(width=width) if width else Pack(flex=1),
                                on_change=self.on_field_change)
        setattr(self, attr, widget)
        return widget

    def _choice(self, attr, items: Sequence[str], width=240):
        widget = toga.Selection(items=list(items), style=Pack(width=width),
                                on_change=self.on_field_change)
        setattr(self, attr, widget)
        return widget

    def _new_switch(self, text):
        return toga.Switch(text, on_change=self.on_field_change, style=Pack(margin_right=12))

    def _new_override_row(self):
        row = SimpleNamespace(
            stage=toga.Selection(items=list(gk.STAGE_NAMES), style=Pack(width=140),
                                 on_change=self.on_field_change),
            max_parallel_tasks=toga.TextInput(style=Pack(width=80), on_change=self.on_field_change),
            threads_per_task=toga.TextInput(style=Pack(width=80), on_change=self.on_field_change),
            memory_mb_per_task=toga.TextInput(style=Pack(width=100), on_change=self.on_field_change))
        row.box = self._row(row.stage, self._label(" parallel tasks:", 110), row.max_parallel_tasks,
                            self._label(" threads:", 70), row.threads_per_task,
                            self._label(" memory MB:", 90), row.memory_mb_per_task)
        return row

    # --- layout -------------------------------------------------------------
    def _key_row(self, k: gk.KeySpec, label: str):
        attr, kind = WIDGETS[k.name]
        if k.name in LISTED:
            widget = self._choice(attr, list(LISTED[k.name]) + [gk.CUSTOM], 200)
            custom = self._text(CUSTOM_INPUTS[k.name], width=200, placeholder="PySCF name")
            return self._field(label, self._row(widget, custom), k.comment)
        if kind == gk.CHOICE:
            widget = self._choice(attr, k.choices)
        elif kind == gk.BOOL:
            widget = self._choice(attr, ("false", "true"), 120)
        else:
            widget = self._text(attr, width=260)
            if k.fixed:
                widget.readonly = True
        return self._field(label, widget, k.comment)

    def _special_row(self, k: gk.KeySpec, label: str):
        if k.kind == gk.STATES:
            box = toga.Box(style=Pack(direction=ROW, flex=1))
            setattr(self, "states_box" if k.name == "selection.states" else "fit_states_box", box)
            return self._field(label, box, k.comment)
        if k.kind == gk.STAGES:
            for stage in gk.STAGE_NAMES:
                self.pause_switches[stage] = self._new_switch(stage)
            switches = list(self.pause_switches.values())
            return toga.Box(children=[self._field(label, self._row(*switches[:4]), k.comment),
                                      self._row(self._label(""), *switches[4:])],
                            style=Pack(direction=COLUMN))
        if k.kind == gk.WINDOW:
            low = self._text("window_low_input", 90, "low")
            high = self._text("window_high_input", 90, "high")
            return self._field(label, self._row(low, toga.Label(" to ", style=Pack(margin_top=6)),
                                                high), k.comment)
        return None

    def _rows_for(self, k: gk.KeySpec, label: str):
        if k.kind == gk.GEOMETRY:
            return None
        return self._special_row(k, label) if k.kind in (gk.STATES, gk.STAGES, gk.WINDOW) else \
            self._key_row(k, label)

    def _build_tab(self, tables: Sequence[str]):
        common, advanced = [], []
        for table in tables:
            keys = gk.table_keys(table)
            if table == "electronic.casscf":
                rows = [r for r in (self._rows_for(k, f"{k.key}:") for k in keys) if r is not None]
                self.casscf_box = toga.Box(children=[self._heading("[electronic.casscf]")] + rows,
                                           style=Pack(direction=COLUMN))
                self.casscf_slot = toga.Box(style=Pack(direction=COLUMN))
                common.append(self.casscf_slot)
                continue
            common.append(self._heading(f"[{table}]"))
            if table == "dynamics":
                common += [self._row(self.dynamics_switch), self.triplet_note_label]
            if table == "molecule":
                self.molecule_label = toga.Label("", style=Pack(margin=(6, 0, 4, 0), flex=1))
                common.append(self._row(self._label("geometry:"), self.molecule_label,
                                        toga.Button("Load geometry...", on_press=self.load_geometry,
                                                    style=Pack(width=140, margin_left=6))))
            for k in keys:
                row = self._rows_for(k, f"{k.name}:" if k.advanced else f"{k.key}:")
                if row is not None:
                    (advanced if k.advanced else common).append(row)
        if tables[0] == "project":
            advanced += self._overrides_section() + self._wsl_section()
        return self._panel(*common, *([self._heading("Advanced")] + advanced if advanced else []))

    def _overrides_section(self):
        self.overrides_box = toga.Box(style=Pack(direction=COLUMN))
        buttons = self._row(toga.Button("Add row", on_press=self.add_override_row,
                                        style=Pack(width=100)),
                            toga.Button("Remove row", on_press=self.remove_override_row,
                                        style=Pack(width=110, margin_left=6)))
        return [self._heading("[resources.stages.<stage>] overrides"),
                self._hint("Blank fields use the [resources] values."), self.overrides_box, buttons]

    def _wsl_section(self):
        distributions = [gi.DEFAULT_DISTRIBUTION] + gi.list_distributions()
        self.distro_selection = toga.Selection(items=distributions, style=Pack(width=260))
        self.command_input = toga.TextInput(value=gi.DEFAULT_COMMAND, style=Pack(flex=1))
        return [self._heading("gqteashmd check through WSL (optional)"),
                self._field("WSL distribution:", self.distro_selection),
                self._field("gqteashmd command:", self.command_input,
                            "as typed in WSL before 'validate <file>'")]

    def layout_main_window(self):
        self._syncing = True          # widgets fire on_change while they are built
        self.status_label = toga.Label("Ready.", style=Pack(margin=6, flex=1))
        self.triplet_note_label = toga.Label("", style=Pack(color=self.HINT_COLOR, margin=(4, 0, 4, 0)))
        self.dynamics_switch = toga.Switch("Include the [dynamics] table (runs the dynamics and the "
                                           "analysis)", value=True, on_change=self.on_field_change)
        panels = [self._build_tab(tables) for _, tables in gk.TABS]
        self.preview_output = toga.MultilineTextInput(readonly=True,
                                                      style=Pack(flex=2, font_family="monospace"))
        self.messages_output = toga.MultilineTextInput(readonly=True,
                                                       style=Pack(flex=1, font_family="monospace"))
        preview = toga.Box(children=[self.preview_output, self.messages_output],
                           style=Pack(direction=COLUMN, margin=10, flex=1))
        help_box = toga.MultilineTextInput(readonly=True, style=Pack(flex=1), value=getattr(
            HelpGqteaWin, "help_gqteashmd_input", ""))
        self.tabs = toga.OptionContainer(content=list(zip(TAB_TITLES, panels + [preview, help_box])),
                                         style=Pack(flex=1))
        self.stem_input = toga.TextInput(value=DEFAULT_NAME, style=Pack(width=220),
                                         on_change=self.on_field_change)
        self.output_dir_input = toga.TextInput(placeholder="Folder for the .toml and .xyz files",
                                               style=Pack(flex=1), on_change=self.on_field_change)
        self.validate_button = toga.Button("Validate with gqteashmd",
                                           on_press=self.validate_with_gqteashmd,
                                           style=Pack(width=190, margin=5))
        buttons = [toga.Button(text, on_press=handler, style=Pack(width=130, margin=5))
                   for text, handler in (("Load geometry...", self.load_geometry),
                                         ("Open input...", self.open_input),
                                         ("Preview", self.preview), ("Save", self.save_input))]
        footer = toga.Box(children=[
            self._row(self._label("File name (stem):", 130), self.stem_input,
                      self._label("   Output folder:", 120), self.output_dir_input,
                      toga.Button("Browse", on_press=self.browse_output_dir,
                                  style=Pack(width=90, margin_left=5))),
            self._row(*buttons, self.validate_button,
                      toga.Button("Close", on_press=self.closeTopLevel, style=Pack(width=90, margin=5))),
            self.status_label,
        ], style=Pack(direction=COLUMN))
        self.window.content = toga.Box(children=[self.tabs, footer],
                                       style=Pack(direction=COLUMN, margin=10, flex=1))
        _assign(self.validate_button, "enabled", gi.wsl_executable() is not None)
        self._syncing = False
        self.load(gi.defaults())

    # --- spec <-> widgets -----------------------------------------------------
    def _set_items(self, selection, items: Sequence[str]) -> None:
        if _item_names(selection) != list(items):
            selection.items = list(items)

    def _n_excited(self, singlets_text: str) -> int:
        n = gi.int_or_none(singlets_text)
        return max(0, min((n or 1) - 1, MAX_STATE_SWITCHES))

    def _set_state_switches(self, name: str, n_excited: int, checked: Sequence[str]) -> None:
        box = self.states_box if name == "selection.states" else self.fit_states_box
        labels = [f"S{i}" for i in range(1, n_excited + 1)]
        if [getattr(s, "text", "") for s in self.state_switches[name]] != labels:
            box.clear()
            self.state_switches[name] = [self._new_switch(label) for label in labels]
            for switch in self.state_switches[name]:
                box.add(switch)
        for switch in self.state_switches[name]:
            _assign(switch, "value", switch.text in checked)
        self._extra_states[name] = [s for s in checked if s not in labels]

    def _checked(self, name: str) -> Tuple[str, ...]:
        on = [s.text for s in self.state_switches[name] if s.value]
        return tuple(on + self._extra_states[name])

    def _set_override_rows(self, overrides: Sequence[gi.StageOverride]) -> None:
        self.overrides_box.clear()
        self.override_rows = []
        for override in overrides:
            row = self._new_override_row()
            for key in ("stage", "max_parallel_tasks", "threads_per_task", "memory_mb_per_task"):
                _assign(getattr(row, key), "value", getattr(override, key))
            self.override_rows.append(row)
            self.overrides_box.add(row.box)

    def collect(self) -> gi.GqteashmdJobSpec:
        values = {}
        for name, (attr, _) in WIDGETS.items():
            widget = getattr(self, attr)
            if name in CUSTOM_INPUTS and widget.value == gk.CUSTOM:
                values[name] = (getattr(self, CUSTOM_INPUTS[name]).value or "").strip()
            else:
                values[name] = "" if widget.value is None else str(widget.value).strip()
        overrides = tuple(gi.StageOverride(row.stage.value or "",
                                           (row.max_parallel_tasks.value or "").strip(),
                                           (row.threads_per_task.value or "").strip(),
                                           (row.memory_mb_per_task.value or "").strip())
                          for row in self.override_rows)
        return gi.GqteashmdJobSpec(
            values=values, states=self._checked("selection.states"),
            fit_states=self._checked("analysis.fit_states"),
            pause_after=tuple(s for s in gk.STAGE_NAMES if self.pause_switches[s].value)
            + tuple(self._extra_pause),
            window=((self.window_low_input.value or "").strip(),
                    (self.window_high_input.value or "").strip()),
            overrides=overrides, include_dynamics=bool(self.dynamics_switch.value),
            molecule=self.molecule)

    def load(self, spec: gi.GqteashmdJobSpec) -> None:
        self._syncing = True
        try:
            for name in RESTRICTED:
                self._set_items(getattr(self, WIDGETS[name][0]), gk.BY_NAME[name].choices)
            for name, (attr, _) in WIDGETS.items():
                value = spec.values.get(name, "")
                widget = getattr(self, attr)
                if name in CUSTOM_INPUTS:
                    custom = getattr(self, CUSTOM_INPUTS[name])
                    listed = value in LISTED[name]
                    _assign(widget, "value", value if listed else gk.CUSTOM)
                    _assign(custom, "value", "" if listed else value)
                else:
                    _assign(widget, "value", value)
            n = self._n_excited(spec.value("electronic.singlets"))
            self._set_state_switches("selection.states", n, spec.states)
            self._set_state_switches("analysis.fit_states", n, spec.fit_states)
            for stage, switch in self.pause_switches.items():
                _assign(switch, "value", stage in spec.pause_after)
            self._extra_pause = [s for s in spec.pause_after if s not in gk.STAGE_NAMES]
            _assign(self.window_low_input, "value", spec.window[0])
            _assign(self.window_high_input, "value", spec.window[1])
            self._set_override_rows(spec.overrides)
            _assign(self.dynamics_switch, "value", spec.include_dynamics)
            self.molecule = spec.molecule
            self._last_name = spec.value("project.name")
        finally:
            self._syncing = False
        self.refresh()

    # --- live updates ---------------------------------------------------------
    def on_field_change(self, widget):
        if self._syncing:
            return
        if widget is getattr(self, widget_attr("electronic.singlets"), None):
            self._syncing = True
            try:
                n = self._n_excited(widget.value)
                for name in STATE_LISTS:
                    self._set_state_switches(name, n, self._checked(name))
            finally:
                self._syncing = False
        elif widget is getattr(self, widget_attr("project.name"), None):
            self._follow_name(widget.value or "")
        self.refresh()

    def _follow_name(self, new: str) -> None:
        new, old = new.strip(), self._last_name
        self._syncing = True
        try:
            directory = getattr(self, widget_attr("project.directory"))
            if (directory.value or "").strip() == RUNS_DIR + old:
                _assign(directory, "value", RUNS_DIR + new)
            if (self.stem_input.value or "").strip() in ("", old):
                _assign(self.stem_input, "value", new)
        finally:
            self._syncing = False
        self._last_name = new

    def _restrict(self, name: str, allowed: Sequence[str]) -> List[str]:
        widget = getattr(self, WIDGETS[name][0])
        allowed, old = list(allowed), widget.value
        self._set_items(widget, allowed)
        if old in allowed:
            _assign(widget, "value", old)
            return []
        default = gk.BY_NAME[name].default
        new = default if default in allowed else allowed[0]
        _assign(widget, "value", new)
        return [f"{name} set to {new} ({old} is not available here)"] if old else []

    def _show_casscf(self, shown: bool) -> None:
        present = self.casscf_box in list(self.casscf_slot.children)
        if shown and not present:
            self.casscf_slot.add(self.casscf_box)
        elif not shown and present:
            self.casscf_slot.remove(self.casscf_box)

    def refresh_controls(self) -> List[str]:
        spec = self.collect()
        casscf = spec.value("electronic.method") == "casscf"
        triplets = gi.int_or_none(spec.value("electronic.triplets")) or 0
        dynamics = spec.include_dynamics
        spin_orbit = dynamics and triplets > 0
        notes: List[str] = []
        self._syncing = True
        try:
            notes += self._restrict("dynamics.coupling",
                                    ("overlap", "nacdr") if casscf and not spin_orbit else ("overlap",))
            notes += self._restrict("frequencies.method", ("auto", "finite_difference") if casscf
                                    else gk.BY_NAME["frequencies.method"].choices)
            notes += self._restrict("dynamics.gradient_transformation",
                                    ("none",) if spin_orbit else ("ngt", "none"))
            notes += self._restrict("dynamics.hopping", ("sharc", "none") if spin_orbit
                                    else gk.BY_NAME["dynamics.hopping"].choices)
            notes += self._restrict("dynamics.ekin_correction", ("parallel_vel",) if spin_orbit
                                    else gk.BY_NAME["dynamics.ekin_correction"].choices)
            notes += self._restrict("analysis.fit_population",
                                    gk.BY_NAME["analysis.fit_population"].choices
                                    if spec.value("analysis.estimator") == "complete"
                                    else ("classical",))
            enabled = {attr: dynamics for name, (attr, _) in WIDGETS.items()
                       if name.startswith(("dynamics.", "analysis."))}
            functional = getattr(self, widget_attr("electronic.functional"))
            basis = getattr(self, widget_attr("electronic.basis"))
            enabled[widget_attr("electronic.functional")] = not casscf
            enabled["functional_custom_input"] = not casscf and functional.value == gk.CUSTOM
            enabled["basis_custom_input"] = basis.value == gk.CUSTOM
            enabled[widget_attr("electronic.grid_level")] = not casscf
            for attr, on in enabled.items():
                _assign(getattr(self, attr), "enabled", on)
            for switch in self.state_switches["analysis.fit_states"]:
                _assign(switch, "enabled", dynamics)
            _assign(self.triplet_note_label, "text", TRIPLET_NOTE if spin_orbit else "")
            self._show_casscf(casscf)
        finally:
            self._syncing = False
        return notes

    def _molecule_text(self) -> str:
        if self.molecule is None:
            return ("No geometry loaded: Load geometry... (.xyz, Gaussian input or output, .fchk, "
                    ".pdb, .mol, .sdf)")
        return (f"{self.molecule.formula}, {len(self.molecule.atoms)} atoms, from "
                f"{self.molecule.source}")

    def refresh(self) -> None:
        notes = self.refresh_controls()
        _assign(self.molecule_label, "text", self._molecule_text())
        checked = gi.check(self.collect(), machine=self.machine or (None, None))
        if notes:
            self._status("; ".join(notes))
        else:
            self._status("Ready to save." if checked.ok else
                         f"{len(checked.errors)} problem(s) to fix; Preview lists them.")

    def _status(self, text: str) -> None:
        _assign(self.status_label, "text", text)

    # --- dialogs ------------------------------------------------------------
    async def _show_error(self, title: str, message: str):
        await self.window.dialog(toga.ErrorDialog(title, message))

    async def _show_info(self, title: str, message: str):
        await self.window.dialog(toga.InfoDialog(title, message))

    async def _confirm(self, title: str, message: str) -> bool:
        return bool(await self.window.dialog(toga.QuestionDialog(title, message)))

    # --- stage overrides --------------------------------------------------------
    def add_override_row(self, widget):
        row = self._new_override_row()
        self.override_rows.append(row)
        self.overrides_box.add(row.box)
        self.refresh()

    def remove_override_row(self, widget):
        if self.override_rows:
            row = self.override_rows.pop()
            self.overrides_box.remove(row.box)
        self.refresh()

    # --- files ------------------------------------------------------------------
    async def browse_output_dir(self, widget):
        try:
            folder = await self.window.dialog(toga.SelectFolderDialog(
                title="Folder for the gqteashmd input"))
            if folder:
                self.output_dir_input.value = str(folder)
        except Exception as exc:
            await self._show_error("Folder Selection Error", str(exc))

    async def load_geometry(self, widget):
        try:
            path = await self.window.dialog(toga.OpenFileDialog(
                title="Geometry of the molecule", file_types=list(gi.GEOMETRY_FILE_TYPES)))
            if path:
                notes = self.apply_geometry_file(path)
                if notes:
                    await self._show_info("Geometry Notes", "\n".join(notes))
        except ValueError as exc:
            await self._show_error("Geometry Error", str(exc))
        except Exception as exc:
            await self._show_error("File Selection Error", str(exc))

    def apply_geometry_file(self, path) -> List[str]:
        """Load a structure file; fill the charge (when the file gives it), the folder and, while
        it is still the default, the project name. Returns notes for the user."""
        path = Path(path)
        molecule, charge, multiplicity, notes = gi.load_molecule(path)
        self.molecule = molecule
        self._syncing = True
        try:
            if charge is not None:
                _assign(getattr(self, widget_attr("molecule.charge")), "value", str(charge))
            if not (self.output_dir_input.value or "").strip():
                _assign(self.output_dir_input, "value", str(path.resolve().parent))
        finally:
            self._syncing = False
        if multiplicity not in (None, 1):
            notes.append(f"{path.name} gives multiplicity {multiplicity}; gqteashmd takes "
                         "closed-shell singlets only, so multiplicity stays 1.")
        name_widget = getattr(self, widget_attr("project.name"))
        if (name_widget.value or "").strip() == DEFAULT_NAME:
            name = "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in path.stem)
            self._syncing = True
            try:
                _assign(name_widget, "value", name or DEFAULT_NAME)
            finally:
                self._syncing = False
            self._follow_name(name or DEFAULT_NAME)
        self.refresh()
        self._status(f"Geometry loaded from {path.name}: {molecule.formula}, "
                     f"{len(molecule.atoms)} atoms.")
        return notes

    def apply_input_file(self, path) -> List[str]:
        """Open input...: a .toml into the form; returns the reader's problems."""
        path = Path(path)
        reopened = gi.read_toml_file(path)
        self.load(reopened.spec)
        self._syncing = True
        try:
            _assign(self.output_dir_input, "value", str(path.resolve().parent))
            _assign(self.stem_input, "value", path.stem)
        finally:
            self._syncing = False
        self.saved = None
        _assign(self.messages_output, "value",
                "\n".join(f"NOTE: {p}" for p in reopened.problems) or "Read without notes.")
        self._status(f"{path.name} read into the form"
                     + (f" with {len(reopened.problems)} note(s)." if reopened.problems else "."))
        return reopened.problems

    async def open_input(self, widget):
        try:
            path = await self.window.dialog(toga.OpenFileDialog(title="Open a gqteashmd input",
                                                                file_types=["toml"]))
            if path:
                problems = self.apply_input_file(path)
                if problems:
                    await self._show_info("Read with Notes", "\n".join(f"- {p}" for p in problems))
        except ValueError as exc:
            await self._show_error("Open Input Error", str(exc))
        except Exception as exc:
            await self._show_error("File Selection Error", str(exc))

    # --- preview, save, validate ---------------------------------------------------
    def _stem(self, spec: gi.GqteashmdJobSpec) -> str:
        return (self.stem_input.value or "").strip() or spec.value("project.name")

    @staticmethod
    def _warnings_text(checked: gi.Checked) -> str:
        return "\n".join(f"WARNING: {w}" for w in checked.warnings) if checked.warnings else \
            "No warnings."

    async def preview(self, widget):
        spec = self.collect()
        checked = gi.check(spec, machine=self.machine or (None, None))
        if not checked.ok:
            await self._show_error("Input Error", "\n".join(f"- {e}" for e in checked.errors))
            return
        stem = self._stem(spec)
        self.preview_output.value = gi.toml_text(spec, stem)
        self.messages_output.value = self._warnings_text(checked)
        self.tabs.current_tab = PREVIEW_TAB
        self._status(f"Preview of {stem}.toml (not saved yet).")

    async def save_input(self, widget) -> bool:
        spec = self.collect()
        checked = gi.check(spec, machine=self.machine or (None, None))
        if not checked.ok:
            await self._show_error("Input Error", "\n".join(f"- {e}" for e in checked.errors))
            return False
        stem = self._stem(spec)
        try:
            toml_path, xyz_path = gi.output_paths(self.output_dir_input.value, stem)
        except ValueError as exc:
            await self._show_error("Save Error", str(exc))
            return False
        existing = [p.name for p in (toml_path, xyz_path) if p.exists()]
        if existing and not await self._confirm(
                "Replace Files?", f"{', '.join(existing)} already exist in {toml_path.parent}. "
                                  "Replace them?"):
            return False
        try:
            toml_path, xyz_path, text = gi.write_files(spec, toml_path.parent, stem)
        except ValueError as exc:
            await self._show_error("Write Error", str(exc))
            return False
        self.saved = (toml_path, text)
        self.preview_output.value = text
        self.messages_output.value = "\n".join(["Written:", f"  {toml_path}", f"  {xyz_path}", "",
                                                gi.next_steps(toml_path), "",
                                                self._warnings_text(checked)])
        self.tabs.current_tab = PREVIEW_TAB
        self._status(f"Saved {toml_path.name} and {xyz_path.name}.")
        return True

    def _unsaved(self) -> bool:
        if self.saved is None:
            return True
        try:
            return gi.toml_text(self.collect(), self.saved[0].stem) != self.saved[1]
        except ValueError:
            return True

    async def validate_with_gqteashmd(self, widget):
        if gi.wsl_executable() is None:
            await self._show_error("WSL Not Found", "wsl.exe was not found: the gqteashmd check needs "
                                                    "WSL with gqteashmd installed. The builder's own "
                                                    "checks still apply.")
            return
        if self._unsaved():
            if not await self._confirm("Save First?", "gqteashmd checks the saved file. Save the "
                                                      "input now?"):
                return
            if not await self.save_input(widget):
                return
        toml_path = self.saved[0]
        distro = self.distro_selection.value or gi.DEFAULT_DISTRIBUTION
        command = (self.command_input.value or "").strip() or gi.DEFAULT_COMMAND
        self._status(f"Running gqteashmd validate on {toml_path.name} in WSL...")
        _assign(self.validate_button, "enabled", False)
        try:
            result = await asyncio.to_thread(gi.run_validate, distro, command, toml_path)
        finally:
            _assign(self.validate_button, "enabled", True)
        self.messages_output.value = result.text
        self.tabs.current_tab = PREVIEW_TAB
        if result.ok:
            self._status(f"gqteashmd: {toml_path.name} is valid.")
            await self._show_info("gqteashmd: valid", result.text)
        else:
            self._status(f"gqteashmd did not accept {toml_path.name} (exit code {result.exit_code}).")
            await self._show_error("gqteashmd: not valid", result.text)

    def closeTopLevel(self, widget):
        self.window.close()


def main():
    """The builder on its own (a manual look, outside gqteaWinToga)."""
    class _App(toga.App):
        def startup(self):
            self.main_window = toga.MainWindow(title="gqteashmd Input Builder (standalone)")
            self.main_window.content = toga.Box()
            self.main_window.show()
            self.builder = GqteashmdInputBuilderUI()
    return _App("gqteashmd Input Builder", "br.ueg.gqtea.gqteashmd_input_builder")


if __name__ == "__main__":
    main().main_loop()
```

- [ ] **Step 4: Run the tests**

Run: `../Scripts/python.exe -m pytest tests/test_gqteashmdInputBuilder.py -q`
Expected: all pass. The headless tests do not create Toga widgets; the layout code is exercised by the manual look in Step 5.

- [ ] **Step 5: Open the window once (manual look)**

Run (PowerShell, from `venv/src`): `..\Scripts\python.exe gqteashmdInputBuilder.py`
Expected: the builder window opens with eight tabs; switching method to casscf shows the `[electronic.casscf]` box; Close works. Report what was seen (and any exception printed in the console) in the task report; do not change the layout beyond fixing an exception.

- [ ] **Step 6: Commit**

```bash
git add gqteashmdInputBuilder.py tests/test_gqteashmdInputBuilder.py
git commit -m "feat(gqteashmd): the gqteashmd Input Builder window" -m "Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 7: The button on the Inputs tab and the help text

**Files:**
- Modify: `toolLoader.py` (the Inputs tuple and `_frozen_build_imports`)
- Modify: `help.py` (add `help_gqteashmd_input` to `HelpGqteaWin`, after `help_gaussian_input`)
- Modify: `gqteashmdInputBuilder.py` (use `HelpGqteaWin.help_gqteashmd_input` directly)
- Test: `tests/test_gqteashmdInputBuilder.py` (append), `tests/test_toolLoader.py` (run)

- [ ] **Step 1: Append the failing help test**

```python
def test_the_help_text_names_the_buttons_and_the_rules():
    from help import HelpGqteaWin
    text = HelpGqteaWin.help_gqteashmd_input
    for phrase in ("GQTEASHMD INPUT BUILDER", "Load geometry", "Open input", "Preview", "Save",
                   "Validate with gqteashmd", "~/gqteashmd-runs", "gqteashmd validate"):
        assert phrase in text, phrase
```

Run: `../Scripts/python.exe -m pytest tests/test_gqteashmdInputBuilder.py -q -k help`
Expected: FAIL with `AttributeError: type object 'HelpGqteaWin' has no attribute 'help_gqteashmd_input'`.

- [ ] **Step 2: Add the help text to `help.py`**

Inside `class HelpGqteaWin`, after `help_gaussian_input`:

```python
    help_gqteashmd_input = """GQTEASHMD INPUT BUILDER

Writes the input file of gqteashmd, the group's surface-hopping molecular dynamics program
(gqteashmd 0.2.0, Linux/WSL), and checks that gqteashmd will accept it.

1. Load geometry...: any structure file the app reads (.xyz, a Gaussian input or output, .fchk,
   .pdb, .mol, .sdf). Its charge is taken when the file gives one. gqteashmd takes closed-shell
   singlet molecules only (multiplicity 1).
2. Fill the tabs. Every key of the gqteashmd input is there with gqteashmd's default; the
   Advanced box at the bottom of each tab holds the keys most runs leave alone. Choices are
   dropdowns; the form offers only the combinations gqteashmd accepts (for example, no 'nacdr'
   couplings without CASSCF, and the spin-orbit settings when triplets are in the dynamics).
3. Preview shows the file and any warnings; Save writes <name>.toml and <name>.xyz into the output
   folder (UTF-8, Linux line endings) and reads the file back to check it.
4. Validate with gqteashmd (optional, needs WSL with gqteashmd installed) runs
   'gqteashmd validate' on the saved file and shows its answer.

Open input... reads an existing gqteashmd .toml back into the form; keys it does not know and
invalid values are listed, never dropped silently.

Where the project runs: gqteashmd refuses a project directory on a Windows drive (/mnt/c) or under
OneDrive. The default, ~/gqteashmd-runs/<name>, is in your Linux home in WSL.

Then, in WSL: cd to the folder of the .toml, run 'gqteashmd validate <name>.toml' and
'gqteashmd run <name>.toml'. The gqteashmd user manual and student guide are on its website.
"""
```

In `gqteashmdInputBuilder.py`, replace `value=getattr(HelpGqteaWin, "help_gqteashmd_input", "")` with `value=HelpGqteaWin.help_gqteashmd_input`.

- [ ] **Step 3: Register the tool**

In `toolLoader.py`, the Inputs tuple becomes:

```python
    ("Inputs", (
        ToolSpec("CPMD Inputs", "cpmdInput", "CpmdInputUI"),
        ToolSpec("SH Input Builder", "spectraSH", "SurfaceHoppingUI"),
        ToolSpec("Collision Input", "collision", "CollisionUI"),
        ToolSpec("cp.x Input Builder", "cpx_input_builder", "CPInputBuilderUI"),
        ToolSpec("ORCA Input Builder", "orca_input_builder", "ORCAInputBuilderUI"),
        ToolSpec("gqteaMD Input Builder", "gqteaMDinputBuilder", "GqteaMDInputBuilderUI"),
        ToolSpec("Gaussian 16 Input Builder", "gaussianInputBuilder", "GaussianInputBuilderUI"),
        ToolSpec("gqteashmd Input Builder", "gqteashmdInputBuilder", "GqteashmdInputBuilderUI"),
    )),
```

and in `_frozen_build_imports`, the line `import gqteaMDinputBuilder, gaussianInputBuilder` becomes `import gqteaMDinputBuilder, gaussianInputBuilder, gqteashmdInputBuilder`.

- [ ] **Step 4: Run the tests**

Run: `../Scripts/python.exe -m pytest tests/test_gqteashmdInputBuilder.py tests/test_toolLoader.py -q`
Expected: all pass (the loader's catalogue and frozen-import tests include the new tool).

- [ ] **Step 5: Run the whole suite**

Run: `../Scripts/python.exe -m pytest tests/ -q`
Expected: only the four known baseline failures (CLAUDE.md); report the counts.

- [ ] **Step 6: Commit**

```bash
git add toolLoader.py help.py gqteashmdInputBuilder.py tests/test_gqteashmdInputBuilder.py
git commit -m "feat(gqteashmd): the gqteashmd Input Builder on the Inputs tab, with its help" -m "Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 8: The check against the real gqteashmd

**Files:**
- Create: `tools/check_gqteashmd_inputs.py`

**Interfaces:**
- Consumes: `tests/gqteashmd_shapes.py` (`SHAPES`, `NEGATIVES`, `RUNS`), `gi.write_files`, `gi.toml_text`, `gi.xyz_text`, `gi.check`, `gi.run_validate`, `gi.linux_path`.

- [ ] **Step 1: Write the script**

`tools/check_gqteashmd_inputs.py`:

```python
"""Dev-time check of the gqteashmd Input Builder against the real gqteashmd (never run by the suite).

Run from venv/src on Windows, with WSL and gqteashmd 0.2.0 installed:

    ..\\Scripts\\python.exe tools\\check_gqteashmd_inputs.py --distro OracleLinux_9_5 \\
        --command "source ~/miniforge3/etc/profile.d/conda.sh && conda activate ~/release_check/0.2.0/env && gqteashmd" \\
        [--runs]

Writes every shape of tests/gqteashmd_shapes.py into /tmp/gqteashmd_check/<name>/ in the
distribution (WSL's own filesystem) and runs `gqteashmd validate` on it:
  - valid:   every SHAPE must pass the builder's checks and gqteashmd's;
  - invalid: every NEGATIVE must be refused by both, each naming the same fragment;
  - runs (--runs): the RUNS go through `gqteashmd run` in ~/gqteashmd-check/<name> (exit 0).
Prints one line per file and the number of failures (exit status 1 if any).
"""
import argparse
import shlex
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(HERE), str(HERE / "tests")]

import gqteashmdInput as gi  # noqa: E402
import gqteashmd_shapes as shapes  # noqa: E402

NO_MACHINE = (None, None)


def write_raw(spec, folder: Path, name: str) -> Path:
    """Write past the builder's checks (for the negatives)."""
    folder.mkdir(parents=True, exist_ok=True)
    (folder / f"{name}.xyz").write_text(gi.xyz_text(spec.molecule, name), encoding="utf-8",
                                        newline="\n")
    path = folder / f"{name}.toml"
    path.write_text(gi.toml_text(spec, name), encoding="utf-8", newline="\n")
    return path


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--distro", required=True)
    parser.add_argument("--command", required=True)
    parser.add_argument("--runs", action="store_true")
    args = parser.parse_args(argv)
    root = Path(rf"\\wsl.localhost\{args.distro}\tmp\gqteashmd_check")
    failures = 0
    for name, spec in shapes.SHAPES.items():
        folder = root / name
        folder.mkdir(parents=True, exist_ok=True)
        checked = gi.check(spec, machine=NO_MACHINE)
        path = gi.write_files(spec, folder, name)[0]
        result = gi.run_validate(args.distro, args.command, path)
        good = checked.ok and result.ok
        failures += not good
        print(f"valid    {name:28s} builder {'ok' if checked.ok else checked.errors} | gqteashmd "
              f"exit {result.exit_code}{'' if result.ok else ': ' + result.text}")
    for name, spec, fragment in shapes.NEGATIVES:
        ours = [e for e in gi.check(spec, machine=NO_MACHINE).errors if fragment in e]
        path = write_raw(spec, root / f"neg_{name}", name)
        result = gi.run_validate(args.distro, args.command, path)
        theirs = result.exit_code == 2 and fragment in result.text
        failures += not (ours and theirs)
        print(f"invalid  {name:28s} builder {'refuses' if ours else 'MISSES'} | gqteashmd exit "
              f"{result.exit_code}, {'names' if fragment in result.text else 'does NOT name'} "
              f"{fragment!r}")
        if not theirs:
            print("         " + result.text.replace("\n", "\n         "))
    if args.runs:
        for name, spec in shapes.RUNS.items():
            folder = root / name
            folder.mkdir(parents=True, exist_ok=True)
            path = gi.write_files(spec, folder, name)[0]
            project = spec.value("project.directory")
            command = (f"rm -rf -- {project} && {args.command} run "
                       f"{shlex.quote(gi.linux_path(path))}")
            done = subprocess.run(["wsl", "-d", args.distro, "--", "bash", "-lc", command],
                                  capture_output=True, timeout=3600)
            failures += done.returncode != 0
            tail = (done.stdout + done.stderr).decode("utf-8", errors="replace").strip().splitlines()
            print(f"run      {name:28s} exit {done.returncode}")
            for line in tail[-6:]:
                print("         " + line)
    print(f"{failures} failure(s)")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
```

- [ ] **Step 2: Run it (validation only)**

Run (PowerShell, from `venv/src`):

```powershell
..\Scripts\python.exe tools\check_gqteashmd_inputs.py --distro OracleLinux_9_5 --command "source ~/miniforge3/etc/profile.d/conda.sh && conda activate ~/release_check/0.2.0/env && gqteashmd"
```

Expected: 10 `valid` lines with exit 0, 19 `invalid` lines `builder refuses | gqteashmd exit 2, names ...`, `0 failure(s)`. A `valid` failure means the builder writes something gqteashmd refuses, or a shape breaks a rule gqteashmd has and the builder lacks: find the difference in gqteashmd's message, fix the builder (Tasks 3-4) or the shape, and re-run. A `MISSES` line means a builder rule is missing; a `does NOT name` line means gqteashmd's message differs from the fragment: read gqteashmd's text and adjust the **fragment** only if both messages are right. Never weaken a rule to make a line pass.

- [ ] **Step 3: Run it with the real runs**

Same command plus `--runs`.
Expected: both `run` lines exit 0 (about 1-3 min each); the last lines printed are gqteashmd's own (`Workflow complete: ...`). If `run_water_dynamics` exits 4 at `analysis`, read the printed lines: a water CIS trajectory can end early (USER_MANUAL of gqteashmd 5.8); report it with the output rather than changing the shape silently.

- [ ] **Step 4: Record the results**

Write the counts, the exit codes, the date and `gqteashmd 0.2.0 (commit 320bda1)` into the task report; Task 9 copies them into CLAUDE.md.

- [ ] **Step 5: Commit**

```bash
git add tools/check_gqteashmd_inputs.py
git commit -m "test(gqteashmd): dev-time check of generated inputs with the real gqteashmd" -m "Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 9: The documents

**Files:**
- Modify: `USER_MANUAL.md` (index entry under Inputs; a new section after *Gaussian 16 Input Builder*'s section)
- Modify: `CLAUDE.md` (a new entry after the Gaussian 16 Input Builder entries; the tool count in the startup paragraph if it names one)
- Modify: `docs/superpowers/specs/2026-11-30-gqteashmd-input-builder-design.md` (an erratum block at the top listing PR1-PR6)

- [ ] **Step 1: USER_MANUAL**

In the index (around line 45, after `- [Gaussian 16 Input Builder](#gaussian-16-input-builder)`), add `    - [gqteashmd Input Builder](#gqteashmd-input-builder)` with the same indentation. After the Gaussian 16 Input Builder section (before the next `####` heading that follows it), add:

```markdown
#### gqteashmd Input Builder

**Inputs > gqteashmd Input Builder** writes the input file of **gqteashmd 0.2.0**, the group's surface-hopping molecular dynamics program (Linux, run in WSL), and checks that gqteashmd will accept it. Nothing is run from the window.

1. **Load geometry...** reads any structure file the app reads (`.xyz`, a Gaussian input or output, `.fchk`, `.pdb`, `.mol`, `.sdf`) and takes its charge when the file gives one. gqteashmd takes closed-shell singlet molecules only.
2. Six tabs hold **every key** of the gqteashmd input with gqteashmd's own default: *Project & resources*, *Electronic structure*, *Geometry & frequencies*, *Sampling & excitations*, *Dynamics* and *Analysis*. The keys most runs leave alone are in the **Advanced** box at the bottom of each tab. Choices are dropdowns, and the form offers only combinations gqteashmd accepts: CASSCF shows its active-space box, `nacdr` couplings and analytic frequencies are offered only with CASSCF, and with triplets in the dynamics only the spin-orbit settings gqteashmd allows. Switching off *Include the [dynamics] table* writes an input that stops after the initial-state selection.
3. **Preview** shows the file and the warnings. **Save** writes `<name>.toml` and `<name>.xyz` into the output folder (UTF-8, Linux line endings), then reads the `.toml` back to check it. Every key is written with a short comment, so the file records exactly what will run.
4. **Validate with gqteashmd** (optional; needs WSL with gqteashmd installed) runs `gqteashmd validate` on the saved file and shows its answer. Set the WSL distribution and the command that starts gqteashmd (default `conda activate gqteashmd-0.2.0 && gqteashmd`) in the Advanced box of the first tab.

**Open input...** reads an existing gqteashmd `.toml`; keys the builder does not know and invalid values are listed, and the rest is loaded.

Before saving, the builder applies gqteashmd 0.2.0's rules itself (ranges, the CASSCF state counts, the time step, the couplings, the triplet rules, the selected states), lists every problem at once, and warns about settings gqteashmd accepts but that are risky (a DFT grid below 5 with dynamics, too few samples for the requested trajectories, fewer than 50 trajectories, triplet dynamics). **The project directory** must be a Linux path: gqteashmd refuses a directory on a Windows drive (`/mnt/c/...`) or under OneDrive, and the default is `~/gqteashmd-runs/<name>`.

Example (the start of a written file):

    # gqteashmd 0.2.0 input written by the gqteaWinToga gqteashmd Input Builder.
    # Check it with `gqteashmd validate <file>`, run it with `gqteashmd run <file>` (Linux/WSL).
    schema_version = 1

    [project]
    name = "water"                            # letters, digits, _ . - only
    directory = "~/gqteashmd-runs/water"      # results; a Linux disk, not /mnt/c or OneDrive
    seed = 12345                              # master random seed of the whole workflow

Then, in WSL: `cd` to the folder of the `.toml`, `gqteashmd validate water.toml`, `gqteashmd run water.toml`.
```

- [ ] **Step 2: CLAUDE.md**

After the Gaussian 16 Input Builder / Fukui entries, add an entry in the same style:

```markdown
- **[gqteashmdKeywords.py](gqteashmdKeywords.py) / [gqteashmdInput.py](gqteashmdInput.py) / [gqteashmdInputBuilder.py](gqteashmdInputBuilder.py)** — **Inputs > gqteashmd Input Builder**: writes gqteashmd 0.2.0's TOML input (spec [docs/superpowers/specs/2026-11-30-gqteashmd-input-builder-design.md](docs/superpowers/specs/2026-11-30-gqteashmd-input-builder-design.md), plan [docs/superpowers/plans/2026-11-30-gqteashmd-input-builder.md](docs/superpowers/plans/2026-11-30-gqteashmd-input-builder.md) with rulings PR1-PR6); help `help_gqteashmd_input`.
  - **Chain:** `toolLoader → gqteashmdInputBuilder → gqteashmdInput → {gqteashmdKeywords, help, (gaussianInput: lazy, geometry only)}`; only the window imports Toga (subprocess tests).
  - **One table:** `gqteashmdKeywords.KEYS` (83 `KeySpec`s) drives the window (`WIDGETS`), the checks, the writer and the reader; a new gqteashmd key is one entry. `tests/test_gqteashmdSchema.py` compares it with `tests/data/gqteashmd/schema_0.2.0.json`, exported from gqteashmd's pydantic models by `tools/export_gqteashmd_schema.py` (run in WSL with `~/release_check/0.2.0/env/bin/python`); a new gqteashmd release = a new export, and the failing test names the differences.
  - **Checks:** `gqteashmdInput.check` ports gqteashmd 0.2.0's schema validators and stage `check_config` rules, with its wording; plus the geometry's electron count, the project-directory rule (no Windows drive, `/mnt/<letter>` or OneDrive) and warnings. `toml_text` writes every key with a comment (unset optional keys left out); `write_files` writes `<stem>.toml`/`.xyz` with LF and reads the `.toml` back (`comparable`); `read_toml_text` lists unknown keys and invalid values as problems.
  - **WSL:** `run_validate` runs `wsl [-d distro] -- bash -lc '<command> validate <path>'` (60 s timeout); `linux_path` converts drive and `\\wsl.localhost\<distro>\` paths. Never called by the suite.
  - **Real-program check:** `tools/check_gqteashmd_inputs.py --distro … --command … [--runs]` writes `tests/gqteashmd_shapes.py`'s SHAPES (must validate), NEGATIVES (must be refused by both, naming the same fragment) and RUNS (`gqteashmd run`). Last run: <date>, gqteashmd 0.2.0 (commit 320bda1): <N> valid, <M> invalid refused by both, runs <exit codes>, <K> failures.
```

Replace the `<…>` placeholders with Task 8's recorded numbers before committing (they are measurements, filled in from the Task 8 report).

- [ ] **Step 3: Spec erratum**

At the top of the spec, after the title line, add:

```markdown
> **Erratum (implementation, plan rulings PR1-PR6):** Save uses the Gaussian builder's *File name (stem)* and *Output folder* fields instead of a save dialog (PR1); Preview fills a Preview tab instead of a separate window (PR2); with `[dynamics]` left out the dynamics and analysis controls are disabled one by one, not the tabs (PR3); the path conversion is `linux_path`, not `wslpath` (PR4); the machine warning compares `total_cores` and `total_memory_mb` with this PC (PR5); the dev-time scripts use the clean gqteashmd 0.2.0 environment `~/release_check/0.2.0/env` (PR6).
```

- [ ] **Step 4: Check the documents**

Run: `../Scripts/python.exe -m pytest tests/ -q`
Expected: only the four baseline failures.

- [ ] **Step 5: Commit**

```bash
git add USER_MANUAL.md CLAUDE.md docs/superpowers/specs/2026-11-30-gqteashmd-input-builder-design.md
git commit -m "docs(gqteashmd): the gqteashmd Input Builder in the manual and CLAUDE.md" -m "Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```
