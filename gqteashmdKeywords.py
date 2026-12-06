"""
The keys of the gqteashmd 0.5.0 input file as one table (no Toga).

Spec: docs/superpowers/specs/2026-11-30-gqteashmd-input-builder-design.md (section 2.1). The window
(gqteashmdInputBuilder) builds one control per entry and gqteashmdInput checks, writes and reads
them, so a new gqteashmd key is one entry here. tests/test_gqteashmdKeywords.py and
tests/test_gqteashmdSchema.py compare the table with itself and with an export of gqteashmd's own
schema (tests/data/gqteashmd/schema_0.5.0.json, written by tools/export_gqteashmd_schema.py).
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any, Dict, Optional, Tuple

GQTEASHMD_VERSION = "0.5.0"

INT, FLOAT, STR, PATH, BOOL, CHOICE = "int", "float", "str", "path", "bool", "choice"
GEOMETRY, STATES, STAGES, WINDOW = "geometry", "states", "stages", "window"

STAGE_NAMES = ("prepare", "optimize", "frequencies", "sampling", "excitations", "selection",
               "dynamics", "analysis", "geometry")
# [geometry] (0.5.0): sub-tables bond, angle, dihedral, pyramid of name -> atom numbers (1-based);
# not a table of fixed keys, so it is not in KEYS or TABLE_ORDER (gqteashmdInput writes it last)
GEOMETRY_KINDS = ("bond", "angle", "dihedral", "pyramid")
GEOMETRY_ATOMS = {"bond": 2, "angle": 3, "dihedral": 4, "pyramid": 4}
GEOMETRY_NAME = r"[A-Za-z0-9_-]+"
GEOMETRY_MEANING = {
    "bond": "the distance of two atoms, in angstrom",
    "angle": "the angle at the middle atom, 0 to 180 degrees",
    "dihedral": "the signed torsion of four atoms in (-180, 180] degrees",
    "pyramid": "centre atom first, then its 3 neighbours: the angle of the bond to the first "
               "neighbour with the plane of the centre and the other two, signed, in degrees",
}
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
    _k("dynamics", "tmax_fs", FLOAT, 100.0, "length of each trajectory (fs); a multiple of dt_fs",
       low=0, low_open=True),
    _k("dynamics", "n_steps", INT, 200, "length of each trajectory in steps of dt_fs, instead of "
       "tmax_fs (needs gqteashmd 0.4.0)", low=2),
    _k("dynamics", "dt_fs", FLOAT, 0.5, "time step", low=0, low_open=True),
    _k("dynamics", "coupling", CHOICE, "overlap", "overlap: every method; nacdr: casscf only",
       choices=("overlap", "nacdr")),
    _k("dynamics", "hopping", CHOICE, "sharc", "surface-hopping probability (fssh needs coupling = nacdr)",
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
    _k("dynamics", "ekin_correction", CHOICE, "parallel_vel", "velocity adjustment at a hop (parallel_nac needs coupling = nacdr)",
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
