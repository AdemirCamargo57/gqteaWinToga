"""Job shapes for the gqteashmd Input Builder tests and tools/check_gqteashmd_inputs.py.

SHAPES are valid inputs (the builder's checks pass and gqteashmd 0.5.0 must accept them),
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
    "water_geometry": shape("water_geometry", WATER_CIS, coordinates=(
        gi.GeometryCoordinate("bond", "OH1", "1 2"), gi.GeometryCoordinate("bond", "OH2", "1 3"),
        gi.GeometryCoordinate("angle", "HOH", "2 1 3"))),
    "pause_before_geometry": shape("pause_before_geometry", WATER_CIS, pause_after=("analysis",),
                                   overrides=(gi.StageOverride("geometry", "", "1", ""),),
                                   coordinates=(gi.GeometryCoordinate("bond", "OH1", "1 2"),)),
    "analysis_disabled": shape("analysis_disabled", {**WATER_CIS, "analysis.enabled": "false"}),
    "water_cis_n_steps": shape("water_cis_n_steps", {
        **WATER_CIS, "sampling.n_samples": "20", "selection.n_trajectories": "5",
        "selection.allow_fewer": "true", "dynamics.n_steps": "40", "dynamics.tmax_fs": ""},
        run_length="steps"),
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
    ("geometry_atom_count", gi.changed(_NEG, coordinates=(
        gi.GeometryCoordinate("bond", "CC", "1 2 3"),)), "needs 2 atom numbers, got 3"),
    ("geometry_atom_zero", gi.changed(_NEG, coordinates=(
        gi.GeometryCoordinate("bond", "CC", "0 2"),)), "atom numbers start at 1"),
    ("geometry_repeated_atom", gi.changed(_NEG, coordinates=(
        gi.GeometryCoordinate("angle", "HOH", "2 1 2"),)), "an atom appears twice"),
    ("geometry_bad_name", gi.changed(_NEG, coordinates=(
        gi.GeometryCoordinate("bond", "O H", "1 2"),)), "the name may contain only"),
    ("geometry_atom_beyond", gi.changed(_NEG, coordinates=(
        gi.GeometryCoordinate("bond", "OX", "1 4"),)), "atom 4 does not exist"),
    ("geometry_without_dynamics", gi.changed(_NEG, coordinates=(
        gi.GeometryCoordinate("bond", "OH", "1 2"),), include_dynamics=False),
     "[geometry] needs a [dynamics] table"),
    ("n_steps_one", gi.changed(_NEG, {"dynamics.n_steps": "1"}, run_length="steps"),
     "n_steps"),
)
