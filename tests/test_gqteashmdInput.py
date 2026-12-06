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

    def test_an_absurd_active_space_does_not_freeze_the_checks(self):
        import time
        spec = gi.changed(shape("e", ETHYLENE_CASSCF, molecule=ETHYLENE),
                          {"electronic.casscf.ncas": str(10**6),
                           "electronic.casscf.nelecas": str(10**6)})
        start = time.perf_counter()
        gi.check(spec, machine=NO_MACHINE)
        assert time.perf_counter() - start < 1.0

    def test_a_large_active_space_with_few_electrons_is_still_counted(self):
        """CAS(2,65) has 2145 singlet and 2080 triplet states: not astronomically many."""
        base = gi.changed(shape("e", ETHYLENE_CASSCF, molecule=ETHYLENE),
                          {"electronic.casscf.ncas": "65", "electronic.casscf.nelecas": "2"},
                          include_dynamics=False)
        one_error(gi.changed(base, {"electronic.singlets": "3000"}),
                  "electronic.singlets = 3000 exceeds the 2145 singlet states of CAS(2,65)")
        one_error(gi.changed(base, {"electronic.triplets": "2100"}),
                  "electronic.triplets = 2100 exceeds the 2080 triplet states of CAS(2,65)")
        assert not any("exceeds" in e for e in errors(gi.changed(base, {"electronic.singlets": "2145"})))

    @pytest.mark.parametrize("ncas, nelecas", [("2", "-2"), ("100", "-2"), ("0", "0"),
                                               ("-1", "-2")])
    def test_out_of_range_active_spaces_are_reported_not_raised(self, ncas, nelecas):
        """Typing a negative count reaches check() on every keystroke: it must not raise."""
        spec = gi.changed(shape("e", ETHYLENE_CASSCF, molecule=ETHYLENE),
                          {"electronic.casscf.ncas": ncas, "electronic.casscf.nelecas": nelecas})
        found = errors(spec)
        assert any("electronic.casscf." in e for e in found)
        assert not any("states of CAS" in e for e in found)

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

    def test_only_gqteashmds_onedrive_names_are_refused(self):
        assert gi.directory_problems("~/onedrive_backup/run") == ([], [])
        assert "is under OneDrive" in gi.directory_problems("/home/me/OneDrive/runs")[0][0]
        assert "is under OneDrive" in gi.directory_problems("~/OneDrive - Personal/runs")[0][0]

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
            if (not gi.is_written(k, method, spec.include_dynamics, spec.run_length)
                    or values.get(k.name) is None):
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
        assert text.startswith("# gqteashmd 0.5.0 input written by the gqteaWinToga gqteashmd "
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
        assert "[project] flavour is not a gqteashmd 0.5.0 key" in problems
        assert "'colour' is not a gqteashmd 0.5.0 table" in problems
        assert "[dynamics] hopping = 'tully'" in problems and "(one of sharc, fssh, none)" in problems
        assert "[dynamics] dt_fs = True is not a valid float" in problems
        assert "[dynamics] eselect_Eh is not a gqteashmd 0.5.0 key" in problems
        assert back.spec.value("dynamics.hopping") == "sharc"          # the default is kept
        assert back.spec.value("dynamics.tmax_fs") == "10.0" and back.spec.include_dynamics

    def test_invalid_list_entries_are_left_out_one_problem_each(self):
        text = gi.toml_text(SHAPES["pause_after"], "p")
        text = text.replace('pause_after = ["selection", "dynamics"]',
                            'pause_after = ["selektion", "dynamics"]')
        text = text.replace("[selection]\n", '[selection]\nstates = ["S0", "s2", "S2"]\n')
        text = text.replace("[analysis]\n", '[analysis]\nfit_states = ["T1"]\n')
        back = gi.read_toml_text(text)
        assert back.spec.pause_after == ("dynamics",)
        assert back.spec.states == ("S2",) and back.spec.fit_states == ()
        assert back.problems == [
            "[workflow] pause_after: 'selektion' is not a stage (one of "
            + ", ".join(gk.STAGE_NAMES) + "); it is left out",
            "[selection] states: 'S0' is not an excited singlet label (S1, S2, ...); it is left out",
            "[selection] states: 'S2' is listed twice; the second is left out",
            "[analysis] fit_states: 'T1' is not an excited singlet label (S1, S2, ...); it is "
            "left out"]
        assert errors(gi.changed(back.spec, molecule=WATER)) == []

    def test_an_empty_state_list_is_a_problem_and_reads_as_unset(self):
        text = gi.toml_text(SHAPES["pause_after"], "p").replace(
            "[selection]\n", "[selection]\nstates = []\n")
        back = gi.read_toml_text(text)
        assert back.spec.states == ()
        assert back.problems == ["[selection] states = [] is empty, which gqteashmd refuses; it "
                                 "is left out (unset: all excited singlets are candidates)"]
        assert gi.read_toml_text(gi.toml_text(SHAPES["water_cis_no_dynamics"], "w")).problems == []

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

    def test_a_failed_read_back_is_a_value_error(self, tmp_path, monkeypatch):
        def refuse(self, *args, **kwargs):
            raise PermissionError("locked by another program")
        monkeypatch.setattr(Path, "read_text", refuse)
        with pytest.raises(ValueError, match="water.toml.*locked by another program"):
            gi.write_files(SHAPES["pause_after"], tmp_path, "water")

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
        assert args == ["wsl.exe", "-d", "OracleLinux_9_5", "--exec", "bash", "-lc",
                        'conda activate gqteashmd-0.5.0 && gqteashmd validate "$1"', "_",
                        "/mnt/c/runs/my water/w.toml"]
        assert gi.validate_command("wsl.exe", "", "gqteashmd", r"C:\w.toml") == [
            "wsl.exe", "--exec", "bash", "-lc", 'gqteashmd validate "$1"', "_", "/mnt/c/w.toml"]

    def test_the_path_is_its_own_argument(self):
        """A $, backtick or quote in a folder name reaches bash as data, not as script text."""
        args = gi.validate_command("wsl.exe", gi.DEFAULT_DISTRIBUTION, "gqteashmd",
                                   "C:\\a$HOME`x`'q\\w.toml")
        assert args[-1] == "/mnt/c/a$HOME`x`'q/w.toml"
        assert "$HOME" not in args[-3] and args[-2] == "_"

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

    @pytest.mark.parametrize("stderr", [
        b"\nEnvironmentNameNotFound: Could not find conda environment: gqteashmd-0.5.0\n"
        b"You can list all discoverable environments with `conda info --envs`.\n",
        b"Could not find conda environment: gqteashmd-0.5.0\n",
    ])
    def test_a_missing_conda_environment_adds_a_hint_naming_it(self, stderr):
        run, _ = self.fake_run(1, stderr=stderr)
        result = gi.run_validate("Oracle", gi.DEFAULT_COMMAND, r"C:\w.toml", run=run, exe="wsl.exe")
        assert not result.ok
        assert "The conda environment 'gqteashmd-0.5.0' was not found" in result.text
        assert "'gqteashmd command' field" in result.text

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


class TestRunLength:
    """[dynamics] tmax_fs or n_steps, exactly one (gqteashmd 0.4.0)."""

    def test_the_default_is_the_total_time(self):
        spec = gi.defaults(cores=4)
        assert spec.run_length == "time" and gi.RUN_LENGTHS == ("time", "steps")
        assert spec.value("dynamics.tmax_fs") == "100.0" and spec.value("dynamics.n_steps") == "200"

    def test_time_writes_tmax_fs_only(self):
        data = tomllib.loads(gi.toml_text(shape("w", WATER_CIS), "w"))
        assert "tmax_fs" in data["dynamics"] and "n_steps" not in data["dynamics"]

    def test_steps_writes_n_steps_only(self):
        spec = gi.changed(shape("w", WATER_CIS), {"dynamics.n_steps": "24"}, run_length="steps")
        data = tomllib.loads(gi.toml_text(spec, "w"))
        assert data["dynamics"]["n_steps"] == 24 and "tmax_fs" not in data["dynamics"]
        assert errors(spec) == []

    def test_the_unused_field_is_not_checked(self):
        steps = gi.changed(shape("w", WATER_CIS), {"dynamics.tmax_fs": "1.2"}, run_length="steps")
        assert errors(steps) == []
        time = gi.changed(shape("w", WATER_CIS), {"dynamics.n_steps": "x"})
        assert errors(time) == []

    @pytest.mark.parametrize(("text", "fragment"), [
        ("1", "dynamics.n_steps = 1 must be >= 2"),
        ("2.5", "dynamics.n_steps must be an integer (got '2.5')"),
        ("", "dynamics.n_steps is required"),
    ])
    def test_invalid_n_steps(self, text, fragment):
        one_error(gi.changed(shape("w", WATER_CIS), {"dynamics.n_steps": text},
                             run_length="steps"), fragment)

    def test_steps_warn_that_gqteashmd_0_4_0_is_needed(self):
        spec = gi.changed(shape("w", WATER_CIS), run_length="steps")
        assert any("n_steps needs gqteashmd 0.4.0 or later" in w for w in warnings(spec))
        assert not any("n_steps" in w for w in warnings(shape("w", WATER_CIS)))

    def test_reading_n_steps_selects_the_steps_mode(self):
        spec = gi.changed(shape("w", WATER_CIS), {"dynamics.n_steps": "24"}, run_length="steps")
        back = gi.read_toml_text(gi.toml_text(spec, "w"))
        assert back.problems == [] and back.spec.run_length == "steps"
        assert back.spec.value("dynamics.n_steps") == "24"
        assert back.spec.value("dynamics.tmax_fs") == "100.0"  # the default, greyed out
        assert gi.comparable(back.spec) == gi.comparable(spec)

    def test_reading_both_keys_is_a_problem(self):
        back = gi.read_toml_text("[dynamics]\ntmax_fs = 10.0\nn_steps = 20\n")
        assert back.spec.run_length == "time"
        assert ("[dynamics] give either tmax_fs or n_steps, not both; tmax_fs is kept"
                in back.problems)

    def test_reading_neither_key_is_a_problem(self):
        back = gi.read_toml_text("[dynamics]\ndt_fs = 0.5\n")
        assert back.spec.run_length == "time"
        assert ("[dynamics] needs tmax_fs or n_steps (the length of each trajectory); the "
                "default tmax_fs is used" in back.problems)
        assert gi.read_toml_text("[project]\nname = 'w'\n").problems == []


GEOMETRY_WATER = (gi.GeometryCoordinate("bond", "OH1", "1 2"),
                  gi.GeometryCoordinate("bond", "OH2", "1, 3"),
                  gi.GeometryCoordinate("angle", "HOH", "2 1 3"))


def water_geometry(*coordinates, **fields):
    return gi.changed(shape("w", WATER_CIS), coordinates=tuple(coordinates), **fields)


class TestGeometryStageName:
    """The 0.5.0 pipeline ends ... dynamics, analysis, geometry."""

    def test_the_stage_list_ends_with_geometry(self):
        assert gk.STAGE_NAMES[-2:] == ("analysis", "geometry")

    def test_geometry_is_accepted_for_pauses_and_overrides(self):
        spec = gi.changed(shape("w", WATER_CIS), pause_after=("analysis", "geometry"),
                          overrides=(gi.StageOverride("geometry", "", "2", ""),))
        assert errors(spec) == []
        data = tomllib.loads(gi.toml_text(spec, "w"))
        assert data["workflow"]["pause_after"] == ["analysis", "geometry"]
        assert data["resources"]["stages"]["geometry"] == {"threads_per_task": 2}
        back = gi.read_toml_text(gi.toml_text(spec, "w"))
        assert back.problems == [] and gi.comparable(back.spec) == gi.comparable(spec)

    def test_an_unknown_stage_is_still_refused(self):
        spec = gi.changed(shape("w", WATER_CIS), pause_after=("geometri",))
        assert "workflow.pause_after: 'geometri' is not a stage" in errors(spec)


class TestGeometryReview:
    def test_the_per_kind_comments_are_pinned(self):
        assert gk.GEOMETRY_MEANING == {
            "bond": "the distance of two atoms, in angstrom",
            "angle": "the angle at the middle atom, 0 to 180 degrees",
            "dihedral": "the signed torsion of four atoms in (-180, 180] degrees",
            "pyramid": "centre atom first, then its 3 neighbours: the angle of the bond to the "
                       "first neighbour with the plane of the centre and the other two, signed, "
                       "in degrees"}
        text = gi.toml_text(water_geometry(gi.GeometryCoordinate("bond", "B", "1 2"),
                                           gi.GeometryCoordinate("pyramid", "P", "1 2 3 2")), "w")
        assert f"bond.B = [1, 2]".ljust(40) + "  # " + gk.GEOMETRY_MEANING["bond"] in text
        assert gk.GEOMETRY_MEANING["pyramid"] in text

    @pytest.mark.parametrize("table", ["[geometry.bond]\n", "[geometry]\nbond = {}\n",
                                       "[geometry]\n[geometry.angle]\n[geometry.bond]\n"])
    def test_empty_tables_read_with_the_empty_problem(self, table):
        back = gi.read_toml_text("[dynamics]\ntmax_fs = 10\n" + table)
        assert back.spec.coordinates == ()
        assert ("[geometry] lists no coordinate, which gqteashmd refuses; it is left out"
                in back.problems)

    def test_an_empty_atom_list_is_kept_for_the_check(self):
        back = gi.read_toml_text("[dynamics]\ntmax_fs = 10\n[geometry]\nbond.CC = []\n")
        assert back.problems == []
        assert back.spec.coordinates == (gi.GeometryCoordinate("bond", "CC", ""),)
        spec = gi.changed(shape("w", WATER_CIS), coordinates=back.spec.coordinates)
        assert "geometry.bond.CC needs 2 atom numbers, got 0" in errors(spec)
        assert tomllib.loads(gi.toml_text(spec, "w"))["geometry"]["bond"]["CC"] == []

    def test_a_quoted_name_round_trips(self):
        spec = water_geometry(gi.GeometryCoordinate("bond", "O H.1", "1 2"))
        text = gi.toml_text(spec, "w")
        assert 'bond."O H.1" = [1, 2]' in text
        back = gi.read_toml_text(text)
        assert back.problems == [] and back.spec.coordinates == spec.coordinates
        assert gi.comparable(back.spec) == gi.comparable(spec)
        assert gi.toml_text(back.spec, "w") == text
        assert ("geometry.bond.O H.1: the name may contain only letters, digits, _ and -"
                in errors(spec))


class TestGeometryTable:
    """[geometry] (gqteashmd 0.5.0): named bonds, angles, dihedrals and pyramids by atom number."""

    def test_no_rows_is_no_table(self):
        spec = shape("w", WATER_CIS)
        assert spec.coordinates == () and "[geometry]" not in gi.toml_text(spec, "w")
        assert errors(spec) == []

    def test_a_valid_table_passes_the_checks(self):
        assert errors(water_geometry(*GEOMETRY_WATER)) == []

    @pytest.mark.parametrize("coordinate, message", [
        (("bond", "CC", "1 2 3"), "geometry.bond.CC needs 2 atom numbers, got 3"),
        (("angle", "A", "1 2"), "geometry.angle.A needs 3 atom numbers, got 2"),
        (("dihedral", "D", "1 2 3"), "geometry.dihedral.D needs 4 atom numbers, got 3"),
        (("pyramid", "P", "1 2 3 4 5"), "geometry.pyramid.P needs 4 atom numbers, got 5"),
        (("bond", "B", "0 2"), "geometry.bond.B: atom numbers start at 1 (got [0, 2])"),
        (("bond", "B", "-1 2"), "geometry.bond.B: atom numbers start at 1 (got [-1, 2])"),
        (("angle", "A", "1 2 1"), "geometry.angle.A: an atom appears twice ([1, 2, 1])"),
        (("bond", "a b", "1 2"),
         "geometry.bond.a b: the name may contain only letters, digits, _ and -"),
        (("bond", "a.b", "1 2"),
         "geometry.bond.a.b: the name may contain only letters, digits, _ and -"),
        (("bond", "", "1 2"), "geometry.bond.: the name may contain only letters, digits, _ and -"),
        (("bond", "B", "1 4"), "geometry.bond.B: atom 4 does not exist; water.xyz has 3 atoms"),
    ])
    def test_each_rule_with_gqteashmds_wording(self, coordinate, message):
        spec = water_geometry(gi.GeometryCoordinate(*coordinate))
        spec = gi.changed(spec, molecule=gi.Molecule(WATER.atoms, "water.xyz"))
        assert message in errors(spec)

    def test_the_atom_bound_names_the_loaded_file(self):
        spec = water_geometry(gi.GeometryCoordinate("bond", "B", "1 9"))
        assert ("geometry.bond.B: atom 9 does not exist; water.xyz has 3 atoms"
                in errors(spec))

    def test_the_first_missing_atom_is_named(self):
        spec = water_geometry(gi.GeometryCoordinate("angle", "A", "7 1 5"))
        assert "geometry.angle.A: atom 7 does not exist; water.xyz has 3 atoms" in errors(spec)

    def test_several_problems_at_once(self):
        spec = water_geometry(gi.GeometryCoordinate("bond", "B", "1 1 2"),
                              gi.GeometryCoordinate("angle", "x y", "0 1 2"))
        found = errors(spec)
        for message in ("geometry.bond.B needs 2 atom numbers, got 3",
                        "geometry.bond.B: an atom appears twice ([1, 1, 2])",
                        "geometry.angle.x y: the name may contain only letters, digits, _ and -",
                        "geometry.angle.x y: atom numbers start at 1 (got [0, 1, 2])"):
            assert message in found

    def test_a_table_without_dynamics(self):
        spec = water_geometry(*GEOMETRY_WATER, include_dynamics=False)
        assert ("[geometry] needs a [dynamics] table: the geometry analysis reads the "
                "trajectories") in errors(spec)

    def test_a_repeated_name_within_a_kind(self):
        spec = water_geometry(gi.GeometryCoordinate("bond", "OH", "1 2"),
                              gi.GeometryCoordinate("bond", "OH", "1 3"))
        assert "geometry.bond.OH appears twice in [geometry.bond]" in errors(spec)

    def test_the_same_name_in_two_kinds_is_fine(self):
        spec = water_geometry(gi.GeometryCoordinate("bond", "X", "1 2"),
                              gi.GeometryCoordinate("angle", "X", "2 1 3"))
        assert errors(spec) == []

    def test_blank_rows_are_ignored(self):
        spec = water_geometry(gi.GeometryCoordinate("bond", "", ""), *GEOMETRY_WATER)
        assert errors(spec) == [] and gi.toml_text(spec, "w").count("bond.") == 2

    def test_atoms_accept_blanks_and_commas(self):
        rows, parse_errors = gi.parse_geometry(water_geometry(
            gi.GeometryCoordinate("angle", "A", " 2,1 , 3 "),
            gi.GeometryCoordinate("bond", "B", "1,2")))
        assert parse_errors == [] and rows == [("angle", "A", [2, 1, 3]), ("bond", "B", [1, 2])]

    @pytest.mark.parametrize("text", ["1 x", "1.5 2", "1 2 three"])
    def test_atoms_that_are_not_integers(self, text):
        spec = water_geometry(gi.GeometryCoordinate("bond", "B", text))
        assert any(e.startswith("geometry.bond.B: atom numbers must be integers (got '")
                   for e in errors(spec))
        with pytest.raises(ValueError, match="atom numbers must be integers"):
            gi.toml_text(spec, "w")

    def test_an_unknown_kind(self):
        spec = water_geometry(gi.GeometryCoordinate("torsion", "T", "1 2 3 4"))
        assert any("'torsion' is not a coordinate kind" in e for e in errors(spec))

    def test_the_text_follows_gqteashmds_column_order(self):
        spec = water_geometry(gi.GeometryCoordinate("pyramid", "P", "1 2 3 3"),
                              gi.GeometryCoordinate("angle", "HOH", "2 1 3"),
                              gi.GeometryCoordinate("bond", "B2", "1 3"),
                              gi.GeometryCoordinate("dihedral", "D", "2 1 3 2"),
                              gi.GeometryCoordinate("bond", "B1", "1 2"))
        text = gi.toml_text(spec, "w")
        lines = text[text.index("[geometry]"):].splitlines()
        assert [l.split()[0] for l in lines[1:] if l.strip()] == [
            "bond.B2", "bond.B1", "angle.HOH", "dihedral.D", "pyramid.P"]
        assert text.index("[analysis]") < text.index("[geometry]")
        assert all("#" in l for l in lines[1:] if l.strip())

    def test_the_written_table(self):
        data = tomllib.loads(gi.toml_text(water_geometry(*GEOMETRY_WATER), "w"))
        assert data["geometry"] == {"bond": {"OH1": [1, 2], "OH2": [1, 3]},
                                    "angle": {"HOH": [2, 1, 3]}}

    def test_a_repeated_name_still_gives_valid_toml(self):
        spec = water_geometry(gi.GeometryCoordinate("bond", "OH", "1 2"),
                              gi.GeometryCoordinate("bond", "OH", "1 3"))
        assert tomllib.loads(gi.toml_text(spec, "w"))["geometry"]["bond"] == {"OH": [1, 2]}

    def test_it_reads_back_and_the_round_trip_is_stable(self):
        spec = water_geometry(*GEOMETRY_WATER)
        text = gi.toml_text(spec, "w")
        back = gi.read_toml_text(text)
        assert back.problems == []
        assert back.spec.coordinates == (gi.GeometryCoordinate("bond", "OH1", "1 2"),
                                         gi.GeometryCoordinate("bond", "OH2", "1 3"),
                                         gi.GeometryCoordinate("angle", "HOH", "2 1 3"))
        assert gi.comparable(back.spec) == gi.comparable(spec)
        assert gi.toml_text(back.spec, "w") == text

    def test_comparable_ignores_blank_rows_and_separators(self):
        a = water_geometry(gi.GeometryCoordinate("bond", "B", "1,2"))
        b = water_geometry(gi.GeometryCoordinate("bond", "B", "1 2"),
                           gi.GeometryCoordinate("angle", "", ""))
        assert gi.comparable(a) == gi.comparable(b)

    def test_unknown_keys_and_bad_entries_are_problems(self):
        text = gi.toml_text(shape("w", WATER_CIS), "w") + (
            "\n[geometry]\nbond.CC = [1, 2]\nbond.X = [1, 'a']\nbond.Y = [1.5, 2]\n"
            "bond.Z = 7\ntorsion.T = [1, 2, 3, 4]\nangle.A = [2, 1, 3]\n")
        back = gi.read_toml_text(text)
        problems = " | ".join(back.problems)
        assert "[geometry] torsion is not a gqteashmd 0.5.0 key" in problems
        assert "[geometry.bond] X = [1, 'a'] is not a list of integers; it is left out" in problems
        assert "[geometry.bond] Y = [1.5, 2] is not a list of integers; it is left out" in problems
        assert "[geometry.bond] Z = 7 is not a list of integers; it is left out" in problems
        assert [c.name for c in back.spec.coordinates] == ["CC", "A"]

    def test_a_kind_that_is_not_a_table(self):
        back = gi.read_toml_text("[dynamics]\ntmax_fs = 10\n[geometry]\nbond = 3\n")
        assert "[geometry] bond is not a table of coordinates; it is left out" in back.problems

    def test_an_empty_table_reads_as_no_rows_with_a_problem(self):
        back = gi.read_toml_text("[dynamics]\ntmax_fs = 10\n[geometry]\n")
        assert back.spec.coordinates == ()
        assert ("[geometry] lists no coordinate, which gqteashmd refuses; it is left out"
                in back.problems)

    def test_read_rows_with_a_table_but_no_dynamics_reads_for_the_check(self):
        back = gi.read_toml_text("[geometry]\nbond.CC = [1, 2]\n")
        assert not back.spec.include_dynamics and len(back.spec.coordinates) == 1
