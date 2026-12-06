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
    for attr in ("states_box", "fit_states_box", "overrides_box", "geometry_box", "casscf_slot"):
        setattr(ui, attr, StubBox())
    ui.pause_switches = {s: stub(text=s, value=False) for s in gk.STAGE_NAMES}
    ui._new_switch = lambda text: stub(text=text, value=False)
    ui._new_override_row = lambda: SimpleNamespace(
        box=stub(), stage=stub(value="prepare"), max_parallel_tasks=stub(value=""),
        threads_per_task=stub(value=""), memory_mb_per_task=stub(value=""))
    ui._new_geometry_row = lambda: SimpleNamespace(
        box=stub(), kind=stub(value="bond"), name=stub(value=""), atoms=stub(value=""))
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

    def test_nac_based_choices_need_nacdr_coupling(self, tmp_path):
        ui = make_ui(tmp_path)  # tda: overlap is the only coupling
        assert ui.w_dynamics_hopping.items == ["sharc", "none"]
        assert ui.w_dynamics_ekin_correction.items == ["parallel_vel"]
        change(ui, "electronic.method", "casscf")
        assert ui.w_dynamics_hopping.items == ["sharc", "none"]  # still overlap
        change(ui, "dynamics.coupling", "nacdr")
        assert ui.w_dynamics_hopping.items == ["sharc", "fssh", "none"]
        assert ui.w_dynamics_ekin_correction.items == ["parallel_vel", "parallel_nac"]
        change(ui, "dynamics.hopping", "fssh")
        change(ui, "dynamics.ekin_correction", "parallel_nac")
        assert ui.w_dynamics_hopping.value == "fssh"
        change(ui, "dynamics.coupling", "overlap")
        assert ui.w_dynamics_hopping.value == "sharc"
        assert ui.w_dynamics_ekin_correction.value == "parallel_vel"
        assert "dynamics.hopping set to sharc" in ui.status_label.text
        assert not any("nacdr" in e for e in gi.check(ui.collect(), machine=(None, None)).errors)

    def test_an_fssh_input_with_nacdr_loads_unchanged(self, tmp_path):
        ui = make_ui(tmp_path)
        spec = gi.changed(SHAPES["ethylene_casscf_dynamics"],
                          {"dynamics.hopping": "fssh", "dynamics.ekin_correction": "parallel_nac"})
        assert ui.load(spec) == []
        assert ui.w_dynamics_hopping.value == "fssh"
        assert ui.w_dynamics_ekin_correction.value == "parallel_nac"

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

    def test_the_run_length_choice_enables_one_field(self, tmp_path):
        ui = make_ui(tmp_path)
        assert ui.run_length_selection.value == gb.RUN_LENGTH_LABELS["time"]
        assert ui.w_dynamics_tmax_fs.enabled is True and ui.w_dynamics_n_steps.enabled is False
        change(ui, "run_length_selection", gb.RUN_LENGTH_LABELS["steps"])
        assert ui.w_dynamics_tmax_fs.enabled is False and ui.w_dynamics_n_steps.enabled is True
        assert ui.collect().run_length == "steps"
        change(ui, "dynamics_switch", False)
        assert ui.w_dynamics_tmax_fs.enabled is False and ui.w_dynamics_n_steps.enabled is False
        assert ui.run_length_selection.enabled is False

    def test_loading_an_n_steps_spec_selects_steps(self, tmp_path):
        ui = make_ui(tmp_path)
        ui.load(SHAPES["water_cis_n_steps"])
        assert ui.run_length_selection.value == gb.RUN_LENGTH_LABELS["steps"]
        assert ui.w_dynamics_n_steps.enabled is True and ui.w_dynamics_tmax_fs.enabled is False
        assert ui.collect().run_length == "steps"

    def test_singlets_rebuild_the_state_switches(self, tmp_path):
        ui = make_ui(tmp_path)
        change(ui, "electronic.singlets", "4")
        assert [s.text for s in ui.states_box.children] == ["S1", "S2", "S3"]
        ui.state_switches["selection.states"][1].value = True
        change(ui, "electronic.singlets", "3")
        assert [s.text for s in ui.states_box.children] == ["S1", "S2"]
        assert ui.collect().states == ("S2",)

    def test_lowering_singlets_drops_the_states_above_it(self, tmp_path):
        ui = make_ui(tmp_path)
        ui.molecule = WATER
        change(ui, "electronic.singlets", "4")
        for name in gb.STATE_LISTS:
            ui.state_switches[name][2].value = True          # S3
        change(ui, "electronic.singlets", "3")
        assert ui.collect().states == () and ui.collect().fit_states == ()
        assert not any("S3" in e for e in gi.check(ui.collect(), machine=(None, None)).errors)
        change(ui, "electronic.singlets", "4")
        assert ui.collect().states == ()                      # gone for good

    def test_a_state_survives_while_singlets_is_being_typed(self, tmp_path):
        ui = make_ui(tmp_path)
        change(ui, "electronic.singlets", "4")
        for name in gb.STATE_LISTS:
            ui.state_switches[name][2].value = True
        change(ui, "electronic.singlets", "")                 # being retyped
        assert ui.collect().states == ("S3",)
        change(ui, "electronic.singlets", "4")
        assert ui.collect().states == ("S3",) and ui.collect().fit_states == ("S3",)
        assert ui.state_switches["selection.states"][2].value is True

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


class TestGeometryRows:
    """The Analysis tab's [geometry] rows (kind, name, atoms), built like the stage overrides."""

    def fill(self, ui, kind, name, atoms):
        ui.add_geometry_row(None)
        row = ui.geometry_rows[-1]
        row.kind.value, row.name.value, row.atoms.value = kind, name, atoms
        ui.on_field_change(row.atoms)

    def test_no_rows_by_default(self, tmp_path):
        ui = make_ui(tmp_path)
        assert ui.collect().coordinates == () and ui.geometry_rows == []
        assert "[geometry]" not in gi.toml_text(ui.collect(), "w")

    def test_add_and_remove_rows(self, tmp_path):
        ui = make_ui(tmp_path)
        self.fill(ui, "bond", "OH1", "1 2")
        self.fill(ui, "angle", "HOH", "2, 1, 3")
        assert ui.collect().coordinates == (gi.GeometryCoordinate("bond", "OH1", "1 2"),
                                            gi.GeometryCoordinate("angle", "HOH", "2, 1, 3"))
        assert len(ui.geometry_box.children) == 2
        ui.remove_geometry_row(None)
        assert ui.collect().coordinates == (gi.GeometryCoordinate("bond", "OH1", "1 2"),)
        ui.remove_geometry_row(None)
        ui.remove_geometry_row(None)             # nothing left: no error
        assert ui.collect().coordinates == () and ui.geometry_box.children == []

    def test_a_row_with_a_problem_shows_in_the_status(self, tmp_path):
        ui = make_ui(tmp_path)
        ui.molecule = WATER
        self.fill(ui, "bond", "B", "1 9")
        assert "problem" in ui.status_label.text
        assert any("atom 9 does not exist" in e
                   for e in gi.check(ui.collect(), machine=(None, None)).errors)
        ui.geometry_rows[0].atoms.value = "1 2"
        ui.on_field_change(ui.geometry_rows[0].atoms)
        assert ui.status_label.text == "Ready to save."

    def test_load_puts_the_rows_into_the_window(self, tmp_path):
        ui = make_ui(tmp_path)
        spec = gi.changed(SHAPES["water_geometry"])
        ui.load(spec)
        assert [(r.kind.value, r.name.value, r.atoms.value) for r in ui.geometry_rows] == [
            (c.kind, c.name, c.atoms) for c in spec.coordinates]
        assert len(ui.geometry_box.children) == len(spec.coordinates)
        ui.load(gi.defaults(cores=8))
        assert ui.geometry_rows == [] and ui.geometry_box.children == []

    def test_open_then_save_gives_the_same_file(self, tmp_path):
        ui = make_ui(tmp_path)
        ui.load(SHAPES["water_geometry"])
        ui.stem_input.value = "water"
        toml_path, _, text = gi.write_files(ui.collect(), tmp_path, "water")
        again = make_ui(tmp_path)
        again.apply_input_file(toml_path)
        assert [(r.kind.value, r.name.value, r.atoms.value) for r in again.geometry_rows] == [
            ("bond", "OH1", "1 2"), ("bond", "OH2", "1 3"), ("angle", "HOH", "2 1 3")]
        assert gi.toml_text(again.collect(), "water") == text

    def test_a_geometry_table_without_dynamics_is_flagged(self, tmp_path):
        ui = make_ui(tmp_path)
        ui.molecule = WATER
        self.fill(ui, "bond", "B", "1 2")
        change(ui, "dynamics_switch", False)
        assert any("needs a [dynamics] table" in e
                   for e in gi.check(ui.collect(), machine=(None, None)).errors)
        assert "problem" in ui.status_label.text


class TestGeometryWithoutDynamics:
    def test_rows_stay_editable_and_nothing_is_disabled(self, tmp_path):
        ui = make_ui(tmp_path)
        ui.molecule = WATER
        ui.add_geometry_row(None)
        ui.geometry_rows[0].atoms.value = "1 2"
        change(ui, "dynamics_switch", False)
        row = ui.geometry_rows[0]
        assert row.kind.enabled and row.name.enabled and row.atoms.enabled
        ui.remove_geometry_row(None)                       # removing still works
        assert ui.geometry_rows == [] and ui.geometry_box.children == []
        assert "[geometry] needs the [dynamics] table" in gb.GEOMETRY_HINT
        assert "stay editable" in gb.GEOMETRY_HINT

    def test_a_geometry_error_never_gets_the_disabled_hint(self):
        spec = gi.changed(gi.defaults(cores=8), molecule=WATER, include_dynamics=False,
                          coordinates=(gi.GeometryCoordinate("bond", "B", "1 2"),))
        errors = gi.check(spec, machine=(None, None)).errors
        assert any("[geometry] needs a [dynamics] table" in e for e in errors)
        text = gb.GqteashmdInputBuilderUI._error_lines(spec, errors)
        assert gb.DISABLED_HINT not in text and "[geometry] needs a [dynamics] table" in text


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

    @pytest.mark.parametrize("file_name, name", [("água.xyz", "_gua"), ("ăâ.xyz", "molecule"),
                                                 ("my water.xyz", "my_water")])
    def test_the_name_from_a_file_name_is_ascii(self, tmp_path, file_name, name):
        ui = make_ui(tmp_path)
        source = tmp_path / file_name
        source.write_text(gi.xyz_text(WATER, "w"), encoding="utf-8")
        ui.apply_geometry_file(source)
        assert ui.w_project_name.value == name and ui.stem_input.value == name
        assert gi.NAME_PATTERN.match(ui.w_project_name.value)
        assert not any("project.name" in e for e in gi.check(ui.collect(), machine=(None, None)).errors)

    def test_preview_errors_go_to_a_dialog(self, tmp_path):
        ui = make_ui(tmp_path)
        asyncio.run(ui.preview(None))
        assert ui.dialogs[0][0] == "Input Error" and "Load a geometry" in ui.dialogs[0][1]

    def test_an_error_behind_a_disabled_control_says_how_to_edit_it(self, tmp_path):
        ui = make_ui(tmp_path)
        ui.load(SHAPES["pause_after"])
        change(ui, "analysis.n_bootstrap", "50")
        change(ui, "dynamics_switch", False)
        assert ui.w_analysis_n_bootstrap.enabled is False
        message = "analysis.n_bootstrap = 50 must be >= 100"
        assert message in gi.check(ui.collect(), machine=(None, None)).errors   # check()'s wording
        asyncio.run(ui.preview(None))
        asyncio.run(ui.save_input(None))
        line = f"- {message}{gb.DISABLED_HINT}"
        assert [d[1] for d in ui.dialogs] == [line, line]
        assert gb.DISABLED_HINT == " (switch on 'Include the [dynamics] table' to edit it)"
        change(ui, "dynamics_switch", True)
        asyncio.run(ui.preview(None))
        assert ui.dialogs[-1][1] == f"- {message}"

    def test_preview_fills_the_preview_tab(self, tmp_path):
        ui = make_ui(tmp_path)
        ui.load(SHAPES["pause_after"])
        asyncio.run(ui.preview(None))
        assert ui.preview_output.value.startswith("# gqteashmd 0.5.0 input")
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

    def test_the_replace_question_names_one_or_two_files(self, tmp_path):
        ui = make_ui(tmp_path)
        ui.load(SHAPES["pause_after"])
        ui.stem_input.value = "water"
        (tmp_path / "water.toml").write_text("mine")
        ui.answers = [False]
        asyncio.run(ui.save_input(None))
        assert ui.dialogs[-1] == ("Replace Files?", f"water.toml already exists in {tmp_path}. "
                                                    "Replace it?")
        (tmp_path / "water.xyz").write_text("mine")
        ui.answers = [False]
        asyncio.run(ui.save_input(None))
        assert ui.dialogs[-1] == ("Replace Files?", f"water.toml, water.xyz already exist in "
                                                    f"{tmp_path}. Replace them?")

    TWO_FRAMES = ("3\nframe one\nO 0 0 0.1173\nH 0 0.7572 -0.4692\nH 0 -0.7572 -0.4692\n"
                  "3\nframe two\nO 0 0 0.2\nH 0 0.7572 -0.4692\nH 0 -0.7572 -0.4692\n")

    def _loaded(self, tmp_path, file_name, text):
        source = tmp_path / file_name
        source.write_bytes(text.encode("utf-8"))
        ui = make_ui(tmp_path)
        ui.load(SHAPES["pause_after"])
        ui.apply_geometry_file(source)
        ui.stem_input.value = "water"
        return ui, source

    def test_save_asks_before_rewriting_the_loaded_geometry_file(self, tmp_path):
        ui, source = self._loaded(tmp_path, "water.xyz", self.TWO_FRAMES)
        ui.answers = [False]
        assert asyncio.run(ui.save_input(None)) is False
        assert ui.dialogs == [("Replace the Loaded Geometry?", gb.LOADED_GEOMETRY_QUESTION.format(
            name="water.xyz"))]
        assert "water.xyz is the geometry file you loaded" in ui.dialogs[0][1]
        assert source.read_bytes() == self.TWO_FRAMES.encode("utf-8")
        assert not (tmp_path / "water.toml").exists()
        ui.answers = [True]
        assert asyncio.run(ui.save_input(None)) is True
        assert source.read_text(encoding="utf-8") == gi.geometry_text(WATER, "water")

    @pytest.mark.skipif(sys.platform != "win32", reason="Windows file names ignore case")
    def test_the_loaded_geometry_is_recognised_whatever_its_case(self, tmp_path):
        ui, source = self._loaded(tmp_path, "Water.xyz", self.TWO_FRAMES)
        ui.answers = [False]
        assert asyncio.run(ui.save_input(None)) is False
        assert ui.dialogs[0][0] == "Replace the Loaded Geometry?"
        assert source.read_bytes() == self.TWO_FRAMES.encode("utf-8")

    def test_an_identical_loaded_geometry_is_not_rewritten(self, tmp_path):
        import os
        ui, source = self._loaded(tmp_path, "water.xyz", gi.geometry_text(WATER, "water"))
        os.utime(source, ns=(10**18, 10**18))
        assert asyncio.run(ui.save_input(None)) is True
        assert ui.dialogs == [] and source.stat().st_mtime_ns == 10**18
        assert (tmp_path / "water.toml").is_file()

    def test_saving_a_reopened_input_leaves_its_geometry_file_alone(self, tmp_path):
        gi.write_files(SHAPES["h2cs_soc_dynamics"], tmp_path, "h2cs")
        ui = make_ui(tmp_path)
        ui.apply_input_file(tmp_path / "h2cs.toml")
        assert asyncio.run(ui.save_input(None)) is True
        assert ui.dialogs == [("Replace Files?", f"h2cs.toml already exists in {tmp_path}. "
                                                 "Replace it?")]

    def test_open_input_restores_the_form(self, tmp_path):
        gi.write_files(SHAPES["h2cs_soc_dynamics"], tmp_path, "h2cs")
        ui = make_ui(tmp_path)
        problems = ui.apply_input_file(tmp_path / "h2cs.toml")
        assert problems == []
        assert gi.comparable(ui.collect()) == gi.comparable(SHAPES["h2cs_soc_dynamics"])
        assert ui.stem_input.value == "h2cs" and ui.molecule.formula == "SCH2"

    def test_open_input_lists_the_values_the_window_changes(self, tmp_path):
        """The final review's probe 3d: nacdr with tda and a quantum fit with the censored
        estimator are not offered; reopening says so instead of changing them silently."""
        spec = gi.changed(SHAPES["water_cis_no_dynamics"], include_dynamics=True)
        text = gi.toml_text(spec, "r").replace('fit_population = "classical"',
                                               'fit_population = "quantum"')
        text = text.replace('coupling = "overlap"', 'coupling = "nacdr"')
        (tmp_path / "r.toml").write_text(text, encoding="utf-8", newline="\n")
        (tmp_path / "r.xyz").write_text(gi.xyz_text(WATER, "r"), encoding="utf-8", newline="\n")
        ui = make_ui(tmp_path)
        problems = ui.apply_input_file(tmp_path / "r.toml")
        assert ui.w_dynamics_coupling.value == "overlap"
        assert ui.w_analysis_fit_population.value == "classical"
        assert "dynamics.coupling set to overlap (nacdr is not available here)" in problems
        assert "analysis.fit_population set to classical (quantum is not available here)" in problems
        assert len(problems) == 2 and "with 2 note(s)" in ui.status_label.text
        assert "NOTE: dynamics.coupling set to overlap" in ui.messages_output.value
        ui.answers = []
        ui.window = SimpleNamespace(dialog=None)

        async def pick(dialog):
            return tmp_path / "r.toml"
        ui.window.dialog = pick
        asyncio.run(ui.open_input(None))
        assert ui.dialogs[-1][0] == "Read with Notes"
        assert "- dynamics.coupling set to overlap (nacdr is not available here)" in ui.dialogs[-1][1]

    def test_invalid_reopened_list_entries_are_listed_and_leave_save_possible(self, tmp_path):
        gi.write_files(SHAPES["pause_after"], tmp_path, "bad")
        path = tmp_path / "bad.toml"
        text = path.read_text(encoding="utf-8").replace(
            'pause_after = ["selection", "dynamics"]', 'pause_after = ["selektion"]')
        text = text.replace("[selection]\n", '[selection]\nstates = ["S0", "T1"]\n')
        path.write_text(text, encoding="utf-8", newline="\n")
        ui = make_ui(tmp_path)
        problems = ui.apply_input_file(path)
        assert [p.split(":")[1].split("'")[1] for p in problems] == ["selektion", "S0", "T1"]
        assert all(p.endswith("it is left out") for p in problems)
        assert gi.check(ui.collect(), machine=(None, None)).errors == []
        ui.stem_input.value = "fixed"
        assert asyncio.run(ui.save_input(None)) is True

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

    def test_unsaved_sees_the_toml_the_geometry_the_folder_and_the_stem(self, tmp_path):
        ui = make_ui(tmp_path)
        ui.load(SHAPES["pause_after"])
        ui.stem_input.value = "water"
        asyncio.run(ui.save_input(None))
        assert ui._unsaved() is False
        moved = gi.Molecule(((("O", 0.0, 0.0, 0.2),) + WATER.atoms[1:]), "moved.xyz")
        ui.molecule = moved
        assert ui._unsaved() is True                       # the geometry changed
        ui.molecule = WATER
        assert ui._unsaved() is False
        other = tmp_path / "other"
        other.mkdir()
        ui.output_dir_input.value = str(other)
        assert ui._unsaved() is True                       # the folder changed
        ui.output_dir_input.value = str(tmp_path)
        ui.stem_input.value = "water2"
        assert ui._unsaved() is True                       # the stem changed
        ui.stem_input.value = "water"
        change(ui, "dynamics.dt_fs", "0.25")
        assert ui._unsaved() is True                       # the TOML text changed

    def test_validate_offers_to_save_a_changed_geometry_first(self, tmp_path, monkeypatch):
        ui = make_ui(tmp_path)
        ui.load(SHAPES["pause_after"])
        ui.stem_input.value = "water"
        asyncio.run(ui.save_input(None))
        ui.molecule = gi.Molecule(((("O", 0.0, 0.0, 0.2),) + WATER.atoms[1:]), "moved.xyz")
        monkeypatch.setattr(gi, "wsl_executable", lambda: "wsl.exe")
        monkeypatch.setattr(gi, "run_validate", lambda *a: pytest.fail("validated a stale file"))
        ui.answers = [False]
        asyncio.run(ui.validate_with_gqteashmd(None))
        assert ui.dialogs[-1][0] == "Save First?"

    @staticmethod
    def _boom(*args, **kwargs):
        raise RuntimeError("boom")

    def test_an_unexpected_error_in_preview_is_shown(self, tmp_path, monkeypatch):
        ui = make_ui(tmp_path)
        ui.load(SHAPES["pause_after"])
        monkeypatch.setattr(gi, "toml_text", self._boom)
        asyncio.run(ui.preview(None))
        assert ui.dialogs == [("Preview Error", "RuntimeError: boom")]
        assert ui.status_label.text == "Preview failed: boom"

    def test_an_unexpected_error_in_save_is_shown(self, tmp_path, monkeypatch):
        ui = make_ui(tmp_path)
        ui.load(SHAPES["pause_after"])
        monkeypatch.setattr(gi, "write_files", self._boom)
        assert asyncio.run(ui.save_input(None)) is False
        assert ui.dialogs == [("Save Error", "RuntimeError: boom")]
        assert ui.status_label.text == "Save failed: boom" and ui.saved is None

    def test_an_unexpected_error_in_validate_is_shown(self, tmp_path, monkeypatch):
        ui = make_ui(tmp_path)
        ui.load(SHAPES["pause_after"])
        asyncio.run(ui.save_input(None))
        monkeypatch.setattr(gi, "wsl_executable", lambda: "wsl.exe")
        monkeypatch.setattr(gi, "run_validate", self._boom)
        asyncio.run(ui.validate_with_gqteashmd(None))
        assert ui.dialogs == [("Validate Error", "RuntimeError: boom")]
        assert ui.status_label.text == "Validate failed: boom"
        assert ui.validate_button.enabled is True

    def test_validate_without_wsl(self, tmp_path, monkeypatch):
        ui = make_ui(tmp_path)
        monkeypatch.setattr(gi, "wsl_executable", lambda: None)
        asyncio.run(ui.validate_with_gqteashmd(None))
        assert ui.dialogs[0][0] == "WSL Not Found"


def test_the_window_imports_toga():
    code = "import sys, gqteashmdInputBuilder; print('toga' in sys.modules)"
    done = subprocess.run([sys.executable, "-c", code], cwd=SRC, capture_output=True, text=True)
    assert done.stdout.strip() == "True", done.stderr


def test_the_help_text_names_the_buttons_and_the_rules():
    from help import HelpGqteaWin
    text = HelpGqteaWin.help_gqteashmd_input
    for phrase in ("GQTEASHMD INPUT BUILDER", "Load geometry", "Open input", "Preview", "Save",
                   "Validate with gqteashmd", "~/gqteashmd-runs", "gqteashmd validate"):
        assert phrase in text, phrase


def test_the_help_text_explains_the_geometry_rows():
    from help import HelpGqteaWin
    text = " ".join(HelpGqteaWin.help_gqteashmd_input.split())
    for phrase in ("Geometry analysis (Analysis tab)", "[geometry]", "bond", "angle", "dihedral",
                   "pyramid", "Atom numbers are 1-based", "absolute value",
                   "needs gqteashmd 0.5.0", "Add row"):
        assert phrase in text, phrase


def test_the_help_text_explains_the_dynamics_switch_and_the_wsl_fields():
    from help import HelpGqteaWin
    text = " ".join(HelpGqteaWin.help_gqteashmd_input.split())
    for phrase in ("Include the [dynamics] table", "no [dynamics] table is written",
                   "WSL distribution", "gqteashmd command", "gqteashmd-0.5.0",
                   "the checks catch the rest", "total_cores and total_memory_mb"):
        assert phrase in text, phrase
    assert "offers only the combinations" not in text
