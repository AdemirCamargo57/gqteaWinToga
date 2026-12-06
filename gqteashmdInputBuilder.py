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
import os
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
                      "distro_selection", "command_input", "validate_button",
                      "run_length_selection")
# The [dynamics] run-length choice: which of tmax_fs and n_steps is written (and editable)
RUN_LENGTH_LABELS = {"time": "total time (tmax_fs)", "steps": "number of steps (n_steps)"}
RUN_LENGTH_FIELDS = {"time": "dynamics.tmax_fs", "steps": "dynamics.n_steps"}
TAB_TITLES = tuple(title for title, _ in gk.TABS) + ("Preview", "Help")
PREVIEW_TAB = TAB_TITLES.index("Preview")
DEFAULT_NAME = gk.BY_NAME["project.name"].default
FALLBACK_NAME = "molecule"      # a geometry file name with no ASCII letter or digit
RUNS_DIR = "~/gqteashmd-runs/"
MAX_STATE_SWITCHES = 30
GEOMETRY_HINT = (
    "Atom numbers are 1-based, in the order of the geometry file; separate them by blanks or "
    "commas. bond: 2 atoms, the distance (angstrom). angle: 3 atoms, the angle at the middle atom "
    "(degrees). dihedral: 4 atoms, the signed torsion in (-180, 180] degrees. pyramid: the centre "
    "atom, then its 3 neighbours; the angle of the bond to the first neighbour with the plane of "
    "the centre and the other two. "
    "The averages of dihedrals and pyramids use the absolute value. No rows = no [geometry] "
    "table. [geometry] needs the [dynamics] table: with Dynamics off the rows stay editable so you "
    "can remove them, and the checks report them as an error.")
TRIPLET_NOTE = ("With triplets, gqteashmd's dynamics needs coupling = overlap, "
                "gradient_transformation = none, hopping sharc or none and ekin_correction = "
                "parallel_vel (PySCF 2.14 gives no couplings between two triplets); the other "
                "choices are not offered.")
DISABLED_HINT = " (switch on 'Include the [dynamics] table' to edit it)"
# The keys whose controls are disabled without [dynamics] (refresh_controls), by name and bare key
# (gqteashmd's own wording names some by the bare key, such as 'fit_population = "quantum" ...').
DYNAMICS_ONLY = tuple(k for k in gk.KEYS if k.table in ("dynamics", "analysis"))
LOADED_GEOMETRY_QUESTION = (
    "{name} is the geometry file you loaded. Saving rewrites it as a single-structure XYZ written "
    "by the builder (other structures and its comment line are lost). Choose another File name "
    "(stem) or Output folder to keep it. Replace it?")


def _assign(widget, attr: str, value) -> None:
    """Write a widget property only when it changes (on WinForms every write re-lays out the window)."""
    if getattr(widget, attr, None) != value:
        setattr(widget, attr, value)


def _same_file(a, b) -> bool:
    """Whether two paths name the same file (resolved; case-insensitive on Windows)."""
    return os.path.normcase(str(Path(a).resolve())) == os.path.normcase(str(Path(b).resolve()))


def _file_bytes(path) -> Optional[bytes]:
    try:
        return Path(path).read_bytes()
    except OSError:
        return None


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
        self.geometry_path: Optional[Path] = None      # the structure file the molecule came from
        self.saved: Optional[Tuple[Path, str, str]] = None   # .toml path, .toml and .xyz text
        self.machine: Optional[Tuple[Optional[int], Optional[int]]] = None
        self.pause_switches: Dict[str, object] = {}
        self.state_switches: Dict[str, List[object]] = {name: [] for name in STATE_LISTS}
        self._extra_states: Dict[str, List[str]] = {name: [] for name in STATE_LISTS}
        self._extra_pause: List[str] = []
        self.override_rows: List[SimpleNamespace] = []
        self.geometry_rows: List[SimpleNamespace] = []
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

    def _new_geometry_row(self):
        row = SimpleNamespace(
            kind=toga.Selection(items=list(gk.GEOMETRY_KINDS), style=Pack(width=110),
                                on_change=self.on_field_change),
            name=toga.TextInput(placeholder="name", style=Pack(width=150),
                                on_change=self.on_field_change),
            atoms=toga.TextInput(placeholder="atom numbers, e.g. 3 1 2 5",
                                 style=Pack(flex=1), on_change=self.on_field_change))
        row.box = self._row(row.kind, self._label(" name:", 60), row.name,
                            self._label(" atoms:", 60), row.atoms)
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
                common += [self._row(self.dynamics_switch), self.triplet_note_label,
                           self._field("run length:", self.run_length_selection,
                                       "give the length as a total time or as a number of steps "
                                       "of dt_fs (n_steps needs gqteashmd 0.4.0)")]
            if table == "molecule":
                self.molecule_label = toga.Label("", style=Pack(margin=(6, 0, 4, 0), flex=1))
                common.append(self._row(self._label("geometry:"), self.molecule_label,
                                        toga.Button("Load geometry...", on_press=self.load_geometry,
                                                    style=Pack(width=140, margin_left=6))))
            for k in keys:
                row = self._rows_for(k, f"{k.name}:" if k.advanced else f"{k.key}:")
                if row is not None:
                    (advanced if k.advanced else common).append(row)
        if tables[0] == "analysis":
            common += self._geometry_section()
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

    def _geometry_section(self):
        self.geometry_box = toga.Box(style=Pack(direction=COLUMN))
        buttons = self._row(toga.Button("Add row", on_press=self.add_geometry_row,
                                        style=Pack(width=100)),
                            toga.Button("Remove row", on_press=self.remove_geometry_row,
                                        style=Pack(width=110, margin_left=6)))
        return [self._heading("[geometry] coordinates (geometry analysis)"),
                self._hint(GEOMETRY_HINT), self.geometry_box, buttons]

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
        self.run_length_selection = toga.Selection(items=list(RUN_LENGTH_LABELS.values()),
                                                   value=RUN_LENGTH_LABELS["time"],
                                                   style=Pack(width=260),
                                                   on_change=self.on_field_change)
        panels = [self._build_tab(tables) for _, tables in gk.TABS]
        self.preview_output = toga.MultilineTextInput(readonly=True,
                                                      style=Pack(flex=2, font_family="monospace"))
        self.messages_output = toga.MultilineTextInput(readonly=True,
                                                       style=Pack(flex=1, font_family="monospace"))
        preview = toga.Box(children=[self.preview_output, self.messages_output],
                           style=Pack(direction=COLUMN, margin=10, flex=1))
        help_box = toga.MultilineTextInput(readonly=True, style=Pack(flex=1), value=HelpGqteaWin.help_gqteashmd_input)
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

    @staticmethod
    def _above(state: str, singlets: int) -> bool:
        """S<n> with n >= singlets (S0..S<singlets-1> exist)."""
        match = gi.STATE_LABEL.match(state)
        return bool(match) and int(match.group(1)) >= singlets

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

    def _set_geometry_rows(self, coordinates: Sequence[gi.GeometryCoordinate]) -> None:
        self.geometry_box.clear()
        self.geometry_rows = []
        for coordinate in coordinates:
            row = self._new_geometry_row()
            for key in ("kind", "name", "atoms"):
                _assign(getattr(row, key), "value", getattr(coordinate, key))
            self.geometry_rows.append(row)
            self.geometry_box.add(row.box)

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
            molecule=self.molecule, run_length=self._run_length(),
            coordinates=tuple(gi.GeometryCoordinate(row.kind.value or "bond",
                                                    (row.name.value or "").strip(),
                                                    (row.atoms.value or "").strip())
                              for row in self.geometry_rows))

    def _run_length(self) -> str:
        """The run length the choice names ("time" when unset)."""
        value = self.run_length_selection.value
        return next((key for key, label in RUN_LENGTH_LABELS.items() if label == value), "time")

    def load(self, spec: gi.GqteashmdJobSpec) -> List[str]:
        """Put a spec into the widgets; returns the notes of the values the window changed
        (a choice it does not offer with these settings, see refresh_controls)."""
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
            self._set_geometry_rows(spec.coordinates)
            _assign(self.dynamics_switch, "value", spec.include_dynamics)
            _assign(self.run_length_selection, "value", RUN_LENGTH_LABELS[spec.run_length])
            self.molecule = spec.molecule
            self._last_name = spec.value("project.name")
        finally:
            self._syncing = False
        return self.refresh()

    # --- live updates ---------------------------------------------------------
    def on_field_change(self, widget):
        if self._syncing:
            return
        if widget is getattr(self, widget_attr("electronic.singlets"), None):
            self._syncing = True
            try:
                n = self._n_excited(widget.value)
                singlets = gi.int_or_none(widget.value)
                for name in STATE_LISTS:
                    checked = self._checked(name)
                    if singlets is not None:
                        # The count is typed: states above it go (spec 2.2). While it does not
                        # parse they stay as hidden extras, so a retyped count keeps them.
                        checked = tuple(s for s in checked if not self._above(s, singlets))
                    self._set_state_switches(name, n, checked)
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
            # fssh and parallel_nac use the NAC vectors, which only coupling = nacdr provides
            # (read after its own restriction above, which may have changed it)
            nac_vectors = getattr(self, widget_attr("dynamics.coupling")).value == "nacdr"
            notes += self._restrict("dynamics.hopping", gk.BY_NAME["dynamics.hopping"].choices
                                    if nac_vectors and not spin_orbit else ("sharc", "none"))
            notes += self._restrict("dynamics.ekin_correction",
                                    gk.BY_NAME["dynamics.ekin_correction"].choices
                                    if nac_vectors and not spin_orbit else ("parallel_vel",))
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
            for run_length, name in RUN_LENGTH_FIELDS.items():  # only the chosen one is written
                enabled[widget_attr(name)] = dynamics and spec.run_length == run_length
            enabled["run_length_selection"] = dynamics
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

    def refresh(self) -> List[str]:
        notes = self.refresh_controls()
        _assign(self.molecule_label, "text", self._molecule_text())
        checked = gi.check(self.collect(), machine=self.machine or (None, None))
        if notes:
            self._status("; ".join(notes))
        else:
            self._status("Ready to save." if checked.ok else
                         f"{len(checked.errors)} problem(s) to fix; Preview lists them.")
        return notes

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

    # --- [geometry] coordinates ---------------------------------------------------
    def add_geometry_row(self, widget):
        row = self._new_geometry_row()
        self.geometry_rows.append(row)
        self.geometry_box.add(row.box)
        self.refresh()

    def remove_geometry_row(self, widget):
        if self.geometry_rows:
            row = self.geometry_rows.pop()
            self.geometry_box.remove(row.box)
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
        self.geometry_path = path.resolve()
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
            # ASCII only: project.name and the file name allow letters, digits and _ . -
            name = "".join(ch if (ch.isascii() and ch.isalnum()) or ch in "._-" else "_"
                           for ch in path.stem)
            if not any(ch.isalnum() for ch in name):
                name = FALLBACK_NAME
            self._syncing = True
            try:
                _assign(name_widget, "value", name)
            finally:
                self._syncing = False
            self._follow_name(name)
        self.refresh()
        self._status(f"Geometry loaded from {path.name}: {molecule.formula}, "
                     f"{len(molecule.atoms)} atoms.")
        return notes

    def apply_input_file(self, path) -> List[str]:
        """Open input...: a .toml into the form; returns the reader's problems."""
        path = Path(path)
        reopened = gi.read_toml_file(path)
        problems = reopened.problems + self.load(reopened.spec)
        self.geometry_path = ((path.parent / reopened.geometry).resolve()
                              if reopened.spec.molecule is not None else None)
        self._syncing = True
        try:
            _assign(self.output_dir_input, "value", str(path.resolve().parent))
            _assign(self.stem_input, "value", path.stem)
        finally:
            self._syncing = False
        self.saved = None
        _assign(self.messages_output, "value",
                "\n".join(f"NOTE: {p}" for p in problems) or "Read without notes.")
        self._status(f"{path.name} read into the form"
                     + (f" with {len(problems)} note(s)." if problems else "."))
        return problems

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
    def _error_lines(spec: gi.GqteashmdJobSpec, errors: Sequence[str]) -> str:
        """The errors for a dialog, one '- ' line each; without [dynamics] an error that names a
        key whose control is disabled says how to edit it (check() keeps gqteashmd's wording)."""
        def hidden(error: str) -> bool:
            return not spec.include_dynamics and any(
                k.name in error or error.startswith(f"{k.key} ") for k in DYNAMICS_ONLY)
        return "\n".join(f"- {e}{DISABLED_HINT if hidden(e) else ''}" for e in errors)

    @staticmethod
    def _warnings_text(checked: gi.Checked) -> str:
        return "\n".join(f"WARNING: {w}" for w in checked.warnings) if checked.warnings else \
            "No warnings."

    async def _unexpected(self, action: str, exc: Exception) -> None:
        """A handler's last resort: nothing escapes silently and the status line is not left
        on a stale 'Running...'."""
        self._status(f"{action} failed: {exc}")
        await self._show_error(f"{action} Error", f"{type(exc).__name__}: {exc}")

    async def preview(self, widget):
        try:
            await self._preview()
        except Exception as exc:
            await self._unexpected("Preview", exc)

    async def save_input(self, widget) -> bool:
        try:
            return await self._save_input()
        except Exception as exc:
            await self._unexpected("Save", exc)
            return False

    async def validate_with_gqteashmd(self, widget):
        try:
            await self._validate_with_gqteashmd(widget)
        except Exception as exc:
            await self._unexpected("Validate", exc)

    async def _preview(self):
        spec = self.collect()
        checked = gi.check(spec, machine=self.machine or (None, None))
        if not checked.ok:
            await self._show_error("Input Error", self._error_lines(spec, checked.errors))
            return
        stem = self._stem(spec)
        self.preview_output.value = gi.toml_text(spec, stem)
        self.messages_output.value = self._warnings_text(checked)
        self.tabs.current_tab = PREVIEW_TAB
        self._status(f"Preview of {stem}.toml (not saved yet).")

    async def _save_input(self) -> bool:
        spec = self.collect()
        checked = gi.check(spec, machine=self.machine or (None, None))
        if not checked.ok:
            await self._show_error("Input Error", self._error_lines(spec, checked.errors))
            return False
        stem = self._stem(spec)
        try:
            toml_path, xyz_path = gi.output_paths(self.output_dir_input.value, stem)
        except ValueError as exc:
            await self._show_error("Save Error", str(exc))
            return False
        write_xyz = True
        existing = [toml_path.name] if toml_path.exists() else []
        if self.geometry_path is not None and _same_file(xyz_path, self.geometry_path):
            # Save would write onto the geometry file the user loaded.
            if _file_bytes(xyz_path) == gi.geometry_text(spec.molecule, stem).encode("utf-8"):
                write_xyz = False
            elif not await self._confirm("Replace the Loaded Geometry?",
                                         LOADED_GEOMETRY_QUESTION.format(name=xyz_path.name)):
                return False
        elif xyz_path.exists():
            existing.append(xyz_path.name)
        if existing:
            files = (f"{existing[0]} already exists" if len(existing) == 1 else
                     f"{', '.join(existing)} already exist")
            if not await self._confirm("Replace Files?", f"{files} in {toml_path.parent}. Replace "
                                                         f"{'it' if len(existing) == 1 else 'them'}?"):
                return False
        try:
            toml_path, xyz_path, text = gi.write_files(spec, toml_path.parent, stem,
                                                       write_xyz=write_xyz)
        except ValueError as exc:
            await self._show_error("Write Error", str(exc))
            return False
        self.saved = (toml_path, text, gi.geometry_text(spec.molecule, toml_path.stem))
        self.preview_output.value = text
        self.messages_output.value = "\n".join(["Written:", f"  {toml_path}", f"  {xyz_path}", "",
                                                gi.next_steps(toml_path), "",
                                                self._warnings_text(checked)])
        self.tabs.current_tab = PREVIEW_TAB
        self._status(f"Saved {toml_path.name} and {xyz_path.name}.")
        return True

    def _target(self) -> Tuple[Path, str, str]:
        """What Save would write now: the .toml path, its text and the .xyz text (ValueError
        when the folder, the stem or a value is not usable)."""
        spec = self.collect()
        toml_path, _ = gi.output_paths(self.output_dir_input.value, self._stem(spec))
        if spec.molecule is None:
            raise ValueError("no geometry")
        return (toml_path, gi.toml_text(spec, toml_path.stem),
                gi.geometry_text(spec.molecule, toml_path.stem))

    def _unsaved(self) -> bool:
        """Whether the form differs from the last save: the .toml text, the .xyz text or the
        .toml path (the folder and the stem)."""
        if self.saved is None:
            return True
        try:
            toml_path, text, xyz = self._target()
        except ValueError:
            return True
        return not (_same_file(toml_path, self.saved[0]) and (text, xyz) == self.saved[1:])

    async def _validate_with_gqteashmd(self, widget):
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
