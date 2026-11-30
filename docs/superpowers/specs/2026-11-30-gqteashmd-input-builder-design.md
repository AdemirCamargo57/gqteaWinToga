# gqteashmd Input Builder

> **Erratum (implementation, plan rulings PR1-PR6):** Save uses the Gaussian builder's *File name (stem)* and *Output folder* fields instead of a save dialog (PR1); Preview fills a Preview tab instead of a separate window (PR2); with `[dynamics]` left out the dynamics and analysis controls are disabled one by one, not the tabs (PR3); the path conversion is `linux_path`, not `wslpath` (PR4); the machine warning compares `total_cores` and `total_memory_mb` with this PC (PR5); the dev-time scripts use the clean gqteashmd 0.2.0 environment `~/release_check/0.2.0/env` (PR6). The project-directory OneDrive rule matches gqteashmd's preflight exactly (a path component equal to `OneDrive` or starting with `OneDrive - `, case-insensitive), not any component starting with "onedrive" (fix `5022414`, found in the Task 3 review). Final review fixes: Save asks a specific question before rewriting the geometry file the user loaded and leaves an identical one alone (F1); Open input lists the values the window changes (F2); invalid reopened list entries are left out with a problem each (F3); lowering `singlets` drops the selected states above it (F4); the WSL check passes the path to bash as its own argument through `wsl --exec` (F5); a missing conda environment gets a hint naming it (F6); Preview, Save and Validate show any unexpected error and reset the status (F7); a name taken from a file name is ASCII, with the fallback `molecule` (F8); an error behind a disabled control says to switch on the `[dynamics]` table (F10); "changed since the last save" compares the `.toml` text, the `.xyz` text and the target path (F11); the CASSCF state counts of active spaces above 64 orbitals or 128 electrons are estimated first, so absurd values do not freeze the window (F12).

Date: 2026-11-30. A new tool on the **Inputs** tab that writes the TOML input file of gqteashmd, the
group's surface-hopping molecular dynamics program (Linux, run under WSL here), and checks that the file
is valid for it.
Target: **gqteashmd 0.2.0** (released 2026-11-29; its schema is `src/gqteashmd/config/schema.py` in the
gqteaSHMD repository, its keys documented in that repository's USER_MANUAL §4.2).

## 0. User decisions (2026-11-30)

| # | Question | Decision |
|---|----------|----------|
| 1 | How much of the input the form covers | **Every key of every table**, including `[resources.stages]` overrides and the advanced `[dynamics]` keys; the advanced keys sit in an "Advanced" box at the bottom of their tab, pre-filled with the defaults. |
| 2 | How validity is checked | **Own checks + optional gqteashmd**: the builder applies gqteashmd's rules itself (works on any Windows machine) and reads the file back with `tomllib`; a "Validate with gqteashmd" button runs the real `gqteashmd validate` through WSL when WSL is found; a dev-time script runs generated files through the real program. |
| 3 | The geometry | **Copied as `<name>.xyz` beside the `.toml`**: any structure file the app reads (`gaussianInput.load_geometry_file`) is written as a plain `.xyz` in Å, and `geometry = "<name>.xyz"`. |
| 4 | Reopening | **Open input**: a `.toml` is read with `tomllib` into the form; unknown keys and invalid values are listed, never dropped silently; a file the builder wrote reads back to the same form. |
| 5 | What the file contains | **Every key, with comments**, like gqteashmd's `init` template; unset optional keys (`eselect_eV`, `stop_after_s0_fs`, `states`, `fit_states`, `energy_window_eV`, stage overrides) are left out. |
| 6 | Approach | **Table-driven** (A): one table of keys drives the form, the writer, the reader and the checks, as `gaussianKeywords` drives the Gaussian builder. |
| 7 | Sections 1-5 below | Approved in the conversation (2026-11-30). |

## 1. Place and structure

- **Button:** `ToolSpec("gqteashmd Input Builder", "gqteashmdInputBuilder", "GqteashmdInputBuilderUI")`,
  last on the Inputs tab (after the Gaussian 16 Input Builder); `import gqteashmdInputBuilder` in
  `toolLoader._frozen_build_imports()` (its test requires it).
- **Modules** (chain `toolLoader → gqteashmdInputBuilder → gqteashmdInput → {gqteashmdKeywords,
  gaussianInput (lazy, geometry only)}`; only the window imports Toga, subprocess tests pin
  `gqteashmdKeywords` and `gqteashmdInput` Toga-free):
  - `gqteashmdKeywords.py` — the key table (section 2.1), the stage names, the basis and functional
    lists, the CAS state counts (`n_singlet_csfs`, `n_triplet_csfs`, the same Weyl formulas as
    gqteashmd), `GQTEASHMD_VERSION = "0.2.0"`.
  - `gqteashmdInput.py` — `GqteashmdJobSpec` (one value per key, plus the geometry), `defaults()`,
    `check(spec) -> Checked(errors, warnings)`, `toml_text(spec) -> str`, `read_toml_text(text, name)
    -> Reopened(spec, problems)`, `read_toml_file(path)`, `write_files(spec, toml_path) -> (toml, xyz)`,
    `wsl_command(...)` / `parse_validate_output(...)` for the optional check.
  - `gqteashmdInputBuilder.py` — `GqteashmdInputBuilderUI`, the window.
- **Window:** an `OptionContainer` with six tabs, each scrolling vertically only:
  **Project & resources** (`[project]`, `[molecule]`, `[resources]` and its stage overrides,
  `[execution]`, `[workflow]`), **Electronic structure** (`[electronic]`, `[electronic.casscf]`),
  **Geometry & frequencies** (`[optimize]`, `[frequencies]`), **Sampling & excitations**
  (`[sampling]`, `[excitations]`, `[selection]`), **Dynamics**, **Analysis**. Each tab has its common
  keys first and an **Advanced** box below. The button row (section 4) is fixed below the tabs.
- **The optional table:** `[dynamics]` has an "Include this table" switch (on by default). gqteashmd
  runs the `dynamics` stage only when `[dynamics]` exists, so with the switch off the table is left out
  of the file and its controls are disabled. `[analysis]` is always written (a missing table would
  still mean `enabled = true` in gqteashmd); its `enabled` key is its on/off control, and the Analysis
  tab is disabled while `[dynamics]` is off, because gqteashmd runs the analysis only after the
  dynamics.
- **Header of every file:** `# gqteashmd 0.2.0 input written by the gqteaWinToga gqteashmd Input
  Builder` and `schema_version = 1`. No date, so the text depends only on the form (round-trip tests).

## 2. Controls and defaults

### 2.1 The key table

One `KeySpec(table, key, kind, default, choices, low, high, low_open, high_open, required, advanced,
unit, comment)` per key; `kind` ∈ int, float, str, bool, choice, state_list, stage_list, window,
geometry. Defaults and choices are gqteashmd 0.2.0's (section 5.1 pins them against an export of its
schema). Common keys (C) are shown first, advanced (A) in the Advanced box.

| Table | Key | Default | Choices / range | C/A |
|---|---|---|---|---|
| project | name | from the file name | `^[A-Za-z0-9_.-]+$` | C |
| project | directory | `~/gqteashmd-runs/<name>` | Linux path (section 3.4) | C |
| project | seed | 12345 | ≥ 0 | C |
| molecule | geometry | `<name>.xyz` (written by Save) | — | C |
| molecule | charge | 0 (or the loaded file's) | integer | C |
| molecule | multiplicity | 1 (fixed, shown read-only) | 1 | C |
| resources | total_cores | this PC's core count | ≥ 1, required | C |
| resources | total_memory_mb | 4000 | ≥ 100, required | C |
| resources | max_parallel_tasks | 1 | ≥ 1 | C |
| resources | threads_per_task | 1 | ≥ 1 | C |
| resources | memory_mb_per_task | 2000 | ≥ 100 | C |
| resources.stages.\<stage\> | max_parallel_tasks, threads_per_task, memory_mb_per_task | unset | as above; stage from the 8 stage names | A |
| execution | max_attempts | 2 | ≥ 1 | A |
| execution | poll_interval_s | 0.5 | > 0 | A |
| execution | stop_grace_period_s | 30.0 | ≥ 0 | A |
| execution | min_free_disk_mb | 1000 | ≥ 0 | A |
| workflow | pause_after | [] | subset of the 8 stage names | C |
| electronic | method | tda | casscf, tda, tddft | C |
| electronic | basis | def2-svp | dropdown + Custom (section 2.2) | C |
| electronic | functional | b3lyp | dropdown + Custom; not with casscf | C |
| electronic | singlets | 3 | ≥ 1 (≥ 2 checked, section 3.2) | C |
| electronic | triplets | 0 | ≥ 0 | C |
| electronic | grid_level | 3 | 0-9; not with casscf | A |
| electronic | scf_conv_tol | 1e-10 | > 0 | A |
| electronic | scf_max_cycle | 100 | ≥ 1 | A |
| electronic | td_conv_tol | 1e-8 | > 0 | A |
| electronic | overlap_norm_kept | 0.9999 | (0.9, 1] | A |
| electronic | soc_operator | somf | somf, effective_charge | A |
| electronic.casscf | ncas | 2 | ≥ 1 (casscf only) | C |
| electronic.casscf | nelecas | 2 | ≥ 1, even, ≤ 2 ncas | C |
| electronic.casscf | conv_tol | 1e-10 | > 0 | A |
| electronic.casscf | conv_tol_grad | 1e-6 | > 0 | A |
| optimize | enabled | true | false, true | C |
| optimize | convergence | GAU | GAU, GAU_LOOSE, GAU_TIGHT, GAU_VERYTIGHT, NWCHEM_LOOSE, TURBOMOLE, INTERFRAG_TIGHT | C |
| optimize | max_steps | 100 | ≥ 1 | A |
| frequencies | method | auto | auto, analytic, finite_difference (analytic not with casscf) | C |
| frequencies | fd_step_bohr | 0.005 | (0, 0.1] | A |
| frequencies | imaginary_cutoff_cm1 | 20.0 | ≥ 0 | A |
| sampling | n_samples | 200 | ≥ 1 | C |
| sampling | temperature_K | 0.0 | ≥ 0 | C |
| sampling | low_frequency_cutoff_cm1 | 10.0 | > 0 | A |
| excitations | include_reference | true | false, true | C |
| excitations | broadening_fwhm_eV | 0.1 | > 0 | C |
| excitations | samples_per_task | 1 | ≥ 1 | A |
| excitations | max_failed_fraction | 0.05 | [0, 1) | A |
| excitations | spectrum_step_eV | 0.01 | > 0 | A |
| selection | mode | bright | bright, fixed | C |
| selection | states | unset (all excited singlets) | one switch per S1…S(singlets−1) | C |
| selection | energy_window_eV | unset | low, high: 0 ≤ low < high | C |
| selection | n_trajectories | 100 | ≥ 1 | C |
| selection | weighting | f_over_dE2 | f_over_dE2, f | A |
| selection | allow_fewer | false | false, true | A |
| dynamics | tmax_fs | 100.0 | > 0, required, integer multiple of dt_fs | C |
| dynamics | dt_fs | 0.5 | > 0 | C |
| dynamics | coupling | overlap | overlap, nacdr (nacdr casscf only) | C |
| dynamics | hopping | sharc | sharc, fssh, none | C |
| dynamics | decoherence | edc | edc, none | C |
| dynamics | hop_energy | current | current, previous | C |
| dynamics | energy_drift_limit_eV | 0.5 | > 0 | C |
| dynamics | energy_jump_limit_eV | 0.1 | > 0 | C |
| dynamics | stop_after_s0_fs | unset | > 0 | C |
| dynamics | nsubsteps | 25 | ≥ 1 | A |
| dynamics | ekin_correction | parallel_vel | parallel_vel, parallel_nac | A |
| dynamics | frustrated | keep | keep, reflect | A |
| dynamics | decoherence_param_Eh | 0.1 | > 0 | A |
| dynamics | edc_convention | sharc | sharc, granucci_persico | A |
| dynamics | substep_interpolation | midpoint | midpoint, endpoint | A |
| dynamics | gradient_transformation | ngt | ngt, none | A |
| dynamics | eselect_eV | unset | > 0 | A |
| dynamics | overlap_threshold | 0.5 | (0, 1) | A |
| dynamics | max_step_halvings | 3 | 0-6 | A |
| dynamics | output_every | 1 | ≥ 1 | A |
| dynamics | max_failed_fraction | 0.1 | [0, 1) | A |
| analysis | enabled | true | false, true | C |
| analysis | estimator | censored | censored, complete | C |
| analysis | fit_states | unset (every excited state; the excited singlets with triplets) | one switch per S1…S(singlets−1) | C |
| analysis | fit_population | classical | classical, quantum (quantum only with complete) | C |
| analysis | n_bootstrap | 1000 | ≥ 100 | A |
| analysis | energy_jump_eV | 0.1 | > 0 | A |
| analysis | exclude_energy_jumps | false | false, true | A |
| analysis | warn_excluded_fraction | 0.2 | [0, 1] | A |

The eight stage names (for `pause_after` and the overrides): prepare, optimize, frequencies, sampling,
excitations, selection, dynamics, analysis.

### 2.2 Controls

- **Choices** are `toga.Selection` dropdowns opening on the default; **booleans** are false/true
  dropdowns (the gqteaMD builder's pattern).
- **Basis and functional** are dropdowns plus "Custom…", which enables a text field (the gqteaMD
  builder's "Custom" pattern). Bases: sto-3g, 6-31g, 6-31g\*, 6-31+g\*, def2-svp, def2-tzvp, cc-pvdz,
  aug-cc-pvdz. Functionals: hf (CIS/TDHF), b3lyp, pbe0, cam-b3lyp, wb97x-d. Reopening a file with
  another name selects Custom with that name.
- **State lists** (`selection.states`, `analysis.fit_states`): one `toga.Switch` per excited singlet
  S1…S(singlets−1), rebuilt when `singlets` changes (switches beyond the new count are dropped). All off
  = unset. **`pause_after`**: one switch per stage name.
- **Numbers and text**: `toga.TextInput` with the default filled in, the unit in the label
  (`dt_fs`, `temperature_K`, … as gqteashmd names them) and the table's one-line comment as a hint
  label. `energy_window_eV`: two fields, both blank = unset. `eselect_eV`, `stop_after_s0_fs`: blank =
  unset.
- **Stage overrides**: a small table in the Project & resources Advanced box — a stage dropdown and the
  three fields (blank = inherit) per row, **Add row** / **Remove row**; a stage appears at most once.
- **Dependent controls** (a convenience; the checks of section 3 decide):
  - casscf: the `[electronic.casscf]` box is shown, `functional` and `grid_level` are disabled;
    tda/tddft: the casscf box is hidden. (Toga 0.5 ignores `display="none"`; the box is removed from /
    re-added to a slot box, as `plotter.show_sections` does, hidden boxes first.)
  - `coupling = nacdr` and `frequencies.method = analytic` are offered only with casscf
    (`Selection.items` rebuilt; a value no longer offered falls back to the default and the status line
    says so).
  - With `triplets > 0` and `[dynamics]` included: coupling `overlap` only, gradient transformation
    `none` only, hopping `sharc`/`none`, ekin correction `parallel_vel`; a note in the Dynamics tab says
    why (no triplet-triplet couplings from PySCF 2.14).
  - `fit_population = quantum` is offered only with `estimator = complete`.

## 3. Checks

`check(spec)` collects **every** problem into `errors` (blocking) and `warnings` (shown, not blocking);
the dialog shows one line per problem, each starting with `- ` (the `fukuiInput.prepare` pattern).
Messages use gqteashmd's key names and, where gqteashmd has one, its wording, so the builder and
`gqteashmd validate` say the same thing.

### 3.1 Single values (errors)
Type (integer, finite number, non-empty text) and range of every key as in table 2.1; `name` against
`^[A-Za-z0-9_.-]+$`; `energy_window_eV` finite with `0 <= low < high`; a blank required field
("`resources.total_cores` is required").

### 3.2 Cross-field rules (errors), ported from gqteashmd 0.2.0
1. `[resources]` and each override (merged with the global values): `max_parallel_tasks ×
   threads_per_task <= total_cores` and `max_parallel_tasks × memory_mb_per_task <= total_memory_mb`,
   message with the factors (`3 × 2 = 6 exceeds total_cores = 4`).
2. casscf: `[electronic.casscf]` present, no functional; tda/tddft: a functional (`use 'hf' for
   CIS/TDHF`), no casscf table.
3. `nelecas` even and `<= 2 × ncas`; `singlets <= n_singlet_csfs(ncas, nelecas)`;
   `triplets <= n_triplet_csfs(ncas, nelecas)`.
4. `singlets >= 2` (the excitations stage needs an excited state; also the dynamics stage).
5. `selection.states` and `analysis.fit_states` exist (`S1 … S(singlets−1)`); `mode = fixed` needs
   exactly one state.
6. `[dynamics]`: `dt_fs < tmax_fs`; `tmax_fs` an integer multiple of `dt_fs` (relative 1e-9, as
   gqteashmd); `fssh` and `parallel_nac` need `nacdr`; `nacdr` needs casscf.
7. With `triplets > 0` and `[dynamics]`: coupling `overlap`, gradient transformation `none`, no
   `fssh`, no `parallel_nac` (gqteashmd's four messages).
8. `soc_operator = effective_charge` with `triplets > 0` and `[dynamics]`: every element is H, C, O or
   S (gqteashmd's dynamics `check_config`).
9. `fit_population = quantum` needs `estimator = complete`.
10. `frequencies.method = analytic` is not available with casscf.
11. `molecule.multiplicity = 1`.

### 3.3 Geometry (errors)
A geometry must be loaded; every element known (`help.AtomicData.atomic_numbers`); coordinates finite;
gqteashmd's electron rule with multiplicity 1: `N_e = ΣZ − charge > 0` and even (message names
`N_e`).

### 3.4 Where the project runs (errors)
gqteashmd's preflight refuses a project directory on a Windows drive or under OneDrive, and the
`.toml` usually sits on C: (so `run` would resolve to `/mnt/c/...`). `project.directory` is refused
when it contains a backslash or a drive (`C:`), starts with `/mnt/<one letter>/` (case-insensitive),
or contains a path component starting with `OneDrive`. A relative directory is allowed only with a
warning ("resolved next to the input file; refused by gqteashmd if that is a Windows drive").

### 3.5 Warnings
- A DFT functional (not `hf`) with `grid_level < 5` and `[dynamics]` included (PySCF's DFT gradients
  omit the grid response).
- `n_samples × (number of candidate states) × 0.3 < n_trajectories` in bright mode: the selection will
  probably stop (gqteashmd's template note: acceptance typically 0.1-0.3).
- `n_trajectories < 50` with `[dynamics]`: the analysis flags ensembles below 50.
- `triplets > 0` with `[dynamics]`: "not yet for reported results" (the student guide).
- `max_parallel_tasks × threads_per_task` or `total_memory_mb` above this PC's cores or memory (WSL
  usually gets about half the RAM).

### 3.6 Read-back
After writing, the `.toml` is read with `tomllib` and turned back into a spec with `read_toml_text`;
a difference from the form is a program error, reported as such (it should never happen).

## 4. Buttons

Fixed row below the tabs: **Load geometry · Open input · Preview · Save · Validate with gqteashmd ·
Close**, and a status line.

- **Load geometry** — file dialog; `gaussianInput.load_geometry_file` (`.xyz`, `.gjf`/`.com`, `.fchk`,
  optimized geometry of a `.log`/`.out`); shows formula and atom count; fills `charge` when the file
  gives one; a multiplicity other than 1 is reported (gqteashmd takes singlet molecules only) and the
  field stays 1; the loader's notes go to the status line.
- **Preview** — runs `check`; with no error shows the exact `toml_text` in a read-only
  `MultilineTextInput` window; otherwise the problems.
- **Save** — `check` (errors block); save dialog with `<project name>.toml` suggested; a
  `ConfirmDialog` before overwriting an existing `<name>.toml` or `<name>.xyz`; `write_files` writes
  both in UTF-8 with LF (`newline="\n"`): the `.xyz` as `N`, a comment line, `El x y z` in Å
  (10 decimals), and `geometry = "<name>.xyz"` in the `.toml`; then the read-back (3.6); a dialog lists
  the two paths and any warnings. The project name and the file stem are independent (the name is not
  changed by the file name after the first save).
- **Open input** — file dialog; `read_toml_file`; fills every control; the geometry named in the file,
  resolved next to the `.toml`, is loaded when it exists. `problems` lists, one line each: unknown
  tables or keys (`[dynamics] eselect_Eh is not a gqteashmd 0.2.0 key`), values of the wrong type or
  outside the choices (the control keeps its default), a missing geometry file. Nothing else is
  dropped.
- **Validate with gqteashmd** — enabled only when `wsl.exe` is on the PATH. Two fields in the Project &
  resources Advanced box: **WSL distribution** (dropdown from `wsl -l -q`, UTF-16 output decoded; the
  default distribution first) and **gqteashmd command** (default
  `conda activate gqteashmd-0.2.0 && gqteashmd`). Asks to Save first when the form changed since the
  last save. Converts the saved path with `wsl -d <distro> -- wslpath -a '<path>'`, runs
  `wsl -d <distro> -- bash -lc '<command> validate <linux path>'` in a thread (`asyncio.to_thread`,
  timeout 60 s), and shows the exit code and gqteashmd's output unchanged ("is valid" and its summary
  lines, or `gqteashmd: error: …`). Exit 127 or "command not found" adds a hint to check the command
  field. The fields are not remembered between sessions (the app has no settings file). `gqteashmd
  validate` does not run gqteashmd's preflight, so section 3.4 stays the builder's own check.
- **Close** closes the window.

## 5. Testing and documents

### 5.1 The table against gqteashmd
`tools/export_gqteashmd_schema.py` (dev-time; run in WSL in an environment with gqteashmd 0.2.0)
writes, from gqteashmd's pydantic models, every table, key, type, default, choices and bounds to
`tests/data/gqteashmd/schema_0.2.0.json`. `tests/test_gqteashmdKeywords.py` requires the key table to
equal it (same keys, defaults, choices, bounds and open/closed ends). The keys gqteashmd requires
without a default (`name`, `directory`, `geometry`, `total_cores`, `total_memory_mb`, `method`,
`basis`, `singlets`, `ncas`, `nelecas`, `tmax_fs`), and `functional` (default None in gqteashmd,
required for tda/tddft), get the builder's own defaults of table 2.1; the test lists them with the
reason. A new gqteashmd release means a new export, and the failing test lists the differences.

### 5.2 Unit tests (`tests/test_gqteashmdInput.py`, Toga-free)
- Every rule of section 3 with one failing and one passing case, the message checked.
- `toml_text` of every table read back with `tomllib`, every key; floats written so that TOML reads
  the same number (`repr`), integers for integer keys; strings escaped.
- Round trip over job shapes: CASSCF ethylene SA3 with dynamics; TDA water without dynamics; H2CS
  CAS(4,3) 2S+2T with spin-orbit dynamics; fixed selection with one state; stage overrides;
  `pause_after`; energy window; every dropdown at a non-default value; `[analysis] enabled = false`;
  `[dynamics]` left out. `read_toml_text(toml_text(spec)) == spec`.
- Open: unknown table/key, wrong type, value outside the choices, missing geometry, gqteashmd's own
  `init` template (reads with no problem except the geometry file).
- Geometry: the written `.xyz`, the electron rule, `.gjf` and `.log` through existing fixtures.
- The WSL helpers with a fake `subprocess.run`: command lines, UTF-16 distribution list, exit codes,
  timeout.

### 5.3 Window and loader
- `WIDGETS` (key → widget, kind) names every table key exactly once (a test), and every widget reads
  back into the spec (the Gaussian builder's `STEP_WIDGETS` test).
- `tests/test_toolLoader.py`: the button and the frozen-build import.
- Subprocess tests: `gqteashmdKeywords` and `gqteashmdInput` import without Toga.

### 5.4 Against the real program (dev-time, run by hand)
`tools/check_gqteashmd_inputs.py`, like `check_gaussian_inputs.py`, run from WSL's own filesystem:
- **Valid**: writes the job shapes of 5.2 and runs `gqteashmd validate` on each; every one must report
  valid.
- **Invalid**: one file per rule of 3.2 (and 3.1 ranges), written past the builder's checks; gqteashmd
  must refuse each with exit code 2 and a message naming the same key.
- **Runs**: a generated water HF/STO-3G input through `gqteashmd run` to the end of `selection`
  (about 1 min), and one with `[dynamics]` (2 trajectories, 2 fs) through `analysis`; both exit 0.
The results (counts, gqteashmd version, date) are recorded in CLAUDE.md.

### 5.5 Documents
`help_gqteashmd_input` in `help.py` (shown in the window); a **gqteashmd Input Builder** section in
USER_MANUAL.md (the tabs, the buttons, an example file, the WSL check, the project-directory rule);
a CLAUDE.md entry (the chain, the table rule, the export and check scripts and their results). The
gqteaWinToga version number is the owner's decision at release.

## 6. Not included
- Remembering the WSL fields or recent files between sessions (no settings file in the app).
- Running gqteashmd (`run`, `status`, `stop`) from the window.
- `model-dynamics` inputs (another schema) and `single-point` runs.
- Keys of gqteashmd versions other than 0.2.0; a file from another version reopens with its unknown
  keys listed.
