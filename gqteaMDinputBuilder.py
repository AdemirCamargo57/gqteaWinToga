from __future__ import annotations

import json
import math
import re
from pathlib import Path, PureWindowsPath
from typing import Any, Dict, Optional

import toga
from toga.style import Pack
from toga.style.pack import COLUMN, ROW


class GqteaMDInputBuilder:
    """Backend logic for building gqteaMD TOML input files."""

    FORCE_PROVIDER_CHOICES = ["harmonic", "uff", "xtb", "gaussian", "classical"]
    THERMOSTAT_CHOICES = ["none", "bussi", "nose-hoover", "langevin"]
    BAROSTAT_CHOICES = ["none", "c-rescale"]
    BOOL_CHOICES = ["false", "true"]
    UFF_ELECTROSTATICS_CHOICES = ["auto", "true", "false"]
    UFF_EXCLUSION_CHOICES = ["exclude_12_13", "exclude_12", "none"]
    UFF_LJ_CUTOFF_CHOICES = ["plain", "shift"]
    UFF_COULOMB_CHOICES = ["plain", "dsf"]
    CLASSICAL_MODE_CHOICES = ["legacy", "force-field"]
    CLASSICAL_ENERGY_UNIT_CHOICES = ["eV", "kcal/mol", "kJ/mol"]
    CLASSICAL_COMBINING_CHOICES = ["lorentz-berthelot", "geometric"]
    CLASSICAL_MISSING_DIHEDRAL_CHOICES = ["error", "zero"]
    XTB_METHOD_CHOICES = ["GFN2-xTB", "GFN1-xTB", "GFN0-xTB", "GFN-FF", "Custom"]
    # gqteaMD runs only on Linux (Oracle Linux, a cluster, or WSL2): Linux command names.
    GAUSSIAN_COMMAND_CHOICES = ["g16", "g09", "Custom"]
    ROUTE_CHOICES = [
        "# B3LYP/6-31G(d) Force NoSymm SCF=Tight",
        "# HF/3-21G Force NoSymm SCF=Tight",
        "# AM1 Force NoSymm SCF=(MaxCycle=1000)",
        "Custom",
    ]

    MANUAL_SUMMARY = (
        "gqteaMD runs only on Linux (Oracle Linux, a cluster, or WSL2 on Windows), in its conda "
        "environment. This builder saves the TOML next to the XYZ file and refers to the XYZ by "
        "file name, so the folder can be used as it is. In WSL, for example:\n"
        "  conda activate gqteamd\n"
        "  cd /mnt/c/<folder with the files>   (better: copy them to ~/gqteaMD-runs/<name>)\n"
        "  gqteaMD run <name>_gqteaMD.toml\n"
        "To run the same input with several seeds (it needs a Temperature K value) and compare the runs:\n"
        "  gqteaMD ensemble <name>_gqteaMD.toml --runs 8 --parallel 4\n\n"
        "gqteaMD TOML sections used by this builder:\n"
        "- [input]: starting XYZ geometry.\n"
        "- [cell]: orthorhombic a, b, c box lengths in angstrom.\n"
        "- [dynamics]: velocity Verlet timestep_fs and steps; optional temperature_K, seed, "
        "and remove_com_motion generate Maxwell-Boltzmann initial velocities.\n"
        "- [dynamics] thermostat = \"bussi\" (stochastic CSVR), \"nose-hoover\" (deterministic chain, "
        "thermostat_chain_length thermostats, default 3) or \"langevin\" (friction and noise on every atom; "
        "thermostat_tau_fs is the friction time 1/gamma) with thermostat_tau_fs enables NVT temperature "
        "control and requires temperature_K. The log then gains a conserved_eV column (K + V + the "
        "thermostat's energy), the quantity to check instead of total_eV.\n"
        "- [dynamics] barostat = \"c-rescale\" (needs a thermostat, classical or uff with a cutoff) holds pressure_bar: NPT; barostat_tau_fs, barostat_compressibility_per_bar, barostat_interval.\n"
        "- [constraints] h_bonds = true keeps every bond to hydrogen at its length in the input geometry "
        "(RATTLE), so a 1 fs time step can replace 0.5 fs; the temperature then counts one degree of "
        "freedom less per constrained bond.\n"
        "- [force_provider]: harmonic, classical, uff, xtb, or gaussian.\n"
        "- UFF coulomb = \"dsf\" (damped shifted force, needs cutoff_angstrom) for periodic polar liquids; dsf_alpha_per_angstrom default 0.2.\n"
        "- tail_correction = true (classical, uff; needs a cutoff) adds the LJ energy and pressure beyond the cutoff.\n"
        "- Classical force-field mode (Mode = force-field) takes parameters by atom type: energy_unit (eV, kcal/mol, kJ/mol), "
        "nonbonded_exclusions with lj_14_scale and electrostatic_14_scale, type_charges with coulomb plain or dsf, "
        "detect_bonds, combining_rule, lj_cutoff_mode = \"shift\" (needs a cutoff, no tail correction), missing_dihedrals, "
        "and the tables lennard_jones, bond_types, angle_types, dihedral_types (periodic or opls) and improper_types. "
        "Legacy mode keeps exclude_bonded and the old behavior.\n"
        "- [output]: trajectory and log settings; log_pressure true logs volume, pressure (bar) and density (classical and uff); wrap_trajectory true keeps atoms inside the cell, "
        "false writes unwrapped coordinates. GEOMETRY is written automatically. Optional "
        "velocity_trajectory and force_trajectory write velocity and force frames every log_interval steps.\n"
        "- [restart]: optional restart writing and resume behavior.\n\n"
        "Gaussian notes:\n"
        "- command is the Linux Gaussian command (g16 or g09) on PATH where gqteaMD runs, or a full Linux path "
        "such as /usr/local/g16/g16.\n"
        "- gqteaMD supports command, route, charge, multiplicity, nproc, memory, chk, and workdir.\n"
        "- gqteaMD automatically adds Force and NoSymm to the route if missing.\n"
        "- gqteaMD creates per-step checkpoint files automatically (or uses the chk file given).\n"
        "- reuse_guess (default true) starts each SCF after the first from the previous step's orbitals "
        "(Guess=Read with %OldChk), saving SCF cycles; set false for Gaussian 03 or to start every SCF fresh.\n"
        "- The default trajectory is TRAJEC.xyz and the default log is <xyzname>_gqteaMD.log.\n"
        "- gqteaMD rewrites GEOMETRY at every calculation step with symbol, positions, velocities, and forces.\n"
        "- resume_from_RESTART resumes directly from RESTART.\n"
        "- resume_from_GEOMETRY reads positions, velocities, and forces from GEOMETRY and energies from RESTART.\n"
        "- The chk and memory fields are optional Gaussian provider settings; blank fields are omitted.\n\n"
        "UFF notes:\n"
        "- gqteaMD detects bonds from covalent radii, assigns simple UFF atom types, and builds "
        "a topology with bonds, angles, torsions, inversions, exclusions, 1-4 pairs, and optional charges.\n"
        "- Current UFF forces use harmonic bonds, harmonic angles, and Lennard-Jones interactions.\n"
        "- UFF uses bond-order/electronegativity corrected bond lengths and analytic forces for every "
        "term, torsions and inversions included.\n"
        "- UFF charges activate fixed-charge Coulomb electrostatics unless electrostatics is set false.\n"
        "- UFF nonbonded settings include 1-2/1-3 exclusions, 1-4 LJ/Coulomb scaling, and plain or shifted LJ cutoffs."
        "\n- UFF topology can be controlled with explicit bonds, angles, torsions, and inversions; omitted lists are generated."
        "\n- UFF can use a Verlet neighbor list for cutoff nonbonded interactions; the skin controls rebuild frequency."
        "\n- Validation examples include uff_water_charged.toml and uff_ethene_explicit_topology.toml.\n\n"
        "xTB notes:\n"
        "- gqteaMD obtains xTB single-point energies and Cartesian forces from the xtb executable (command set) "
        "or from the xtb-python ASE calculator (command blank); both come with the gqteaMD conda environment.\n"
        "- command = \"xtb\" uses the executable of the conda environment; a full Linux path selects another build.\n"
        "- xTB treats the system as an isolated molecule (no periodic cell) in both modes.\n"
        "- xTB energies are used in eV and forces in eV/angstrom, matching gqteaMD internal units.\n"
        "- Typical settings include method, charge, multiplicity, accuracy, electronic_temperature, max_iterations, and solvent.\n"
        "- omp_num_threads sets OMP_NUM_THREADS and MKL_NUM_THREADS for xTB.\n"
        "- GFN0-xTB needs the xtb executable (command set): xtb-python cannot run it.\n"
        "- use_unwrapped_positions should usually remain true to avoid passing broken molecules across periodic boundaries."
    )

    @staticmethod
    def toml_string(value: str) -> str:
        return json.dumps((value or "").strip())

    @staticmethod
    def parse_float(raw: str, label: str, *, required: bool = True) -> Optional[float]:
        value = (raw or "").strip()
        if not value:
            if required:
                raise ValueError(f"{label} is required.")
            return None
        return float(value)

    @staticmethod
    def parse_positive_int(raw: str, label: str, *, required: bool = True) -> Optional[int]:
        value = (raw or "").strip()
        if not value:
            if required:
                raise ValueError(f"{label} is required.")
            return None
        parsed = int(value)
        if parsed < 1:
            raise ValueError(f"{label} must be a positive integer.")
        return parsed

    @staticmethod
    def parse_int(raw: str, label: str, *, required: bool = True) -> Optional[int]:
        value = (raw or "").strip()
        if not value:
            if required:
                raise ValueError(f"{label} is required.")
            return None
        return int(value)

    @staticmethod
    def parse_bool(raw: str) -> bool:
        return (raw or "false").strip().lower() == "true"

    @staticmethod
    def default_log_name(xyz_path: str) -> str:
        stem = Path(xyz_path).stem or "gqteaMD"
        return f"{stem}_gqteaMD.log"

    @staticmethod
    def parse_atom_types(raw: str) -> list[str]:
        return [item.strip() for item in (raw or "").replace("\n", ",").split(",") if item.strip()]

    @staticmethod
    def parse_type_charges(raw: str) -> list[tuple[str, float]]:
        """Parse "OW=-0.834, HW=0.417" into [(TOML key, charge)]; errors name the row."""
        entries: list[tuple[str, float]] = []
        seen: set[str] = set()
        for item in (raw or "").replace("\n", ",").split(","):
            item = item.strip()
            if not item:
                continue
            name, sep, number = item.partition("=")
            name = name.strip()
            if not sep or not name:
                raise ValueError(f"Type charges row '{item}' must look like NAME=charge.")
            try:
                value = float(number.strip())
            except ValueError as exc:
                raise ValueError(f"Type charges row '{item}': the charge must be a number.") from exc
            if not math.isfinite(value):
                raise ValueError(f"Type charges row '{item}': the charge must be finite.")
            if name in seen:
                raise ValueError(f"Type charges row '{item}': atom type {name} is given twice.")
            seen.add(name)
            key = name if re.fullmatch(r"[A-Za-z0-9_-]+", name) else json.dumps(name)
            entries.append((key, value))
        if not entries:
            raise ValueError("Type charges has no entries.")
        return entries

    @staticmethod
    def parse_float_list(raw: str, label: str) -> list[float]:
        values = [item.strip() for item in (raw or "").replace("\n", ",").split(",") if item.strip()]
        try:
            return [float(item) for item in values]
        except ValueError as exc:
            raise ValueError(f"{label} must contain comma-separated numbers.") from exc

    @staticmethod
    def inspect_xyz(filepath: str) -> tuple[int, str]:
        path = Path(filepath)
        lines = path.read_text(encoding="utf-8").splitlines()
        if len(lines) < 2:
            raise ValueError("The XYZ file must contain at least two lines.")
        try:
            atom_count = int(lines[0].strip())
        except ValueError as exc:
            raise ValueError("The first line of the XYZ file must contain the atom count.") from exc
        if len(lines[2:]) < atom_count:
            raise ValueError("The XYZ file has fewer atom lines than declared.")
        return atom_count, lines[1].strip()

    def generate_toml(self, payload: Dict[str, Any]) -> str:
        xyz_path = (payload["xyz"] or "").strip()
        if not xyz_path:
            raise ValueError("Choose or type an input XYZ file.")

        force_type = (payload["force_type"] or "harmonic").lower()
        if force_type not in self.FORCE_PROVIDER_CHOICES:
            raise ValueError(f"Unsupported force provider: {force_type}")

        dynamics_lines: list[str] = [
            "[dynamics]",
            f"timestep_fs = {self.parse_float(payload['timestep_fs'], 'Timestep')}",
            f"steps = {self.parse_positive_int(payload['steps'], 'Steps')}",
        ]
        temperature = self.parse_float(payload.get("temperature_K", ""), "Temperature", required=False)
        if temperature is not None:
            if temperature < 0:
                raise ValueError("Temperature must be zero or greater.")
            dynamics_lines.append(f"temperature_K = {temperature}")
            seed = self.parse_int(payload.get("seed", ""), "Seed", required=False)
            if seed is not None:
                dynamics_lines.append(f"seed = {seed}")
            dynamics_lines.append(
                f"remove_com_motion = {str(self.parse_bool(payload.get('remove_com_motion', 'true'))).lower()}"
            )

        thermostat = (payload.get("thermostat", "none") or "none").strip().lower()
        if thermostat not in self.THERMOSTAT_CHOICES:
            raise ValueError(f"Unsupported thermostat: {thermostat}")
        if thermostat != "none":
            if temperature is None:
                raise ValueError("A thermostat requires a Temperature K value.")
            dynamics_lines.append(f"thermostat = {self.toml_string(thermostat)}")
            dynamics_lines.append(
                f"thermostat_tau_fs = {self.parse_float(payload.get('thermostat_tau_fs', '100.0'), 'Thermostat tau')}"
            )
            if thermostat == "nose-hoover":
                chain = self.parse_positive_int(payload.get("thermostat_chain_length", "3"), "Chain length")
                dynamics_lines.append(f"thermostat_chain_length = {chain}")

        barostat = (payload.get("barostat", "none") or "none").strip().lower()
        if barostat not in self.BAROSTAT_CHOICES:
            raise ValueError(f"Unsupported barostat: {barostat}")
        if barostat != "none":
            if thermostat == "none":
                raise ValueError("A barostat needs a thermostat (NPT).")
            dynamics_lines.append(f"barostat = {self.toml_string(barostat)}")
            dynamics_lines.append(f"pressure_bar = {self.parse_float(payload.get('pressure_bar', '1.0'), 'Pressure')}")
            dynamics_lines.append(
                f"barostat_tau_fs = {self.parse_float(payload.get('barostat_tau_fs', '2000.0'), 'Barostat tau')}"
            )
            dynamics_lines.append(
                "barostat_compressibility_per_bar = "
                f"{self.parse_float(payload.get('barostat_compressibility', '4.5e-5'), 'Compressibility')}"
            )
            dynamics_lines.append(
                f"barostat_interval = {self.parse_positive_int(payload.get('barostat_interval', '10'), 'Barostat interval')}"
            )

        lines: list[str] = [
            "# gqteaMD input generated by gqteaWinToga",
            "",
            "[input]",
            # save_toml writes the TOML next to the XYZ file, so the file name alone is
            # the right relative path; a Windows path would not resolve in Linux.
            f"xyz = {self.toml_string(PureWindowsPath(xyz_path).name)}",
            "",
            "[cell]",
            f"a = {self.parse_float(payload['cell_a'], 'Cell a')}",
            f"b = {self.parse_float(payload['cell_b'], 'Cell b')}",
            f"c = {self.parse_float(payload['cell_c'], 'Cell c')}",
            "",
            *dynamics_lines,
            "",
            "[force_provider]",
            f"type = {self.toml_string(force_type)}",
        ]

        force_tail: list[str] = []
        if force_type == "harmonic":
            lines.append(
                f"k_ev_per_angstrom2 = {self.parse_float(payload['harmonic_k'], 'Harmonic force constant')}"
            )
        elif force_type == "uff":
            lines.append(
                f"bond_detection_scale = {self.parse_float(payload['uff_bond_detection_scale'], 'UFF bond detection scale')}"
            )
            cutoff = self.parse_float(payload.get("uff_cutoff_angstrom", ""), "UFF cutoff", required=False)
            if cutoff is not None:
                lines.append(f"cutoff_angstrom = {cutoff}")
            atom_types = self.parse_atom_types(payload.get("uff_atom_types", ""))
            if atom_types:
                lines.append("atom_types = [" + ", ".join(self.toml_string(item) for item in atom_types) + "]")
            charges = self.parse_float_list(payload.get("uff_charges", ""), "UFF charges")
            if charges:
                lines.append("charges = [" + ", ".join(str(charge) for charge in charges) + "]")
            electrostatics = (payload.get("uff_electrostatics", "auto") or "auto").strip().lower()
            if electrostatics != "auto":
                lines.append(f"electrostatics = {str(self.parse_bool(electrostatics)).lower()}")
            lines.append(f"nonbonded_exclusions = {self.toml_string(payload.get('uff_nonbonded_exclusions', 'exclude_12_13'))}")
            lines.append(f"lj_14_scale = {self.parse_float(payload.get('uff_lj_14_scale', '1.0'), 'UFF LJ 1-4 scale')}")
            lines.append(
                f"electrostatic_14_scale = {self.parse_float(payload.get('uff_electrostatic_14_scale', '1.0'), 'UFF electrostatic 1-4 scale')}"
            )
            lines.append(f"lj_cutoff_mode = {self.toml_string(payload.get('uff_lj_cutoff_mode', 'plain'))}")
            coulomb = (payload.get("uff_coulomb", "plain") or "plain").strip().lower()
            if coulomb not in self.UFF_COULOMB_CHOICES:
                raise ValueError(f"Unsupported UFF Coulomb method: {coulomb}")
            lines.append(f"coulomb = {self.toml_string(coulomb)}")
            if coulomb == "dsf":
                if cutoff is None:
                    raise ValueError("UFF DSF Coulomb requires a cutoff.")
                alpha = self.parse_float(payload.get("uff_dsf_alpha", "0.2"), "UFF DSF alpha")
                lines.append(f"dsf_alpha_per_angstrom = {alpha}")
            if self.parse_bool(payload.get("uff_tail_correction", "false")):
                if cutoff is None:
                    raise ValueError("The UFF tail correction requires a cutoff.")
                if (payload.get("uff_lj_cutoff_mode", "plain") or "plain") == "shift":
                    raise ValueError("The UFF tail correction cannot be combined with the shifted LJ cutoff.")
                lines.append("tail_correction = true")
            lines.append(f"use_neighbor_list = {str(self.parse_bool(payload.get('uff_use_neighbor_list', 'true'))).lower()}")
            lines.append(
                f"neighbor_skin_angstrom = {self.parse_float(payload.get('uff_neighbor_skin_angstrom', '2.0'), 'UFF neighbor skin')}"
            )
            bond_orders_text = (payload.get("uff_bond_orders_text", "") or "").strip()
            if bond_orders_text:
                lines.append("")
                lines.extend(bond_orders_text.splitlines())
            topology_text = (payload.get("uff_topology_text", "") or "").strip()
            if topology_text:
                lines.append("")
                lines.extend(topology_text.splitlines())
        elif force_type == "xtb":
            method = payload["xtb_method_custom"].strip() if payload["xtb_method"] == "Custom" else payload["xtb_method"]
            if not method:
                raise ValueError("xTB method is required.")
            command = (payload.get("xtb_command", "") or "").strip()
            if command:
                lines.append(f"command = {self.toml_string(command)}")
            lines.extend(
                [
                    f"method = {self.toml_string(method)}",
                    f"charge = {self.parse_float(payload['xtb_charge'], 'xTB charge')}",
                    f"multiplicity = {self.parse_positive_int(payload['xtb_multiplicity'], 'xTB multiplicity')}",
                    f"accuracy = {self.parse_float(payload['xtb_accuracy'], 'xTB accuracy')}",
                    f"electronic_temperature = {self.parse_float(payload['xtb_electronic_temperature'], 'xTB electronic temperature')}",
                    f"max_iterations = {self.parse_positive_int(payload['xtb_max_iterations'], 'xTB max iterations')}",
                    f"omp_num_threads = {self.parse_positive_int(payload.get('xtb_omp_num_threads', '1'), 'xTB OMP threads')}",
                    f"solvent = {self.toml_string(payload.get('xtb_solvent', 'none'))}",
                    f"cache_api = {str(self.parse_bool(payload.get('xtb_cache_api', 'true'))).lower()}",
                    f"use_unwrapped_positions = {str(self.parse_bool(payload.get('xtb_use_unwrapped_positions', 'true'))).lower()}",
                ]
            )
        elif force_type == "gaussian":
            command = payload["gaussian_command_custom"].strip() if payload["gaussian_command"] == "Custom" else payload["gaussian_command"]
            if not command:
                raise ValueError("Gaussian command is required.")
            route = payload["gaussian_route_custom"].strip() if payload["gaussian_route"] == "Custom" else payload["gaussian_route"]
            if not route:
                raise ValueError("Gaussian route section is required.")
            if not route.lstrip().startswith("#"):
                route = "# " + route.strip()

            lines.extend(
                [
                    f"command = {self.toml_string(command)}",
                    f"route = {self.toml_string(route)}",
                    f"charge = {self.parse_int(payload['gaussian_charge'], 'Gaussian charge')}",
                    f"multiplicity = {self.parse_positive_int(payload['gaussian_multiplicity'], 'Gaussian multiplicity')}",
                ]
            )
            nproc = self.parse_positive_int(payload.get("gaussian_nproc", ""), "Gaussian nproc", required=False)
            if nproc is not None:
                lines.append(f"nproc = {nproc}")
            memory = (payload.get("gaussian_memory", "") or "").strip()
            if memory:
                lines.append(f"memory = {self.toml_string(memory)}")
            chk_file = (payload.get("gaussian_chk", "") or "").strip()
            if chk_file:
                lines.append(f"chk = {self.toml_string(chk_file)}")
            workdir = (payload.get("gaussian_workdir", "") or "").strip() or "gaussian_steps"
            lines.append(f"workdir = {self.toml_string(workdir)}")
            reuse_guess = self.parse_bool(payload.get("gaussian_reuse_guess", "true"))
            lines.append(f"reuse_guess = {str(reuse_guess).lower()}")
        elif force_type == "classical":
            mode = (payload.get("classical_mode", "legacy") or "legacy").strip().lower()
            if mode not in self.CLASSICAL_MODE_CHOICES:
                raise ValueError(f"Unsupported classical mode: {mode}")
            force_field = mode == "force-field"
            cutoff = self.parse_float(payload.get("classical_cutoff_angstrom", ""), "Classical cutoff", required=False)
            tail = self.parse_bool(payload.get("classical_tail_correction", "false"))
            lj_mode = (payload.get("classical_lj_cutoff_mode", "plain") or "plain").strip().lower()
            if lj_mode not in self.UFF_LJ_CUTOFF_CHOICES:
                raise ValueError(f"Unsupported classical LJ cutoff mode: {lj_mode}")
            if tail and cutoff is None:
                raise ValueError("The classical tail correction requires a cutoff.")
            if lj_mode == "shift":
                if cutoff is None:
                    raise ValueError("The classical shifted LJ cutoff requires a cutoff.")
                if tail:
                    raise ValueError("The classical tail correction cannot be combined with the shifted LJ cutoff.")
            energy_unit = (payload.get("classical_energy_unit", "eV") or "eV").strip()
            if energy_unit not in self.CLASSICAL_ENERGY_UNIT_CHOICES:
                raise ValueError(f"Unsupported classical energy unit: {energy_unit}")
            if energy_unit != "eV":
                lines.append(f"energy_unit = {self.toml_string(energy_unit)}")
            if cutoff is not None:
                lines.append(f"cutoff_angstrom = {cutoff}")
                skin = self.parse_float(
                    payload.get("classical_neighbor_skin_angstrom", "2.0"), "Classical neighbor skin"
                )
                lines.append(f"neighbor_skin_angstrom = {skin}")
                if tail:
                    lines.append("tail_correction = true")
            if lj_mode == "shift":
                lines.append('lj_cutoff_mode = "shift"')
            if force_field:
                exclusions = (payload.get("classical_nonbonded_exclusions", "exclude_12_13") or "exclude_12_13").strip()
                if exclusions not in self.UFF_EXCLUSION_CHOICES:
                    raise ValueError(f"Unsupported classical nonbonded exclusions: {exclusions}")
                lines.append(f"nonbonded_exclusions = {self.toml_string(exclusions)}")
                lines.append(
                    f"lj_14_scale = {self.parse_float(payload.get('classical_lj_14_scale', '0.5'), 'Classical LJ 1-4 scale')}"
                )
                lines.append(
                    "electrostatic_14_scale = "
                    f"{self.parse_float(payload.get('classical_electrostatic_14_scale', '0.5'), 'Classical electrostatic 1-4 scale')}"
                )
            else:
                lines.append(
                    f"exclude_bonded = {str(self.parse_bool(payload.get('classical_exclude_bonded', 'true'))).lower()}"
                )
            atom_types = self.parse_atom_types(payload.get("classical_atom_types", ""))
            if atom_types:
                if self.parse_bool(payload.get("classical_atom_types_repeat", "false")):
                    lines.append(
                        "atom_types = { repeat = [" + ", ".join(self.toml_string(item) for item in atom_types) + "] }"
                    )
                else:
                    lines.append("atom_types = [" + ", ".join(self.toml_string(item) for item in atom_types) + "]")
            elif self.parse_bool(payload.get("classical_atom_types_repeat", "false")):
                raise ValueError("Atom types repeat needs the atom types pattern.")
            bonds_text = (payload.get("classical_bonds_text", "") or "").strip()
            if self.parse_bool(payload.get("classical_detect_bonds", "false")):
                if bonds_text:
                    raise ValueError("Classical detect_bonds cannot be combined with a bonds list.")
                lines.append("detect_bonds = true")
            combining = (payload.get("classical_combining_rule", "lorentz-berthelot") or "lorentz-berthelot").strip().lower()
            if combining not in self.CLASSICAL_COMBINING_CHOICES:
                raise ValueError(f"Unsupported classical combining rule: {combining}")
            if combining == "geometric":
                lines.append('combining_rule = "geometric"')
            charges_text = (payload.get("classical_type_charges", "") or "").strip()
            tables_text = (payload.get("classical_lj_text", "") or "").strip()
            coulomb = (payload.get("classical_coulomb", "plain") or "plain").strip().lower()
            if coulomb not in self.UFF_COULOMB_CHOICES:
                raise ValueError(f"Unsupported classical Coulomb method: {coulomb}")
            if charges_text:
                if not force_field:
                    raise ValueError("Type charges need the force-field mode.")
                entries = self.parse_type_charges(charges_text)
                lines.append("type_charges = { " + ", ".join(f"{name} = {value}" for name, value in entries) + " }")
                lines.append(f"coulomb = {self.toml_string(coulomb)}")
                if coulomb == "dsf":
                    if cutoff is None:
                        raise ValueError("Classical DSF Coulomb requires a cutoff.")
                    alpha = self.parse_float(payload.get("classical_dsf_alpha", "0.2"), "Classical DSF alpha")
                    lines.append(f"dsf_alpha_per_angstrom = {alpha}")
            elif coulomb == "dsf":
                raise ValueError("Classical DSF Coulomb needs type charges.")
            has_dihedrals = "dihedral_types" in tables_text
            if not force_field and any(key in tables_text for key in ("angle_types", "dihedral_types", "improper_types")):
                raise ValueError("angle_types, dihedral_types and improper_types need the force-field mode.")
            missing = (payload.get("classical_missing_dihedrals", "error") or "error").strip().lower()
            if missing not in self.CLASSICAL_MISSING_DIHEDRAL_CHOICES:
                raise ValueError(f"Unsupported classical missing_dihedrals: {missing}")
            if missing == "zero":
                if not has_dihedrals:
                    raise ValueError("Classical missing_dihedrals needs a dihedral_types table.")
                lines.append('missing_dihedrals = "zero"')
            if bonds_text:
                lines.append("")
                lines.extend(bonds_text.splitlines())
            if tables_text:
                force_tail.extend(["", tables_text])

        trajectory = (payload.get("trajectory", "") or "").strip() or "TRAJEC.xyz"
        log = (payload.get("log", "") or "").strip() or self.default_log_name(xyz_path)

        lines.append("")
        lines.extend(force_tail)
        if self.parse_bool(payload.get("constrain_h_bonds", "false")):
            lines.extend(["", "[constraints]", "h_bonds = true"])
        lines.extend(
            [
                "",
                "[output]",
                f"trajectory = {self.toml_string(trajectory)}",
                f"log = {self.toml_string(log)}",
                f"log_interval = {self.parse_positive_int(payload['log_interval'], 'Log interval')}",
                f"wrap_trajectory = {str(self.parse_bool(payload.get('wrap_trajectory', 'false'))).lower()}",
                f"log_pressure = {str(self.parse_bool(payload.get('log_pressure', 'false'))).lower()}",
            ]
        )
        for key in ("velocity_trajectory", "force_trajectory"):
            value = (payload.get(key, "") or "").strip()
            if value:
                lines.append(f"{key} = {self.toml_string(value)}")

        if self.parse_bool(payload.get("include_restart", "true")):
            lines.extend(
                [
                    "",
                    "[restart]",
                    f"path = {self.toml_string(payload['restart_path'])}",
                    f"interval = {self.parse_positive_int(payload['restart_interval'], 'Restart interval')}",
                    f"resume_from_RESTART = {str(self.parse_bool(payload['restart_resume_from_RESTART'])).lower()}",
                    f"resume_from_GEOMETRY = {str(self.parse_bool(payload['restart_resume_from_GEOMETRY'])).lower()}",
                ]
            )

        return "\n".join(lines).replace("\n\n\n", "\n\n").rstrip() + "\n"

    def save_toml(self, payload: Dict[str, Any], toml_text: str, filename: Optional[str] = None) -> Path:
        xyz_path = Path(payload["xyz"])
        output_name = (filename or "").strip() or f"{xyz_path.stem}_gqteaMD.toml"
        out_path = xyz_path.with_name(output_name)
        out_path.write_text(toml_text, encoding="utf-8", newline="\n")
        return out_path


class GqteaMDInputBuilderUI:
    """Toga GUI for building gqteaMD TOML input files."""

    def __init__(self, *args, app: Optional[toga.App] = None):
        del args
        resolved_app = app if isinstance(app, toga.App) else None
        self.app = resolved_app
        self.formal_name = getattr(resolved_app, "formal_name", "gqteaMD Input Builder")
        self.builder = GqteaMDInputBuilder()
        self.preview_window: Optional[toga.Window] = None
        self.help_window: Optional[toga.Window] = None

        if self.app is None:
            self.main_window = toga.Window(title=self.formal_name, size=(600, 700))
        else:
            self.main_window = toga.MainWindow(title=self.formal_name)

        self.action_buttons: list[toga.Button] = []
        self._build_ui()
        self.main_window.show()

    def _build_ui(self):
        content = toga.Box(style=Pack(direction=COLUMN, margin=10))

        top_actions = toga.Box(style=Pack(direction=ROW, margin_bottom=10))
        load_btn = toga.Button("Open XYZ", on_press=self.open_xyz_file, style=Pack(margin_right=8))
        preview_btn = toga.Button("Preview TOML", on_press=self.preview_toml, style=Pack(margin_right=8))
        save_btn = toga.Button("Save TOML", on_press=self.save_toml, style=Pack(margin_right=8))
        clear_btn = toga.Button("Clear form", on_press=self.clear_form, style=Pack(margin_right=8))
        help_btn = toga.Button("Manual notes", on_press=self.show_manual_notes)
        self.action_buttons = [load_btn, preview_btn, save_btn, clear_btn, help_btn]
        for button in self.action_buttons:
            top_actions.add(button)

        self.xyz_status_label = toga.Label("No XYZ file loaded.", style=Pack(margin_bottom=8))
        self.output_name_input = toga.TextInput(
            value="",
            placeholder="Leave blank to use <xyzname>_gqteaMD.toml",
            style=Pack(width=300, margin_left=8),
        )
        output_row = toga.Box(style=Pack(direction=ROW, margin_bottom=10))
        output_row.add(toga.Label("Output filename:", style=Pack(width=130, margin_top=6)))
        output_row.add(self.output_name_input)

        self.scroll = toga.ScrollContainer(style=Pack(flex=1))
        scroll_content = toga.Box(style=Pack(direction=COLUMN, margin=5))
        scroll_content.add(self.make_input_box())
        scroll_content.add(self.make_cell_dynamics_box())
        scroll_content.add(self.make_force_provider_box())
        scroll_content.add(self.make_output_box())
        scroll_content.add(self.make_restart_box())
        self.scroll.content = scroll_content

        content.add(top_actions)
        content.add(self.xyz_status_label)
        content.add(output_row)
        content.add(self.scroll)
        self.main_window.content = content
        self.rebuild_force_options()

    def make_input_box(self) -> toga.Box:
        outer = self.make_section("Input geometry")
        row = toga.Box(style=Pack(direction=ROW, margin_bottom=6))
        row.add(toga.Label("XYZ path", style=Pack(width=130, margin_top=6)))
        self.xyz_path_input = toga.TextInput(placeholder="initial.xyz", style=Pack(flex=1))
        row.add(self.xyz_path_input)
        outer.add(row)
        return outer

    def make_cell_dynamics_box(self) -> toga.Box:
        outer = self.make_section("Cell and dynamics")
        cell_row = toga.Box(style=Pack(direction=ROW, margin_bottom=6))
        cell_row.add(toga.Label("Cell a, b, c", style=Pack(width=130, margin_top=6)))
        self.cell_a_input = toga.TextInput(value="20.0", style=Pack(width=90, margin_right=8))
        self.cell_b_input = toga.TextInput(value="20.0", style=Pack(width=90, margin_right=8))
        self.cell_c_input = toga.TextInput(value="20.0", style=Pack(width=90))
        cell_row.add(self.cell_a_input)
        cell_row.add(self.cell_b_input)
        cell_row.add(self.cell_c_input)
        outer.add(cell_row)

        dyn_row = toga.Box(style=Pack(direction=ROW, margin_bottom=6))
        dyn_row.add(toga.Label("Timestep fs", style=Pack(width=130, margin_top=6)))
        self.timestep_input = toga.TextInput(value="0.5", style=Pack(width=100, margin_right=18))
        dyn_row.add(self.timestep_input)
        dyn_row.add(toga.Label("Steps", style=Pack(width=60, margin_top=6)))
        self.steps_input = toga.TextInput(value="100", style=Pack(width=100))
        dyn_row.add(self.steps_input)
        outer.add(dyn_row)

        temp_row = toga.Box(style=Pack(direction=ROW, margin_bottom=6))
        temp_row.add(toga.Label("Temperature K", style=Pack(width=130, margin_top=6)))
        self.temperature_input = toga.TextInput(
            value="",
            placeholder="Optional, e.g. 300.0 for thermal velocities",
            style=Pack(width=100, margin_right=18),
        )
        temp_row.add(self.temperature_input)
        temp_row.add(toga.Label("Seed", style=Pack(width=60, margin_top=6)))
        self.seed_input = toga.TextInput(value="", placeholder="Optional", style=Pack(width=100, margin_right=18))
        temp_row.add(self.seed_input)
        temp_row.add(toga.Label("Remove COM", style=Pack(width=90, margin_top=6)))
        self.remove_com_selection = toga.Selection(items=self.builder.BOOL_CHOICES, value="true", style=Pack(width=80))
        temp_row.add(self.remove_com_selection)
        outer.add(temp_row)

        thermostat_row = toga.Box(style=Pack(direction=ROW, margin_bottom=6))
        thermostat_row.add(toga.Label("Thermostat", style=Pack(width=130, margin_top=6)))
        self.thermostat_selection = toga.Selection(
            items=self.builder.THERMOSTAT_CHOICES,
            value="none",
            style=Pack(width=100, margin_right=18),
        )
        thermostat_row.add(self.thermostat_selection)
        thermostat_row.add(toga.Label("tau fs", style=Pack(width=60, margin_top=6)))
        self.thermostat_tau_input = toga.TextInput(
            value="100.0",
            placeholder="Relaxation time, e.g. 100.0",
            style=Pack(width=110),
        )
        thermostat_row.add(self.thermostat_tau_input)
        thermostat_row.add(toga.Label("chain", style=Pack(width=50, margin_top=6, margin_left=12)))
        self.thermostat_chain_input = toga.TextInput(
            value="3", placeholder="Nose-Hoover chain length", style=Pack(width=60)
        )
        thermostat_row.add(self.thermostat_chain_input)
        outer.add(thermostat_row)
        outer.add(
            toga.Label(
                "bussi (stochastic), nose-hoover (deterministic chain; chain = its length) or langevin "
                "(friction and noise on every atom; tau = 1/gamma) enables NVT "
                "sampling and requires a Temperature K value.",
                style=Pack(margin_bottom=6),
            )
        )
        barostat_row = toga.Box(style=Pack(direction=ROW, margin_bottom=6))
        barostat_row.add(toga.Label("Barostat", style=Pack(width=130, margin_top=6)))
        self.barostat_selection = toga.Selection(
            items=self.builder.BAROSTAT_CHOICES,
            value="none",
            style=Pack(width=100, margin_right=18),
        )
        barostat_row.add(self.barostat_selection)
        self.pressure_input = toga.TextInput(value="1.0", placeholder="bar", style=Pack(width=70, margin_right=6))
        barostat_row.add(self.pressure_input)
        self.barostat_tau_input = toga.TextInput(
            value="2000.0", placeholder="tau fs", style=Pack(width=80, margin_right=6)
        )
        barostat_row.add(self.barostat_tau_input)
        self.barostat_compressibility_input = toga.TextInput(
            value="4.5e-5", placeholder="1/bar", style=Pack(width=80, margin_right=6)
        )
        barostat_row.add(self.barostat_compressibility_input)
        self.barostat_interval_input = toga.TextInput(
            value="10", placeholder="every N", style=Pack(width=60)
        )
        barostat_row.add(self.barostat_interval_input)
        outer.add(barostat_row)
        outer.add(
            toga.Label(
                "c-rescale gives NPT (classical or uff with a cutoff, and a thermostat).",
                style=Pack(margin_bottom=6),
            )
        )
        constraints_row = toga.Box(style=Pack(direction=ROW, margin_bottom=6))
        constraints_row.add(toga.Label("Constrain H bonds", style=Pack(width=130, margin_top=6)))
        self.constrain_h_bonds_selection = toga.Selection(
            items=self.builder.BOOL_CHOICES, value="false", style=Pack(width=80)
        )
        constraints_row.add(self.constrain_h_bonds_selection)
        outer.add(constraints_row)
        outer.add(
            toga.Label(
                "true keeps the bonds to hydrogen at their input lengths, so a 1 fs timestep works "
                "(0.5 fs without); those bonds then do not vibrate.",
                style=Pack(margin_bottom=6),
            )
        )
        return outer

    def make_force_provider_box(self) -> toga.Box:
        outer = self.make_section("Force provider")
        row = toga.Box(style=Pack(direction=ROW, margin_bottom=8))
        row.add(toga.Label("Provider", style=Pack(width=130, margin_top=6)))
        self.force_provider_selection = toga.Selection(
            items=self.builder.FORCE_PROVIDER_CHOICES,
            value="harmonic",
            on_change=self.on_force_provider_change,
            style=Pack(width=180),
        )
        row.add(self.force_provider_selection)
        outer.add(row)

        self.force_options_container = toga.Box(style=Pack(direction=COLUMN))
        outer.add(self.force_options_container)
        return outer

    def make_output_box(self) -> toga.Box:
        outer = self.make_section("Output")
        self.trajectory_input = self.make_text_row(outer, "Trajectory", "TRAJEC.xyz", "TRAJEC.xyz")
        self.log_input = self.make_text_row(outer, "Log", "<xyzname>_gqteaMD.log", "")
        outer.add(
            toga.Label(
                "GEOMETRY is written automatically at every calculation step with positions, velocities, and forces.",
                style=Pack(margin_bottom=6),
            )
        )
        self.log_interval_input = self.make_text_row(outer, "Log interval", placeholder="Write LOG every N calculation steps. Default value: 1",)
        self.velocity_trajectory_input = self.make_text_row(
            outer, "Velocity trajectory", "Optional, e.g. TRAJEC.vel (frames every log interval)", ""
        )
        self.force_trajectory_input = self.make_text_row(
            outer, "Force trajectory", "Optional, e.g. TRAJEC.for (frames every log interval)", ""
        )
        wrap_row = toga.Box(style=Pack(direction=ROW, margin_bottom=6))
        wrap_row.add(toga.Label("Wrap trajectory", style=Pack(width=130, margin_top=6)))
        self.wrap_trajectory_selection = toga.Selection(items=self.builder.BOOL_CHOICES, value="false", style=Pack(width=80))
        wrap_row.add(self.wrap_trajectory_selection)
        outer.add(wrap_row)
        pressure_row = toga.Box(style=Pack(direction=ROW, margin_bottom=6))
        pressure_row.add(toga.Label("Log pressure", style=Pack(width=130, margin_top=6)))
        self.log_pressure_selection = toga.Selection(items=self.builder.BOOL_CHOICES, value="false", style=Pack(width=80))
        pressure_row.add(self.log_pressure_selection)
        outer.add(pressure_row)
        outer.add(
            toga.Label(
                "Wrap trajectory true keeps atoms inside the cell; false writes unwrapped coordinates.",
                style=Pack(margin_bottom=6),
            )
        )
        return outer

    def make_restart_box(self) -> toga.Box:
        outer = self.make_section("Restart")
        row = toga.Box(style=Pack(direction=ROW, margin_bottom=6))
        row.add(toga.Label("Include restart", style=Pack(width=130, margin_top=6)))
        self.include_restart_selection = toga.Selection(items=self.builder.BOOL_CHOICES, value="true", style=Pack(width=80))
        row.add(self.include_restart_selection)
        outer.add(row)
        self.restart_path_input = self.make_text_row(outer, "Restart path", "RESTART", "RESTART")
        self.restart_interval_input = self.make_text_row(
            outer,
            "Interval",
            placeholder="Write RESTART every N calculation steps. Default value: 5",
        )

        restart_row = toga.Box(style=Pack(direction=ROW, margin_bottom=6))
        restart_row.add(toga.Label("resume_from_RESTART", style=Pack(width=170, margin_top=6)))
        self.restart_resume_selection = toga.Selection(items=self.builder.BOOL_CHOICES, value="false", style=Pack(width=80))
        restart_row.add(self.restart_resume_selection)
        outer.add(restart_row)

        geometry_row = toga.Box(style=Pack(direction=ROW, margin_bottom=6))
        geometry_row.add(toga.Label("resume_from_GEOMETRY", style=Pack(width=170, margin_top=6)))
        self.restart_outputs_selection = toga.Selection(items=self.builder.BOOL_CHOICES, value="false", style=Pack(width=80))
        geometry_row.add(self.restart_outputs_selection)
        outer.add(geometry_row)
        return outer

    def rebuild_force_options(self):
        self.force_options_container.clear()
        force_type = self.force_provider_selection.value or "harmonic"
        if force_type == "harmonic":
            self.harmonic_k_input = self.make_text_row(
                self.force_options_container,
                "k eV/angstrom2",
                "0.1",
                "0.1",
            )
        elif force_type == "uff":
            self.uff_bond_detection_scale_input = self.make_text_row(
                self.force_options_container,
                "Bond scale",
                "1.2",
                "1.2",
            )
            self.uff_cutoff_input = self.make_text_row(
                self.force_options_container,
                "Cutoff",
                "Optional, e.g. 10.0",
                "10.0",
            )
            self.uff_atom_types_input = self.make_text_row(
                self.force_options_container,
                "Atom types",
                "Optional comma-separated explicit UFF types",
                "",
            )
            self.uff_charges_input = self.make_text_row(
                self.force_options_container,
                "Charges",
                "Optional comma-separated charges, one per atom",
                "",
            )
            self.uff_electrostatics_selection = self.make_selection_row(
                self.force_options_container,
                "Electrostatics",
                self.builder.UFF_ELECTROSTATICS_CHOICES,
                "auto",
            )
            self.uff_nonbonded_exclusions_selection = self.make_selection_row(
                self.force_options_container,
                "Exclusions",
                self.builder.UFF_EXCLUSION_CHOICES,
                "exclude_12_13",
            )
            scale_row = toga.Box(style=Pack(direction=ROW, margin_bottom=6))
            scale_row.add(toga.Label("1-4 scales", style=Pack(width=130, margin_top=6)))
            self.uff_lj_14_scale_input = toga.TextInput(value="1.0", placeholder="LJ", style=Pack(width=90, margin_right=8))
            self.uff_electrostatic_14_scale_input = toga.TextInput(
                value="1.0",
                placeholder="Coulomb",
                style=Pack(width=90, margin_right=18),
            )
            scale_row.add(self.uff_lj_14_scale_input)
            scale_row.add(self.uff_electrostatic_14_scale_input)
            scale_row.add(toga.Label("LJ cutoff", style=Pack(width=70, margin_top=6)))
            self.uff_lj_cutoff_mode_selection = toga.Selection(
                items=self.builder.UFF_LJ_CUTOFF_CHOICES,
                value="plain",
                style=Pack(width=100),
            )
            scale_row.add(self.uff_lj_cutoff_mode_selection)
            self.force_options_container.add(scale_row)
            coulomb_row = toga.Box(style=Pack(direction=ROW, margin_bottom=6))
            coulomb_row.add(toga.Label("Coulomb", style=Pack(width=130, margin_top=6)))
            self.uff_coulomb_selection = toga.Selection(
                items=self.builder.UFF_COULOMB_CHOICES,
                value="plain",
                style=Pack(width=90, margin_right=8),
            )
            self.uff_dsf_alpha_input = toga.TextInput(value="0.2", placeholder="DSF alpha 1/A", style=Pack(width=100))
            coulomb_row.add(self.uff_coulomb_selection)
            coulomb_row.add(self.uff_dsf_alpha_input)
            self.force_options_container.add(coulomb_row)
            self.uff_tail_selection = self.make_selection_row(
                self.force_options_container, "Tail correction", self.builder.BOOL_CHOICES, "false"
            )
            neighbor_row = toga.Box(style=Pack(direction=ROW, margin_bottom=6))
            neighbor_row.add(toga.Label("Neighbor list", style=Pack(width=130, margin_top=6)))
            self.uff_use_neighbor_list_selection = toga.Selection(
                items=self.builder.BOOL_CHOICES,
                value="true",
                style=Pack(width=90, margin_right=8),
            )
            self.uff_neighbor_skin_input = toga.TextInput(
                value="2.0",
                placeholder="Skin A",
                style=Pack(width=100),
            )
            neighbor_row.add(self.uff_use_neighbor_list_selection)
            neighbor_row.add(self.uff_neighbor_skin_input)
            self.force_options_container.add(neighbor_row)
            bond_orders_label = toga.Label("Bond-order TOML lines", style=Pack(margin_bottom=4))
            self.force_options_container.add(bond_orders_label)
            self.uff_bond_orders_text = toga.MultilineTextInput(style=Pack(height=80, margin_bottom=8))
            self.uff_bond_orders_text.placeholder = (
                "Optional example:\n"
                "bond_orders = [\n"
                "  { atoms = [0, 1], order = 2.0 },\n"
                "]"
            )
            self.force_options_container.add(self.uff_bond_orders_text)
            topology_label = toga.Label("Topology TOML lines", style=Pack(margin_bottom=4))
            self.force_options_container.add(topology_label)
            self.uff_topology_text = toga.MultilineTextInput(style=Pack(height=120, margin_bottom=8))
            self.uff_topology_text.placeholder = (
                "Optional examples:\n"
                "bonds = [{ atoms = [0, 1], order = 1.0 }]\n"
                "angles = [{ atoms = [1, 0, 2] }]\n"
                "torsions = []\n"
                "inversions = []"
            )
            self.force_options_container.add(self.uff_topology_text)
        elif force_type == "gaussian":
            self.gaussian_command_selection = self.make_selection_row(
                self.force_options_container,
                "Command",
                self.builder.GAUSSIAN_COMMAND_CHOICES,
                "g16",
                self.on_gaussian_choice_change,
            )
            self.gaussian_command_custom_input = self.make_text_row(
                self.force_options_container,
                "Custom command",
                "Linux executable name or full path, e.g. /usr/local/g16/g16",
                "",
            )
            self.gaussian_route_selection = self.make_selection_row(
                self.force_options_container,
                "Route",
                self.builder.ROUTE_CHOICES,
                "# B3LYP/6-31G(d) Force NoSymm SCF=Tight",
                self.on_gaussian_choice_change,
            )
            self.gaussian_route_custom_input = self.make_text_row(
                self.force_options_container,
                "Custom route",
                "# method/basis Force NoSymm SCF=Tight",
                "",
            )
            charge_row = toga.Box(style=Pack(direction=ROW, margin_bottom=6))
            charge_row.add(toga.Label("Charge/mult", style=Pack(width=130, margin_top=6)))
            self.gaussian_charge_input = toga.TextInput(value="0", style=Pack(width=80, margin_right=8))
            self.gaussian_multiplicity_input = toga.TextInput(value="1", style=Pack(width=80, margin_right=18))
            charge_row.add(self.gaussian_charge_input)
            charge_row.add(self.gaussian_multiplicity_input)
            charge_row.add(toga.Label("nproc", style=Pack(width=50, margin_top=6)))
            self.gaussian_nproc_input = toga.TextInput(value="4", style=Pack(width=80))
            charge_row.add(self.gaussian_nproc_input)
            self.force_options_container.add(charge_row)
            self.gaussian_workdir_input = self.make_text_row(
                self.force_options_container,
                "Workdir",
                "gaussian_steps",
                "gaussian_steps",
            )
            self.gaussian_chk_input = self.make_text_row(
                self.force_options_container,
                "chk file",
                "Optional note, e.g. step.chk",
                "",
            )
            self.gaussian_memory_input = self.make_text_row(
                self.force_options_container,
                "Memory",
                "Optional, e.g. 4GB",
                "",
            )
            self.gaussian_reuse_guess_selection = self.make_selection_row(
                self.force_options_container,
                "Reuse SCF guess",
                self.builder.BOOL_CHOICES,
                "true",
            )
            self.on_gaussian_choice_change(None)
        elif force_type == "xtb":
            self.xtb_method_selection = self.make_selection_row(
                self.force_options_container,
                "Method",
                self.builder.XTB_METHOD_CHOICES,
                "GFN2-xTB",
                self.on_xtb_choice_change,
            )
            self.xtb_method_custom_input = self.make_text_row(
                self.force_options_container,
                "Custom method",
                "Custom xTB method name",
                "",
            )
            self.xtb_command_input = self.make_text_row(
                self.force_options_container,
                "Command",
                "xtb (conda environment), a full Linux path, or blank for xtb-python",
                "xtb",
            )
            xtb_charge_row = toga.Box(style=Pack(direction=ROW, margin_bottom=6))
            xtb_charge_row.add(toga.Label("Charge/mult", style=Pack(width=130, margin_top=6)))
            self.xtb_charge_input = toga.TextInput(value="0", style=Pack(width=80, margin_right=8))
            self.xtb_multiplicity_input = toga.TextInput(value="1", style=Pack(width=80, margin_right=18))
            xtb_charge_row.add(self.xtb_charge_input)
            xtb_charge_row.add(self.xtb_multiplicity_input)
            xtb_charge_row.add(toga.Label("max iter", style=Pack(width=70, margin_top=6)))
            self.xtb_max_iterations_input = toga.TextInput(value="250", style=Pack(width=80))
            xtb_charge_row.add(self.xtb_max_iterations_input)
            self.force_options_container.add(xtb_charge_row)
            xtb_numeric_row = toga.Box(style=Pack(direction=ROW, margin_bottom=6))
            xtb_numeric_row.add(toga.Label("Acc/temp K", style=Pack(width=130, margin_top=6)))
            self.xtb_accuracy_input = toga.TextInput(value="1.0", style=Pack(width=90, margin_right=8))
            self.xtb_electronic_temperature_input = toga.TextInput(value="300.0", style=Pack(width=100, margin_right=18))
            xtb_numeric_row.add(self.xtb_accuracy_input)
            xtb_numeric_row.add(self.xtb_electronic_temperature_input)
            xtb_numeric_row.add(toga.Label("OMP threads", style=Pack(width=90, margin_top=6)))
            self.xtb_omp_num_threads_input = toga.TextInput(value="1", style=Pack(width=70))
            xtb_numeric_row.add(self.xtb_omp_num_threads_input)
            self.force_options_container.add(xtb_numeric_row)
            self.xtb_solvent_input = self.make_text_row(
                self.force_options_container,
                "Solvent",
                "none, water, methanol, ...",
                "none",
            )
            self.xtb_cache_api_selection = self.make_selection_row(
                self.force_options_container,
                "Cache API",
                self.builder.BOOL_CHOICES,
                "true",
            )
            self.xtb_use_unwrapped_positions_selection = self.make_selection_row(
                self.force_options_container,
                "Unwrapped pos",
                self.builder.BOOL_CHOICES,
                "true",
            )
            self.force_options_container.add(
                toga.Label(
                    "xTB provides potential energy and atomic forces for gqteaMD propagation.",
                    style=Pack(margin_bottom=6),
                )
            )
            self.on_xtb_choice_change(None)
        elif force_type == "classical":
            self.classical_mode_selection = self.make_selection_row(
                self.force_options_container, "Mode", self.builder.CLASSICAL_MODE_CHOICES, "legacy"
            )
            self.classical_energy_unit_selection = self.make_selection_row(
                self.force_options_container, "Energy unit", self.builder.CLASSICAL_ENERGY_UNIT_CHOICES, "eV"
            )
            self.classical_cutoff_input = self.make_text_row(
                self.force_options_container,
                "Cutoff",
                "Optional, e.g. 10.0",
                "10.0",
            )
            self.classical_neighbor_skin_input = self.make_text_row(
                self.force_options_container,
                "Neighbor skin",
                "Verlet-list skin in angstrom, used with a cutoff",
                "2.0",
            )
            self.classical_tail_selection = self.make_selection_row(
                self.force_options_container, "Tail correction", self.builder.BOOL_CHOICES, "false"
            )
            self.classical_lj_cutoff_mode_selection = self.make_selection_row(
                self.force_options_container, "LJ cutoff mode", self.builder.UFF_LJ_CUTOFF_CHOICES, "plain"
            )
            self.classical_exclude_bonded_selection = self.make_selection_row(
                self.force_options_container,
                "Exclude bonded",
                self.builder.BOOL_CHOICES,
                "true",
            )
            self.classical_nonbonded_exclusions_selection = self.make_selection_row(
                self.force_options_container, "Exclusions", self.builder.UFF_EXCLUSION_CHOICES, "exclude_12_13"
            )
            scale_row = toga.Box(style=Pack(direction=ROW, margin_bottom=6))
            scale_row.add(toga.Label("1-4 scales", style=Pack(width=130, margin_top=6)))
            self.classical_lj_14_scale_input = toga.TextInput(
                value="0.5", placeholder="LJ", style=Pack(width=90, margin_right=8)
            )
            scale_row.add(self.classical_lj_14_scale_input)
            self.classical_electrostatic_14_scale_input = toga.TextInput(
                value="0.5", placeholder="Coulomb", style=Pack(width=90)
            )
            scale_row.add(self.classical_electrostatic_14_scale_input)
            self.force_options_container.add(scale_row)
            self.classical_atom_types_input = self.make_text_row(
                self.force_options_container,
                "Atom types",
                "Optional comma-separated atom types",
                "",
            )
            self.classical_atom_types_repeat_selection = self.make_selection_row(
                self.force_options_container, "Atom types repeat", self.builder.BOOL_CHOICES, "false"
            )
            self.classical_detect_bonds_selection = self.make_selection_row(
                self.force_options_container, "Detect bonds", self.builder.BOOL_CHOICES, "false"
            )
            self.classical_combining_rule_selection = self.make_selection_row(
                self.force_options_container, "Combining rule", self.builder.CLASSICAL_COMBINING_CHOICES, "lorentz-berthelot"
            )
            self.classical_type_charges_input = self.make_text_row(
                self.force_options_container,
                "Type charges",
                "Force-field mode, e.g. OW=-0.834, HW=0.417",
                "",
            )
            coulomb_row = toga.Box(style=Pack(direction=ROW, margin_bottom=6))
            coulomb_row.add(toga.Label("Coulomb", style=Pack(width=130, margin_top=6)))
            self.classical_coulomb_selection = toga.Selection(
                items=self.builder.UFF_COULOMB_CHOICES,
                value="plain",
                style=Pack(width=120, margin_right=8),
            )
            coulomb_row.add(self.classical_coulomb_selection)
            self.classical_dsf_alpha_input = toga.TextInput(
                value="0.2", placeholder="DSF alpha (1/A)", style=Pack(width=120)
            )
            coulomb_row.add(self.classical_dsf_alpha_input)
            self.force_options_container.add(coulomb_row)
            self.classical_missing_dihedrals_selection = self.make_selection_row(
                self.force_options_container,
                "Missing dihedrals",
                self.builder.CLASSICAL_MISSING_DIHEDRAL_CHOICES,
                "error",
            )
            bonds_label = toga.Label("Bonds TOML lines", style=Pack(margin_bottom=4))
            self.force_options_container.add(bonds_label)
            self.classical_bonds_text = toga.MultilineTextInput(style=Pack(height=95, margin_bottom=8))
            self.classical_bonds_text.placeholder = (
                "Example:\n"
                "bonds = [\n"
                "  { atoms = [0, 1], k_ev_per_angstrom2 = 45.0, r0_angstrom = 0.9572 },\n"
                "]"
            )
            self.force_options_container.add(self.classical_bonds_text)
            lj_label = toga.Label("Force-field tables (TOML)", style=Pack(margin_bottom=4))
            self.force_options_container.add(lj_label)
            self.classical_lj_text = toga.MultilineTextInput(style=Pack(height=200, margin_bottom=8))
            self.classical_lj_text.placeholder = (
                "# Values below are in kcal/mol: set the Energy unit to kcal/mol.\n"
                "[force_provider.lennard_jones.OW]\n"
                "epsilon = 0.1521\n"
                "sigma_angstrom = 3.1507\n"
                "\n"
                "[force_provider.bond_types.\"OW-HW\"]\n"
                "k = 1106.0\n"
                "r0 = 0.9572\n"
                "\n"
                "[force_provider.angle_types.\"HW-OW-HW\"]\n"
                "k = 200.0\n"
                "theta0 = 104.52\n"
                "\n"
                "[force_provider.dihedral_types.\"X-CT-CT-X\"]\n"
                "opls = [0.0, 0.0, 0.3, 0.0]"
            )
            self.force_options_container.add(self.classical_lj_text)

    def make_section(self, title: str) -> toga.Box:
        outer = toga.Box(style=Pack(direction=COLUMN, margin_bottom=14))
        outer.add(toga.Label(title, style=Pack(font_weight="bold", margin_bottom=6)))
        return outer

    def make_text_row(self, parent: toga.Box, label_text: str, placeholder: str, value: str = "") -> toga.TextInput:
        row = toga.Box(style=Pack(direction=ROW, margin_bottom=6))
        row.add(toga.Label(label_text, style=Pack(width=130, margin_top=6)))
        widget = toga.TextInput(value=value, placeholder=placeholder, style=Pack(flex=1))
        row.add(widget)
        parent.add(row)
        return widget

    def make_selection_row(
        self,
        parent: toga.Box,
        label_text: str,
        items: list[str],
        value: str,
        on_change=None,
    ) -> toga.Selection:
        row = toga.Box(style=Pack(direction=ROW, margin_bottom=6))
        row.add(toga.Label(label_text, style=Pack(width=130, margin_top=6)))
        widget = toga.Selection(items=items, value=value, on_change=on_change, style=Pack(width=280))
        row.add(widget)
        parent.add(row)
        return widget

    def set_action_buttons_enabled(self, enabled: bool):
        for button in self.action_buttons:
            button.enabled = enabled

    def on_force_provider_change(self, widget):
        del widget
        self.rebuild_force_options()

    def on_gaussian_choice_change(self, widget):
        del widget
        command_is_custom = (self.gaussian_command_selection.value or "") == "Custom"
        route_is_custom = (self.gaussian_route_selection.value or "") == "Custom"
        self.gaussian_command_custom_input.enabled = command_is_custom
        self.gaussian_route_custom_input.enabled = route_is_custom
        if not command_is_custom:
            self.gaussian_command_custom_input.value = ""
        if not route_is_custom:
            self.gaussian_route_custom_input.value = ""

    def on_xtb_choice_change(self, widget):
        del widget
        method_is_custom = (self.xtb_method_selection.value or "") == "Custom"
        self.xtb_method_custom_input.enabled = method_is_custom
        if not method_is_custom:
            self.xtb_method_custom_input.value = ""

    async def open_xyz_file(self, widget):
        del widget
        self.set_action_buttons_enabled(False)
        try:
            file = await self.main_window.dialog(
                toga.OpenFileDialog(title="Select gqteaMD starting XYZ file", file_types=["xyz"])
            )
            if not file:
                return
            self.xyz_path_input.value = str(file)
            self.log_input.value = self.builder.default_log_name(str(file))
            atom_count, comment = self.builder.inspect_xyz(str(file))
            self.xyz_status_label.text = f"Loaded XYZ: {file} | Atoms: {atom_count} | Comment: {comment}"
        except Exception as exc:
            await self.main_window.dialog(toga.ErrorDialog(title="XYZ read error", message=str(exc)))
        finally:
            self.set_action_buttons_enabled(True)

    async def clear_form(self, widget):
        del widget
        self.xyz_path_input.value = ""
        self.xyz_status_label.text = "No XYZ file loaded."
        self.output_name_input.value = ""
        self.cell_a_input.value = "20.0"
        self.cell_b_input.value = "20.0"
        self.cell_c_input.value = "20.0"
        self.timestep_input.value = "0.5"
        self.steps_input.value = "100"
        self.temperature_input.value = ""
        self.seed_input.value = ""
        self.remove_com_selection.value = "true"
        self.thermostat_selection.value = "none"
        self.thermostat_tau_input.value = "100.0"
        self.thermostat_chain_input.value = "3"
        self.barostat_selection.value = "none"
        self.pressure_input.value = "1.0"
        self.barostat_tau_input.value = "2000.0"
        self.barostat_compressibility_input.value = "4.5e-5"
        self.barostat_interval_input.value = "10"
        self.constrain_h_bonds_selection.value = "false"
        self.force_provider_selection.value = "harmonic"
        self.rebuild_force_options()
        self.trajectory_input.value = "TRAJEC.xyz"
        self.log_input.value = ""
        self.log_interval_input.value = "1"
        self.velocity_trajectory_input.value = ""
        self.force_trajectory_input.value = ""
        self.wrap_trajectory_selection.value = "false"
        self.log_pressure_selection.value = "false"
        self.include_restart_selection.value = "true"
        self.restart_path_input.value = "RESTART"
        self.restart_interval_input.value = ""
        self.restart_resume_selection.value = "false"
        self.restart_outputs_selection.value = "false"

    def collect_payload(self) -> Dict[str, Any]:
        force_type = self.force_provider_selection.value or "harmonic"
        payload: Dict[str, Any] = {
            "xyz": self.xyz_path_input.value or "",
            "cell_a": self.cell_a_input.value or "",
            "cell_b": self.cell_b_input.value or "",
            "cell_c": self.cell_c_input.value or "",
            "timestep_fs": self.timestep_input.value or "",
            "steps": self.steps_input.value or "",
            "temperature_K": self.temperature_input.value or "",
            "seed": self.seed_input.value or "",
            "remove_com_motion": self.remove_com_selection.value or "true",
            "thermostat": self.thermostat_selection.value or "none",
            "thermostat_tau_fs": self.thermostat_tau_input.value or "100.0",
            "thermostat_chain_length": self.thermostat_chain_input.value or "3",
            "barostat": self.barostat_selection.value or "none",
            "pressure_bar": self.pressure_input.value or "1.0",
            "barostat_tau_fs": self.barostat_tau_input.value or "2000.0",
            "barostat_compressibility": self.barostat_compressibility_input.value or "4.5e-5",
            "barostat_interval": self.barostat_interval_input.value or "10",
            "constrain_h_bonds": self.constrain_h_bonds_selection.value or "false",
            "force_type": force_type,
            "trajectory": self.trajectory_input.value or "TRAJEC.xyz",
            "log": self.log_input.value or "",
            "log_interval": self.log_interval_input.value or "1",
            "velocity_trajectory": self.velocity_trajectory_input.value or "",
            "force_trajectory": self.force_trajectory_input.value or "",
            "wrap_trajectory": self.wrap_trajectory_selection.value or "false",
            "log_pressure": self.log_pressure_selection.value or "false",
            "include_restart": self.include_restart_selection.value or "false",
            "restart_path": self.restart_path_input.value or "RESTART",
            "restart_interval": self.restart_interval_input.value or "5",
            "restart_resume_from_RESTART": self.restart_resume_selection.value or "false",
            "restart_resume_from_GEOMETRY": self.restart_outputs_selection.value or "false",
        }
        if force_type == "harmonic":
            payload["harmonic_k"] = self.harmonic_k_input.value or "0.1"
        elif force_type == "uff":
            payload["uff_bond_detection_scale"] = self.uff_bond_detection_scale_input.value or "1.2"
            payload["uff_cutoff_angstrom"] = self.uff_cutoff_input.value or ""
            payload["uff_atom_types"] = self.uff_atom_types_input.value or ""
            payload["uff_charges"] = self.uff_charges_input.value or ""
            payload["uff_electrostatics"] = self.uff_electrostatics_selection.value or "auto"
            payload["uff_nonbonded_exclusions"] = self.uff_nonbonded_exclusions_selection.value or "exclude_12_13"
            payload["uff_lj_14_scale"] = self.uff_lj_14_scale_input.value or "1.0"
            payload["uff_electrostatic_14_scale"] = self.uff_electrostatic_14_scale_input.value or "1.0"
            payload["uff_lj_cutoff_mode"] = self.uff_lj_cutoff_mode_selection.value or "plain"
            payload["uff_coulomb"] = self.uff_coulomb_selection.value or "plain"
            payload["uff_dsf_alpha"] = self.uff_dsf_alpha_input.value or "0.2"
            payload["uff_tail_correction"] = self.uff_tail_selection.value or "false"
            payload["uff_use_neighbor_list"] = self.uff_use_neighbor_list_selection.value or "true"
            payload["uff_neighbor_skin_angstrom"] = self.uff_neighbor_skin_input.value or "2.0"
            payload["uff_bond_orders_text"] = self.uff_bond_orders_text.value or ""
            payload["uff_topology_text"] = self.uff_topology_text.value or ""
        elif force_type == "xtb":
            payload["xtb_method"] = self.xtb_method_selection.value or "GFN2-xTB"
            payload["xtb_method_custom"] = self.xtb_method_custom_input.value or ""
            payload["xtb_command"] = self.xtb_command_input.value or ""
            payload["xtb_charge"] = self.xtb_charge_input.value or "0"
            payload["xtb_multiplicity"] = self.xtb_multiplicity_input.value or "1"
            payload["xtb_accuracy"] = self.xtb_accuracy_input.value or "1.0"
            payload["xtb_electronic_temperature"] = self.xtb_electronic_temperature_input.value or "300.0"
            payload["xtb_max_iterations"] = self.xtb_max_iterations_input.value or "250"
            payload["xtb_omp_num_threads"] = self.xtb_omp_num_threads_input.value or "1"
            payload["xtb_solvent"] = self.xtb_solvent_input.value or "none"
            payload["xtb_cache_api"] = self.xtb_cache_api_selection.value or "true"
            payload["xtb_use_unwrapped_positions"] = self.xtb_use_unwrapped_positions_selection.value or "true"
        elif force_type == "gaussian":
            payload["gaussian_command"] = self.gaussian_command_selection.value or "g16"
            payload["gaussian_command_custom"] = self.gaussian_command_custom_input.value or ""
            payload["gaussian_route"] = self.gaussian_route_selection.value or "# B3LYP/6-31G(d) Force NoSymm SCF=Tight"
            payload["gaussian_route_custom"] = self.gaussian_route_custom_input.value or ""
            payload["gaussian_charge"] = self.gaussian_charge_input.value or "0"
            payload["gaussian_multiplicity"] = self.gaussian_multiplicity_input.value or "1"
            payload["gaussian_nproc"] = self.gaussian_nproc_input.value or ""
            payload["gaussian_workdir"] = self.gaussian_workdir_input.value or "gaussian_steps"
            payload["gaussian_chk"] = self.gaussian_chk_input.value or ""
            payload["gaussian_memory"] = self.gaussian_memory_input.value or ""
            payload["gaussian_reuse_guess"] = self.gaussian_reuse_guess_selection.value or "true"
        elif force_type == "classical":
            payload["classical_mode"] = self.classical_mode_selection.value or "legacy"
            payload["classical_energy_unit"] = self.classical_energy_unit_selection.value or "eV"
            payload["classical_lj_cutoff_mode"] = self.classical_lj_cutoff_mode_selection.value or "plain"
            payload["classical_nonbonded_exclusions"] = (
                self.classical_nonbonded_exclusions_selection.value or "exclude_12_13"
            )
            payload["classical_lj_14_scale"] = self.classical_lj_14_scale_input.value or "0.5"
            payload["classical_electrostatic_14_scale"] = self.classical_electrostatic_14_scale_input.value or "0.5"
            payload["classical_atom_types_repeat"] = self.classical_atom_types_repeat_selection.value or "false"
            payload["classical_detect_bonds"] = self.classical_detect_bonds_selection.value or "false"
            payload["classical_combining_rule"] = self.classical_combining_rule_selection.value or "lorentz-berthelot"
            payload["classical_type_charges"] = self.classical_type_charges_input.value or ""
            payload["classical_coulomb"] = self.classical_coulomb_selection.value or "plain"
            payload["classical_dsf_alpha"] = self.classical_dsf_alpha_input.value or "0.2"
            payload["classical_missing_dihedrals"] = self.classical_missing_dihedrals_selection.value or "error"
            payload["classical_cutoff_angstrom"] = self.classical_cutoff_input.value or ""
            payload["classical_neighbor_skin_angstrom"] = self.classical_neighbor_skin_input.value or "2.0"
            payload["classical_tail_correction"] = self.classical_tail_selection.value or "false"
            payload["classical_exclude_bonded"] = self.classical_exclude_bonded_selection.value or "true"
            payload["classical_atom_types"] = self.classical_atom_types_input.value or ""
            payload["classical_bonds_text"] = self.classical_bonds_text.value or ""
            payload["classical_lj_text"] = self.classical_lj_text.value or ""
        return payload

    async def preview_toml(self, widget):
        del widget
        try:
            payload = self.collect_payload()
            text = self.builder.generate_toml(payload)
            preview_window = toga.Window(title="gqteaMD TOML preview", size=(900, 720))
            preview_box = toga.Box(style=Pack(direction=COLUMN, flex=1, margin=10))
            preview_scroll = toga.ScrollContainer(style=Pack(flex=1))
            preview_text = toga.MultilineTextInput(value=text, readonly=True, style=Pack(flex=1))
            preview_scroll.content = preview_text
            preview_box.add(preview_scroll)
            preview_window.content = preview_box
            preview_window.show()
            self.preview_window = preview_window
        except Exception as exc:
            await self.main_window.dialog(toga.ErrorDialog(title="Preview error", message=str(exc)))

    async def save_toml(self, widget):
        del widget
        try:
            payload = self.collect_payload()
            text = self.builder.generate_toml(payload)
            saved_path = self.builder.save_toml(payload, text, self.output_name_input.value or None)
            await self.main_window.dialog(
                toga.InfoDialog(title="TOML saved", message=f"gqteaMD input saved to:\n{saved_path}")
            )
        except Exception as exc:
            await self.main_window.dialog(toga.ErrorDialog(title="Save error", message=str(exc)))

    async def show_manual_notes(self, widget):
        del widget
        if self.help_window is not None and not getattr(self.help_window, "closed", False):
            self.help_window.show()
            return
        self.help_window = toga.Window(title="gqteaMD input builder notes", size=(820, 560))
        help_box = toga.Box(style=Pack(direction=COLUMN, margin=10, flex=1))
        help_text = toga.MultilineTextInput(
            value=self.builder.MANUAL_SUMMARY,
            readonly=True,
            style=Pack(flex=1),
        )
        help_box.add(help_text)
        self.help_window.content = help_box
        self.help_window.show()


class GqteaMDInputBuilderApp(toga.App):
    """Standalone wrapper app for the gqteaMD input builder."""

    def startup(self):
        self.ui = GqteaMDInputBuilderUI(app=self)
        self.main_window = self.ui.main_window


def main():
    return GqteaMDInputBuilderApp("gqteaMD Input Builder", "br.ueg.gqtea.gqteamdinput")


if __name__ == "__main__":
    app = main()
    app.main_loop()
