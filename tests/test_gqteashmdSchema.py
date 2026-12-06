"""gqteashmdKeywords.KEYS against gqteashmd 0.5.0's own schema (tools/export_gqteashmd_schema.py).

The export was taken from the gqteashmd 0.5.0 development environment's install (2026-12-06; the
release environment's export is to be checked identical). The [geometry] table of 0.5.0 is four
sub-tables of name -> atom numbers, not fixed keys, so it is compared on its own
(test_the_geometry_table_is_four_dicts_of_atom_numbers); KEYS covers the other tables.
"""
import json
from pathlib import Path

import gqteashmdKeywords as gk

EXPORT = json.loads((Path(__file__).parent / "data" / "gqteashmd"
                     / f"schema_{gk.GQTEASHMD_VERSION}.json").read_text(encoding="utf-8"))
EXPORT_TYPE = {gk.INT: "int", gk.FLOAT: "float", gk.STR: "str", gk.PATH: "path",
               gk.GEOMETRY: "path", gk.BOOL: "bool", gk.CHOICE: "choice", gk.STATES: "list[str]",
               gk.STAGES: "list[str]", gk.WINDOW: "tuple[float, float]"}
# gqteashmd requires these keys (no default) or, for functional, defaults to None and requires it
# for tda/tddft; the builder fills the form with its own defaults (spec table 2.1).
OWN_DEFAULTS = {"project.name", "project.directory", "molecule.geometry", "resources.total_cores",
                "resources.total_memory_mb", "electronic.method", "electronic.basis",
                "electronic.functional", "electronic.singlets", "electronic.casscf.ncas",
                "electronic.casscf.nelecas", "dynamics.tmax_fs", "dynamics.n_steps"}


def exported():
    return {f"{table}.{key}": entry for table, keys in EXPORT["tables"].items()
            if table != "geometry" for key, entry in keys.items()}


def test_the_export_is_of_the_targeted_release():
    assert EXPORT["gqteashmd"].split(".dev")[0] == gk.GQTEASHMD_VERSION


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


def test_the_geometry_table_is_four_dicts_of_atom_numbers():
    table = EXPORT["tables"]["geometry"]
    assert list(table) == list(gk.GEOMETRY_KINDS)
    for kind, entry in table.items():
        assert entry["type"] == "dict[str, list[int]]" and not entry["required"], kind
        assert entry["default"] == {} and entry["bounds"] == {}, kind
    assert gk.GEOMETRY_ATOMS == {"bond": 2, "angle": 3, "dihedral": 4, "pyramid": 4}


def test_geometry_is_not_a_table_of_fixed_keys():
    assert "geometry" not in gk.TABLE_ORDER
    assert not gk.table_keys("geometry")
