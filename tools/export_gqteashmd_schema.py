"""Dev-time: export gqteashmd's input schema for the gqteashmd Input Builder's table test.

Never run by the suite. Run it in WSL, with the gqteashmd release the builder targets, from
venv/src (paths as WSL sees them):

    ~/release_check/0.5.0/env/bin/python tools/export_gqteashmd_schema.py \
        tests/data/gqteashmd/schema_0.5.0.json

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
    "geometry": (s.GeometrySection, ()),      # 0.5.0: four sub-tables of name -> atom numbers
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
    if origin is dict:
        return "dict[str, list[int]]", None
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
