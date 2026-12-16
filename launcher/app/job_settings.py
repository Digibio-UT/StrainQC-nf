"""Check the job settings a client sends before they reach the pipeline.

The pipeline writes many settings into the shell scripts of its tasks, so a value such as
"1; some command" would run on the compute node. Only values that match the type and limits in
nextflow_schema.json (the same file the Seqera launch form uses) are passed on. main.nf repeats
the check for runs that do not come through this launcher.
"""
import json
import math
from functools import lru_cache
from pathlib import Path

SCHEMA_FILE = Path(__file__).resolve().parents[2] / "nextflow_schema.json"


@lru_cache(maxsize=1)
def _schema_props() -> dict:
    props = {}
    for group in json.loads(SCHEMA_FILE.read_text())["$defs"].values():
        props.update(group["properties"])
    return props


def _problem(value, rule: dict):
    """Why `value` breaks `rule`, or None. A free-text setting without fixed choices is refused."""
    kind = rule.get("type")
    if kind == "boolean":
        return None if isinstance(value, bool) else "must be true or false"
    if kind in ("integer", "number"):
        # bool is a subclass of int in Python; JSON as read by Python may also hold NaN / Infinity.
        ok = isinstance(value, int if kind == "integer" else (int, float)) and not isinstance(value, bool)
        if not ok or not math.isfinite(value):
            return "must be a whole number" if kind == "integer" else "must be a number"
        if "minimum" in rule and value < rule["minimum"]:
            return f"must be at least {rule['minimum']}"
        if "maximum" in rule and value > rule["maximum"]:
            return f"must be at most {rule['maximum']}"
        return None
    if "enum" in rule:
        return None if value in rule["enum"] else f"must be one of: {', '.join(rule['enum'])}"
    return "cannot be set here"


def checked_settings(options: dict, allowed) -> dict:
    """The entries of `options` named in `allowed`, checked. Unset (None) and unknown ones are
    left out. Raises ValueError naming the first bad setting."""
    out = {}
    for name in sorted(allowed):
        value = (options or {}).get(name)
        if value is None:
            continue
        problem = _problem(value, _schema_props()[name])
        if problem:
            raise ValueError(f"Invalid setting {name}: {problem}")
        out[name] = value
    return out
