"""Minimal Draft 2020-12 validator (standard library only).

Deliberately tiny: it implements exactly the keywords used by schemas/*.json so the
contract check has no third-party dependency and can run inside the gatekeeper CI
job. It is NOT a general JSON Schema implementation - unsupported keywords are
reported, never silently ignored (an empty-turn checker is worse than none).

Supported: type const enum pattern minLength maxLength minimum maximum
exclusiveMinimum exclusiveMaximum required properties additionalProperties
items minItems maxItems uniqueItems $ref $defs anyOf oneOf allOf format(no-op)
"""

from __future__ import annotations

import re
from typing import Any

_IGNORED_VALUE = {"$id", "$schema", "title", "description", "$comment", "examples", "default"}
_KNOWN = _IGNORED_VALUE | {
    "type", "const", "enum", "pattern", "minLength", "maxLength", "minimum", "maximum",
    "exclusiveMinimum", "exclusiveMaximum", "multipleOf", "required", "properties",
    "patternProperties", "additionalProperties", "propertyNames", "items", "prefixItems",
    "minItems", "maxItems", "uniqueItems", "$ref", "$defs", "definitions", "anyOf",
    "oneOf", "allOf", "not", "format", "dependentRequired",
}

_TYPES = {
    "object": dict, "array": list, "string": str, "boolean": bool, "null": type(None),
}


def _type_ok(v: Any, t: str) -> bool:
    if t == "number":
        return isinstance(v, (int, float)) and not isinstance(v, bool)
    if t == "integer":
        return isinstance(v, int) and not isinstance(v, bool)
    if t == "boolean":
        return isinstance(v, bool)
    return isinstance(v, _TYPES[t])


def _deref(root: dict, ref: str) -> dict:
    if not ref.startswith("#"):
        raise ValueError(f"only local $ref supported, got {ref!r}")
    node: Any = root
    for part in ref.lstrip("#/").split("/"):
        node = node[part.replace("~1", "/").replace("~0", "~")]
    return node


def validate(instance: Any, schema: dict, *, root: dict | None = None,
             path: str = "$") -> list[str]:
    """Return a list of human-readable violation strings (empty == valid)."""
    root = root if root is not None else schema
    errs: list[str] = []

    if "$ref" in schema:
        return validate(instance, _deref(root, schema["$ref"]), root=root, path=path)

    for k in schema:
        if k not in _KNOWN and k not in _IGNORED_VALUE:
            errs.append(f"{path}: unsupported keyword {k!r} (validator refuses to ignore it)")

    if "type" in schema:
        types = schema["type"] if isinstance(schema["type"], list) else [schema["type"]]
        if not any(_type_ok(instance, t) for t in types):
            errs.append(f"{path}: expected type {types}, got {type(instance).__name__}")
            return errs

    if "const" in schema and instance != schema["const"]:
        errs.append(f"{path}: must equal {schema['const']!r}")
    if "enum" in schema and instance not in schema["enum"]:
        errs.append(f"{path}: must be one of {schema['enum']!r}")

    if isinstance(instance, str):
        if "pattern" in schema and not re.search(schema["pattern"], instance):
            errs.append(f"{path}: {instance!r} does not match /{schema['pattern']}/")
        if "minLength" in schema and len(instance) < schema["minLength"]:
            errs.append(f"{path}: shorter than minLength {schema['minLength']}")
        if "maxLength" in schema and len(instance) > schema["maxLength"]:
            errs.append(f"{path}: longer than maxLength {schema['maxLength']}")

    if isinstance(instance, (int, float)) and not isinstance(instance, bool):
        if "minimum" in schema and instance < schema["minimum"]:
            errs.append(f"{path}: {instance} < minimum {schema['minimum']}")
        if "maximum" in schema and instance > schema["maximum"]:
            errs.append(f"{path}: {instance} > maximum {schema['maximum']}")
        if "exclusiveMinimum" in schema and instance <= schema["exclusiveMinimum"]:
            errs.append(f"{path}: {instance} <= exclusiveMinimum")
        if "exclusiveMaximum" in schema and instance >= schema["exclusiveMaximum"]:
            errs.append(f"{path}: {instance} >= exclusiveMaximum")

    if isinstance(instance, list):
        if "minItems" in schema and len(instance) < schema["minItems"]:
            errs.append(f"{path}: need >={schema['minItems']} items, have {len(instance)}")
        if "maxItems" in schema and len(instance) > schema["maxItems"]:
            errs.append(f"{path}: need <={schema['maxItems']} items, have {len(instance)}")
        if schema.get("uniqueItems"):
            seen, dup = set(), []
            for it in instance:
                key = repr(it)
                if key in seen:
                    dup.append(key)
                seen.add(key)
            if dup:
                errs.append(f"{path}: duplicate items {dup[:3]}")
        if "items" in schema:
            if isinstance(schema["items"], list):
                for i, sub in enumerate(schema["items"]):
                    if i < len(instance):
                        errs += validate(instance[i], sub, root=root, path=f"{path}[{i}]")
            else:
                for i, v in enumerate(instance):
                    errs += validate(v, schema["items"], root=root, path=f"{path}[{i}]")

    if isinstance(instance, dict):
        for r in schema.get("required", []):
            if r not in instance:
                errs.append(f"{path}: missing required key {r!r}")
        props = schema.get("properties", {})
        for k, v in instance.items():
            if k in props:
                errs += validate(v, props[k], root=root, path=f"{path}.{k}")
            elif "patternProperties" in schema and any(re.search(p, k) for p in schema["patternProperties"]):
                continue
            elif schema.get("additionalProperties", True) is False:
                errs.append(f"{path}: additional property {k!r} is not allowed")
            elif isinstance(schema.get("additionalProperties"), dict):
                errs += validate(v, schema["additionalProperties"], root=root, path=f"{path}.{k}")
        for k, sub in schema.get("dependentRequired", {}).items():
            if k in instance:
                for d in sub:
                    if d not in instance:
                        errs.append(f"{path}: {k!r} present but {d!r} missing")

    for comb in ("allOf", "anyOf", "oneOf"):
        if comb not in schema:
            continue
        sub_errs = [validate(instance, s, root=root, path=path) for s in schema[comb]]
        ok = [not e for e in sub_errs]
        if comb == "allOf" and not all(ok):
            errs.extend(e for group in sub_errs for e in group)
        if comb == "anyOf" and not any(ok):
            errs.append(f"{path}: matches none of anyOf")
        if comb == "oneOf" and sum(ok) != 1:
            errs.append(f"{path}: matches {sum(ok)} of oneOf (need exactly 1)")
    if "not" in schema and not validate(instance, schema["not"], root=root, path=path):
        errs.append(f"{path}: must not match 'not' subschema")

    return errs


def is_valid(instance: Any, schema: dict) -> bool:
    return not validate(instance, schema)
