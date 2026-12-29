"""Check alignment HDF5 tables and expose the original CSV/MAT files to batch QC."""

import csv
import hashlib
import io
import json
import re
from contextlib import contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory

import h5py
import numpy as np

_SUBJECT = r"[A-Za-z0-9][A-Za-z0-9_-]*"
_RUN = r"[0-9]{8}_[0-9]{6}"
_BUNDLE = re.compile(rf"({_SUBJECT})_diagnostics_({_RUN})\.h5")


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _attr(node, name):
    value = np.asarray(node.attrs[name]).item()
    return value.decode("utf-8") if isinstance(value, bytes) else value


def _child(group, name, kind):
    """Reject links to content outside this bundle before reading any data."""
    link = group.get(name, getlink=True)
    _require(link is not None, f"Missing {name} in {group.name}")
    _require(isinstance(link, h5py.HardLink), f"Invalid link: {name}")
    node = group[name]
    _require(isinstance(node, kind), f"Unexpected object: {node.name}")
    if kind is h5py.Dataset:
        _require(not node.is_virtual and not node.external, f"External data: {node.name}")
    return node


def _table_path(subject, run, name):
    if name == f"{subject}_usable_range_{run}.csv":
        return "usable_range"
    suffix = name[len(f"{subject}_physiology_{run}_") : -4]
    _require(suffix, f"Missing table suffix: {name}")
    match = re.fullmatch(r"seg([0-9]+)(?:_(.+))?", suffix)
    if match:
        return f"segments/{match[1]}/{match[2] or 'windows'}"
    return f"recording/{suffix}"


def _check_table(table, data):
    reader = csv.reader(io.StringIO(data.decode("utf-8-sig"), newline=""), strict=True)
    header = next(reader, [])
    rows = list(reader)
    _require(
        header and len(set(header)) == len(header) and set(table) == set(header),
        f"Column mismatch: {table.name}",
    )
    _require(json.loads(_attr(table, "column_order")) == header, f"Column order: {table.name}")
    _require(
        _attr(table, "rows") == len(rows) and all(len(r) == len(header) for r in rows),
        f"Row mismatch: {table.name}",
    )
    for i, name in enumerate(header):
        ds = _child(table, name, h5py.Dataset)
        _require(ds.shape == (len(rows),), f"Column dimensions: {ds.name}")
        values = [r[i] for r in rows]
        if _attr(ds, "kind") == "number":
            _require(ds.dtype.kind == "f" and ds.dtype.itemsize == 8, f"Expected double: {ds.name}")
            expected = np.array([float(x) if x else np.nan for x in values])
            # Allow a few last-bit differences between MATLAB and Python decimal parsing.
            same = np.allclose(ds[:], expected, rtol=4 * np.finfo(float).eps, atol=0, equal_nan=True)
        else:
            _require(
                _attr(ds, "kind") == "text" and h5py.check_string_dtype(ds.dtype),
                f"Expected text: {ds.name}",
            )
            same = ds.asstr(encoding="utf-8")[:].tolist() == values
        _require(same, f"Column values differ: {ds.name}")
    return len(rows), len(header)


def _verify(path, expected_hashes, destination=None):
    match = _BUNDLE.fullmatch(path.name)
    _require(match and path.is_file() and not path.is_symlink(), f"Invalid bundle: {path}")
    subject, run = match.groups()
    with h5py.File(path, "r") as f:
        stage = _attr(f, "stage")
        _require(
            _attr(f, "schema_version") == 1
            and stage in ("complete", "partial")
            and _attr(f, "subject") == subject
            and _attr(f, "run") == run,
            f"Invalid bundle metadata: {path}",
        )
        hashes, tables = {}, {}
        for area, extension in (("source_csv", ".csv"), ("matlab", ".mat")):
            if area not in f:
                continue
            originals = _child(f, area, h5py.Group)
            for name in originals:
                valid = re.fullmatch(rf"{subject}_physiology_{run}(?:_[a-zA-Z0-9_]+)?\.(csv|mat)", name)
                _require(
                    name.endswith(extension) and (valid or name == f"{subject}_usable_range_{run}.csv"),
                    f"Invalid diagnostic name: {name}",
                )
                ds = _child(originals, name, h5py.Dataset)
                _require(ds.dtype == np.uint8 and ds.ndim == 1, f"Invalid byte array: {name}")
                data = ds[:].tobytes()
                hashes[name] = hashlib.sha256(data).hexdigest()
                _require(hashes[name] == _attr(ds, "sha256"), f"Checksum mismatch: {name}")
                if extension == ".csv":
                    key = _table_path(subject, run, name)
                    _require(key not in tables, f"Duplicate table: {key}")
                    tables[key] = (name, data)
                if destination is not None:
                    with (destination / name).open("xb") as out:
                        out.write(data)
        _require(
            hashes
            and len(set(map(str.lower, hashes))) == len(hashes)
            and (expected_hashes is None or hashes == expected_hashes),
            f"Unexpected original files or hashes: {path}",
        )
        if stage == "complete":
            _require(
                "usable_range" in tables and f"{subject}_physiology_{run}.mat" in hashes,
                f"Missing range or recording fit: {path}",
            )

        # Derive the entire queryable hierarchy from the source CSV names.
        children = {"": set(f) & {"source_csv", "matlab"}}
        groups = {"": f}
        rows = columns = cells = 0
        for key, (source, data) in tables.items():
            parent = ""
            for name in key.split("/"):
                children.setdefault(parent, set()).add(name)
                child = f"{parent}/{name}"
                if child not in groups:
                    groups[child] = _child(groups[parent], name, h5py.Group)
                parent = child
            _require(_attr(groups[parent], "source_file") == source, f"Wrong source: {key}")
            n, m = _check_table(groups[parent], data)
            rows += n
            columns += m
            cells += n * m
        for key, names in children.items():
            _require(set(groups[key]) == names, f"Unexpected inventory in {key or '/'}")
        return {
            "subject": subject,
            "run": run,
            "stage": stage,
            "hashes": hashes,
            "tables": len(tables),
            "csv": len(tables),
            "mat": len(hashes) - len(tables),
            "rows": rows,
            "columns": columns,
            "cells": cells,
        }


def verify_bundle(bundle_path, expected_hashes=None):
    """Check schema, archived bytes and column values, optionally against a trusted manifest."""
    return _verify(Path(bundle_path), expected_hashes)


@contextmanager
def diagnostic_files(clinical, subject, run=None):
    """Yield a temporary Path with one run's loose CSV/MAT files for legacy QC.

    Accept a single bundle or legacy loose diagnostics. Select a run explicitly
    when multiple timestamps exist. An early failure can have no diagnostics.
    """
    _require(
        re.fullmatch(_SUBJECT, subject) and (run is None or re.fullmatch(_RUN, run)),
        "Invalid subject or run",
    )
    pattern = re.compile(rf"{subject}_(diagnostics|physiology|usable_range)_({_RUN})(.*)")
    selected = []
    for p in Path(clinical).iterdir():
        match = pattern.fullmatch(p.name)
        if not match or (run is not None and match[2] != run):
            continue
        valid = {
            "diagnostics": r"\.h5",
            "usable_range": r"\.csv",
            "physiology": r"(?:_[a-zA-Z0-9_]+)?\.(?:csv|mat)",
        }
        _require(
            re.fullmatch(valid[match[1]], match[3]) and p.is_file() and not p.is_symlink(),
            f"Invalid diagnostic: {p}",
        )
        selected.append((match[2], p))
    _require(len({stamp for stamp, _ in selected}) <= 1, "Multiple diagnostic runs")
    bundles = [p for _, p in selected if p.suffix == ".h5"]
    _require(not bundles or len(selected) == 1, "Mixed bundled and loose diagnostics")
    with TemporaryDirectory(prefix="alignment_qc_") as tmp:
        folder = Path(tmp)
        if bundles:
            _verify(bundles[0], None, folder)
        else:
            for _, p in selected:
                (folder / p.name).write_bytes(p.read_bytes())
        yield folder
