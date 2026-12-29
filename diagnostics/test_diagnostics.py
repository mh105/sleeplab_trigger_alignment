"""Run with python -m unittest discover -s diagnostics."""

import hashlib
import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import h5py
import numpy as np

from diagnostics import diagnostic_files, verify_bundle

SUBJECT = "sas_002"
RUN = "20260102_123456"
PREFIX = f"{SUBJECT}_physiology_{RUN}"
RANGE = f"{SUBJECT}_usable_range_{RUN}.csv"


class DiagnosticsTest(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.bundle = self.folder / f"{SUBJECT}_diagnostics_{RUN}.h5"
        self.files = {
            PREFIX + ".mat": b"\0bytes\xff",
            RANGE: b"first_sample\n12\n",
            PREFIX + "_windows.csv": (
                'delay,status\r\n0.1,"A, B"\r\nNaN,\r\nInf,\u03bcV\r\n-Inf,ok\r\n,missing\r\n'
            ).encode(),
            PREFIX + "_seg01.csv": b"pair\nECG\n",
            PREFIX + "_seg01_interruptions.csv": b"time,label\n",
        }
        self.hashes = {n: hashlib.sha256(b).hexdigest() for n, b in self.files.items()}
        with h5py.File(self.bundle, "w") as f:
            f.attrs.update(schema_version=[1], stage="complete", subject=SUBJECT, run=RUN)
            for name, data in self.files.items():
                root = "matlab" if name.endswith(".mat") else "source_csv"
                ds = f.create_dataset(f"{root}/{name}", data=np.frombuffer(data, "u1"))
                ds.attrs["sha256"] = np.bytes_(self.hashes[name])
            tables = {
                "usable_range": {"first_sample": [12.0]},
                "recording/windows": {
                    "delay": [np.nextafter(0.1, 1), np.nan, np.inf, -np.inf, np.nan],
                    "status": ["A, B", "", "\u03bcV", "ok", "missing"],
                },
                "segments/01/windows": {"pair": ["ECG"]},
                "segments/01/interruptions": {"time": [], "label": []},
            }
            for (key, columns), source in zip(tables.items(), list(self.files)[1:]):
                group = f.create_group(key)
                group.attrs["column_order"] = json.dumps(list(columns))
                group.attrs["rows"] = len(next(iter(columns.values())))
                group.attrs["source_file"] = source
                for name, values in columns.items():
                    text = name in {"status", "pair", "label"}
                    dtype = h5py.string_dtype() if text else float
                    ds = group.create_dataset(name, data=values, dtype=dtype)
                    ds.attrs["kind"] = "text" if text else "number"

    def test_verify_and_restore(self):
        result = verify_bundle(self.bundle, self.hashes)
        self.assertEqual((result["csv"], result["mat"], result["cells"]), (4, 1, 12))
        with diagnostic_files(self.folder, SUBJECT) as folder:
            self.assertEqual({p.name: p.read_bytes() for p in folder.iterdir()}, self.files)
        self.assertFalse(folder.exists())
        with self.assertRaises(ValueError):
            verify_bundle(self.bundle, {})

    def test_partial_run_and_corruption(self):
        with h5py.File(self.bundle, "r+") as f:
            f.attrs["stage"] = "partial"
            del f["matlab"]
        result = verify_bundle(self.bundle)
        self.assertEqual((result["stage"], result["mat"]), ("partial", 0))
        with h5py.File(self.bundle, "r+") as f:
            f["recording/windows/delay"][0] = 0.11
        with self.assertRaisesRegex(ValueError, "Column values"):
            verify_bundle(self.bundle)
        with h5py.File(self.bundle, "r+") as f:
            f["source_csv/" + RANGE][0] = 0
        with self.assertRaisesRegex(ValueError, "Checksum"):
            verify_bundle(self.bundle)

    def test_reject_unexpected_groups_or_links(self):
        with h5py.File(self.bundle, "r+") as f:
            f.create_group("segments/02")
        with self.assertRaisesRegex(ValueError, "inventory"):
            verify_bundle(self.bundle)
        with h5py.File(self.bundle, "r+") as f:
            del f["source_csv/" + RANGE]
            f["source_csv/" + RANGE] = h5py.ExternalLink("other.h5", "/data")
        with self.assertRaisesRegex(ValueError, "Invalid link"):
            verify_bundle(self.bundle)

    def test_column_order_labels_and_segment_names(self):
        with h5py.File(self.bundle, "r+") as f:
            f["recording/windows"].attrs["column_order"] = '["status","delay"]'
        with self.assertRaisesRegex(ValueError, "Column order"):
            verify_bundle(self.bundle)
        with h5py.File(self.bundle, "r+") as f:
            f["recording/windows"].attrs["column_order"] = '["delay","status"]'
            f["segments/01/windows/pair"][0] = "different"
        with self.assertRaisesRegex(ValueError, "Column values"):
            verify_bundle(self.bundle)
        with h5py.File(self.bundle, "r+") as f:
            f["segments/01/windows/pair"][0] = "ECG"
            f.move("segments/01/interruptions", "segments/01/other")
        with self.assertRaisesRegex(ValueError, "Missing interruptions"):
            verify_bundle(self.bundle)

    def test_multiple_runs_legacy_and_early_failure(self):
        (self.folder / RANGE).write_bytes(self.files[RANGE])
        with self.assertRaisesRegex(ValueError, "Mixed"), diagnostic_files(self.folder, SUBJECT):
            pass
        self.bundle.unlink()
        other = RANGE.replace(RUN, "20260102_000000")
        (self.folder / other).write_bytes(b"other")
        with self.assertRaisesRegex(ValueError, "Multiple"), diagnostic_files(self.folder, SUBJECT):
            pass
        with diagnostic_files(self.folder, SUBJECT, RUN) as folder:
            self.assertEqual([p.name for p in folder.iterdir()], [RANGE])
        with diagnostic_files(self.folder, SUBJECT, "20260102_010101") as folder:
            self.assertEqual(list(folder.iterdir()), [])
        with self.assertRaises(ValueError), diagnostic_files(self.folder, "../x"):
            pass
