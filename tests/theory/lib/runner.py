"""Checkpointed table writer: each finished unit appends rows; a restart skips finished units."""
from __future__ import annotations

import csv
import os

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "results", "theory_check", "raw")


class Table:
    def __init__(self, name, fields, out_dir=None):
        out_dir = out_dir or OUT  # module-level OUT is read at call time so tests can redirect it
        os.makedirs(out_dir, exist_ok=True)
        self.path = os.path.join(out_dir, name)
        self.fields = fields
        self.done = set()
        if os.path.exists(self.path):
            with open(self.path) as fh:
                for row in csv.DictReader(fh, delimiter="\t"):
                    self.done.add(row["unit"])
        else:
            with open(self.path, "w") as fh:
                fh.write("\t".join(fields) + "\n")

    def add(self, unit, rows):
        with open(self.path, "a") as fh:
            for r in rows:
                r = dict(r, unit=unit)
                fh.write("\t".join(self._fmt(r.get(f, "")) for f in self.fields) + "\n")
        self.done.add(unit)

    @staticmethod
    def _fmt(v):
        if isinstance(v, float):
            return f"{v:.6g}"
        return str(v)

    def read(self):
        import pandas as pd
        return pd.read_csv(self.path, sep="\t")
