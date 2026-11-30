"""W1a: medchem CommonAlertsFilters with all 23 alert sets (plan C1). Output: DataFrame(pass_filter, status, reasons), the library's columns
without `mol` (the parsed input molecule, which the adapter does not send back from the workers; disclosed in gate/coverage.md)."""
import hashlib
import numpy as np
import pandas as pd
import datamol as dm
from medchem.structural import CommonAlertsFilters

from .common import Adapter

COLUMNS = ["pass_filter", "status", "reasons"]


def to_mol(smiles):                 # CommonAlertsFilters._evaluate
    with dm.without_rdkit_log():
        return dm.to_mol(smiles)


def valid(mol):
    return ()


class MedchemAlerts(Adapter):
    mol_fn = staticmethod(to_mol)
    extra_fn = staticmethod(valid)
    invalid = "false"

    def __init__(self):
        sets = CommonAlertsFilters.list_default_available_alerts().rule_set_name.tolist()
        self.lib = CommonAlertsFilters(alerts_set=sets)
        self.patterns = self.lib.alerts_df["smarts"].tolist()
        self.desc = self.lib.alerts_df["description"].tolist()

    def consume(self, items, matrix, extra):
        n = len(items); desc = self.desc
        passed = np.ones(n, bool); status = ["ok"] * n; reasons = [None] * n
        rows, cols = np.nonzero(matrix)
        starts = np.searchsorted(rows, np.arange(n + 1)).tolist(); cols = cols.tolist()
        for i in range(n):
            if extra[i] is None:
                passed[i] = False; status[i] = "exclude"; reasons[i] = "invalid"
                continue
            a, b = starts[i], starts[i + 1]
            if a < b:
                passed[i] = False; status[i] = "exclude"
                reasons[i] = ";".join(dict.fromkeys(d for d in (desc[c] for c in cols[a:b]) if isinstance(d, str)))
        return pd.DataFrame(dict(pass_filter=passed, status=status, reasons=pd.Series(reasons, dtype=object)))

    def library(self, items, n_jobs=-1, batch_size=None):
        """batch_size: the library's own option (plan C2; None = its default, which re-pickles the filter with every task)"""
        out = self.lib(list(items), n_jobs=n_jobs, batch_size=batch_size, progress=False)
        return out[COLUMNS].reset_index(drop=True)

    def rows(self, out):
        return [(bool(p), str(s), r if isinstance(r, str) else None) for p, s, r in zip(out["pass_filter"], out["status"], out["reasons"])]

    def digest(self, out):
        h = hashlib.sha256()
        for r in self.rows(out):
            h.update(("%d|%s|%s\n" % (r[0], r[1], "\\N" if r[2] is None else r[2])).encode())
        return h.hexdigest()
