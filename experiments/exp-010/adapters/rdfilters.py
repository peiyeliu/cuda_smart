"""W1b: rd_filters RDFilters (alerts in rule order, first failing rule wins) plus its six property filters. Items: (SMILES, name).
Output: (df, df_ok) exactly as rd_filters.main builds them. W1b: all 8 rule sets enabled in its rules.json (plan C1); W1b-default: as shipped."""
import hashlib
from multiprocessing import Pool
from importlib import resources
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem.Descriptors import MolWt, MolLogP, NumHDonors, NumHAcceptors, TPSA
from rdkit.Chem.rdMolDescriptors import CalcNumRotatableBonds
from rd_filters.rd_filters import RDFilters, read_rules

from .common import Adapter

COLUMNS = ["SMILES", "NAME", "FILTER", "MW", "LogP", "HBD", "HBA", "TPSA", "Rot"]
PROPS = ["MW", "LogP", "HBD", "HBA", "TPSA", "Rot"]
INT_PROPS = (2, 3, 5)


def to_mol(smiles):
    return Chem.MolFromSmiles(smiles)


def descriptors(mol):               # RDFilters.evaluate
    return (MolWt(mol), MolLogP(mol), NumHDonors(mol), NumHAcceptors(mol), TPSA(mol), CalcNumRotatableBonds(mol))


class _RDFilters(Adapter):
    mol_fn = staticmethod(to_mol)
    extra_fn = staticmethod(descriptors)
    invalid = "false"

    def __init__(self, rule_sets=None):
        data = resources.files("rd_filters") / "data"
        self.rule_dict = read_rules(str(data / "rules.json"))
        every = [k.replace("Rule_", "") for k in self.rule_dict if k.startswith("Rule")]
        if rule_sets == "all":
            self.rule_dict.update({"Rule_" + s: True for s in every})
        elif rule_sets is not None:                  # a policy of H6d: the given sets only
            self.rule_dict.update({"Rule_" + s: s in set(rule_sets) for s in every})
        self.rule_sets = [k.replace("Rule_", "") for k in self.rule_dict if k.startswith("Rule") and self.rule_dict[k]]
        self.lib = RDFilters(str(data / "alert_collection.csv"))
        self.lib.build_rule_list(self.rule_sets)
        self.patterns = self.lib.rule_df["smarts"].tolist()
        assert len(self.patterns) == len(self.lib.rule_list), "unparsable rules: rule list and SMARTS out of step"
        assert all(r[1] == 0 for r in self.lib.rule_list), "a rule needs match counts: not a has-match rule"
        self.reason = [r[2] + " > %d" % r[1] for r in self.lib.rule_list]

    def smiles(self, items):
        return [x[0] for x in items]

    def items(self, smiles, names=None):
        return [[s, names[i] if names is not None else str(i)] for i, s in enumerate(smiles)]

    def _frames(self, res):                           # rd_filters.main
        df = pd.DataFrame(res, columns=COLUMNS)
        d = self.rule_dict
        ok = (df.FILTER == "OK")
        for p in PROPS:
            ok &= df[p].between(*d[p])
        return df, df[ok]

    def consume(self, items, matrix, extra):
        n = len(items); res = [None] * n
        hit = matrix.any(axis=1).tolist() if matrix.shape[1] else [False] * n
        first = matrix.argmax(axis=1).tolist() if matrix.shape[1] else [0] * n
        for i, (s, name) in enumerate(items):
            e = extra[i]
            if e is None:
                res[i] = [s, name, "INVALID", -999, -999, -999, -999, -999, -999]
            else:
                res[i] = [s, name, self.reason[first[i]] if hit[i] else "OK", *e]
        return self._frames(res)

    def corpus_extra(self, corpus):
        out = []
        for row in corpus.extra.tolist():
            if row and row[0] != row[0]:              # NaN: invalid molecule
                out.append(None); continue
            for k in INT_PROPS:
                row[k] = int(row[k])
            out.append(tuple(row))
        return out

    def library(self, items, n_jobs=22, pool=None):
        if pool is not None:
            return self._frames(list(pool.map(self.lib.evaluate, items)))
        with Pool(n_jobs) as p:
            return self._frames(list(p.map(self.lib.evaluate, items)))

    def rows(self, out):
        df, ok = out
        passed = np.zeros(len(df), bool); passed[df.index.get_indexer(ok.index)] = True
        return [tuple(r) + (bool(k),) for r, k in zip(df.itertuples(index=False, name=None), passed)]

    def digest(self, out):
        df, ok = out
        h = hashlib.sha256(df.to_csv(index=False).encode())
        h.update(ok[["SMILES", "NAME"]].to_csv(sep=" ", index=False, header=False).encode())
        return h.hexdigest()


class RDFiltersAll(_RDFilters):
    def __init__(self):
        super().__init__("all")


class RDFiltersDefault(_RDFilters):
    def __init__(self):
        super().__init__(None)


def policy(rule_sets):
    """adapter for one warm policy (a list of rule set names)"""
    return _RDFilters(list(rule_sets))
