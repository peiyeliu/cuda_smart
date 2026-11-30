#!/usr/bin/env python
"""exp-010 Step 0: extract every pattern set from the pinned INSTALLED packages (env cs_exp010) into gitignored data/exp010/patterns/.
No pattern file is committed. Writes <set>.json ([{"name","smarts","group"}] in the library's own order) and <set>.smarts (one SMARTS per line),
checksums.json (SHA-256 of both files, counts, package versions). `--check` compares with the committed experiments/exp-010/patterns.sha256.json."""
import argparse, hashlib, importlib.metadata as md, json, os, sys
import pandas as pd
from rdkit import Chem

OUT = "data/exp010/patterns"; REF = "experiments/exp-010/patterns.sha256.json"

def medchem():
    from medchem.utils.loader import get_data_path
    from medchem.structural import CommonAlertsFilters as C
    f = C(alerts_set=C.list_default_available_alerts().rule_set_name.tolist())       # all sets, the library's own selection and order
    return [dict(name=str(r.description), smarts=r.smarts, group=r.rule_set_name) for r in f.alerts_df.itertuples()]

def rdfilters(default_only):
    import rd_filters.rd_filters as R
    d = os.path.dirname(R.__file__) + "/data/"
    rules = json.load(open(d + "rules.json")); sets = sorted({k[5:] for k, v in rules.items() if k.startswith("Rule_") and (v or not default_only)})
    if not default_only: sets = sorted(pd.read_csv(d + "alert_collection.csv").rule_set_name.unique())
    f = R.RDFilters(d + "alert_collection.csv"); f.build_rule_list(sets)             # the library's own loader (drops unparsable rows)
    rows = f.rule_df; assert len(rows) == len(f.rule_list), "unparsable rd_filters rows"
    assert set(rows["max"]) == {0}, "a rule needs counts: not has-match"
    return [dict(name=r.description, smarts=r.smarts, group=r.rule_set_name) for r in rows.itertuples()]

def klekota_roth():
    from skfp.fingerprints import KlekotaRothFingerprint as K
    return [dict(name="KR%d" % i, smarts=s, group="KR") for i, s in enumerate(K().get_feature_names_out())]

def laggner():
    from skfp.fingerprints.laggner import _load_patterns      # the SMARTS strings (the transformer object holds parsed queries)
    names, pats = _load_patterns()
    # entry 298 (salt, multi-component SMARTS) is an empty placeholder that skfp computes itself: not a SMARTS, left out (name keeps its index)
    return [dict(name="Laggner%d %s" % (i, names[i]), smarts=s, group="Laggner") for i, s in enumerate(pats) if s]

def fr():
    """RDKit fr_ functional groups (rdkit.Chem.Fragments): name = function name, SMARTS = the line of FragmentDescriptors.csv it is built from (same parsing rule as RDKit)"""
    from rdkit.Chem import Fragments as F
    rows = {}
    for line in open(F.defaultPatternFileName):
        p = line.split("\t")
        if line and line[0] != "#" and len(p) >= 3: rows[p[0].replace("=", "_").replace("-", "_")] = p[2].strip()
    out = []
    for name, fn in F.fns:                  # the file order
        sma = rows[name]; q = next(d for d in fn.__defaults__ if isinstance(d, Chem.Mol))
        assert Chem.MolToSmarts(q) == Chem.MolToSmarts(Chem.MolFromSmarts(sma)), name
        out.append(dict(name=name, smarts=sma, group="fr"))
    assert len({r["name"] for r in out}) == len(out)
    return out

SETS = dict(medchem=medchem, rdfilters_all=lambda: rdfilters(False), rdfilters_default=lambda: rdfilters(True), klekota_roth=klekota_roth, laggner=laggner, fr=fr)

def main():
    from rdkit import RDLogger; RDLogger.DisableLog("rdApp.*")
    ap = argparse.ArgumentParser(); ap.add_argument("--out", default=OUT); ap.add_argument("--check", action="store_true"); a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True); info = {}
    for key, fn in SETS.items():
        rows = fn()
        bad = [r["name"] for r in rows if not r["smarts"] or "\n" in r["smarts"] or Chem.MolFromSmarts(r["smarts"]) is None]
        assert not bad, (key, len(bad), bad[:5])
        j = json.dumps(rows, indent=0).encode(); s = "".join(r["smarts"] + "\n" for r in rows).encode()
        open("%s/%s.json" % (a.out, key), "wb").write(j); open("%s/%s.smarts" % (a.out, key), "wb").write(s)
        info[key] = dict(n=len(rows), n_unique_smarts=len({r["smarts"] for r in rows}), sha256_json=hashlib.sha256(j).hexdigest(), sha256_smarts=hashlib.sha256(s).hexdigest())
        print(key, info[key]["n"], info[key]["n_unique_smarts"])
    ver = {p: md.version(p) for p in ("rdkit", "medchem", "rd_filters", "scikit-fingerprints", "datamol")}
    json.dump(dict(sets=info, versions=ver), open(a.out + "/checksums.json", "w"), indent=1)
    if a.check:
        ref = json.load(open(REF))["sets"]
        diff = [k for k in ref if ref[k] != info.get(k)]
        if diff: sys.exit("pattern sets differ from %s: %s" % (REF, diff))
        print("checksums match", REF)

if __name__ == "__main__": main()
