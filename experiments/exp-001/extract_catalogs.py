"""E1: extract SMARTS from RDKit FilterCatalog entries (via the serialized entry: the query mol is embedded as an RDKit pickle),
dedupe into the union pattern set. Output catalogs/union.csv (+ entries.csv family->pattern map)."""
import re, csv, sys, collections
from rdkit import Chem
from rdkit.Chem import FilterCatalog as F
P = F.FilterCatalogParams.FilterCatalogs
FAMS = ["PAINS_A","PAINS_B","PAINS_C","BRENK","NIH","ZINC","CHEMBL_BMS","CHEMBL_Dundee","CHEMBL_Glaxo",
        "CHEMBL_Inpharmatica","CHEMBL_LINT","CHEMBL_MLSMR","CHEMBL_SureChEMBL"]
MAGIC = b"\xef\xbe\xad\xde"

def extract(entry):
    b = entry.Serialize()
    mols, tail = [], b""
    for m in re.finditer(re.escape(MAGIC), b):
        s = m.start()
        mm = re.search(rb" (\d+) $", b[max(0, s-12):s])
        if not mm: continue
        n = int(mm.group(1)); blob = b[s:s+n]
        try: q = Chem.Mol(blob)
        except Exception: continue
        mols.append(q); tail = b[s+n:s+n+60]
    return b, mols, tail

def features(sma, q):
    return dict(natoms=q.GetNumAtoms(), recursive="$(" in sma, disconnected="." in sma.replace("$(", "X(") and len(Chem.GetMolFrags(q)) > 1,
                chirality=bool(re.search(r"@", sma)), ring_bonds=q.GetRingInfo().NumRings() if q.GetRingInfo().IsInitialized() else -1)

rows, entries = {}, []
for fam in FAMS:
    cat = F.FilterCatalog(F.FilterCatalogParams(getattr(P, fam)))
    for i in range(cat.GetNumEntries()):
        e = cat.GetEntryWithIdx(i); b, mols, tail = extract(e)
        flags = []
        if len(mols) != 1: flags.append(f"nmols={len(mols)}")
        hdr = b[:60].split(b"\n")[1][:20]
        sma = Chem.MolToSmarts(mols[0]) if mols else ""
        # tail holds minCount/maxCount; keep raw for audit
        entries.append(dict(family=fam, idx=i, desc=e.GetDescription(), smarts=sma, hdr=hdr.decode(), tail=tail.hex(), flags=";".join(flags)))
csv_f = open("experiments/exp-001/catalogs/entries_raw.csv", "w", newline="")
w = csv.DictWriter(csv_f, fieldnames=list(entries[0])); w.writeheader(); w.writerows(entries)
print(len(entries), collections.Counter(e["flags"] for e in entries), collections.Counter(e["hdr"] for e in entries))

# ---- union ----
ents = []
for e in entries:
    t = bytes.fromhex(e["tail"]).decode("latin1").split()
    e["minCount"], e["maxCount"] = int(t[0]), int(t[1])
    if (e["minCount"], e["maxCount"]) != (1, 4294967295): e["flags"] = (e["flags"] + ";" if e["flags"] else "") + f"count{e['minCount']}-{e['maxCount']}"
    ents.append(e)
uni, fam_map = {}, []
for e in ents:
    sma = e["smarts"]
    if sma not in uni:
        q = Chem.MolFromSmarts(sma)
        uni[sma] = dict(id=len(uni), smarts=sma, fams=set(), flags=set(), q=q)
    u = uni[sma]; u["fams"].add(e["family"]); 
    if e["flags"]: u["flags"].add(e["flags"])
    fam_map.append((e["family"], e["idx"], e["desc"], u["id"]))
with open("experiments/exp-001/catalogs/union.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["id","families","smarts","natoms","recursive","disconnected","chirality","flags"])
    for u in uni.values():
        q = u["q"]; s = u["smarts"]
        w.writerow([u["id"], "|".join(sorted(u["fams"])), s, q.GetNumAtoms() if q else -1, int("$(" in s),
                    int(len(Chem.GetMolFrags(q)) > 1) if q else -1, int("@" in s), ";".join(sorted(u["flags"])) + ("" if q else "SMARTS_PARSE_FAIL")])
with open("experiments/exp-001/catalogs/family_map.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["family","entry_idx","description","pattern_id"]); w.writerows(fam_map)
print("entries", len(ents), "unique patterns", len(uni), "nonstandard", sum(1 for e in ents if e["flags"]))
