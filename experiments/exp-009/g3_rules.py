"""G3 query subsets, fixed before any SIGMo result was read (exp-009 plan: "by rule before running").

SE  (skeleton-expressible): RDKit semantics imply the labels SIGMo's converter assigns, so SIGMo hits must be a
    superset of RDKit hits. Every atom requires one definite element from SIGMo's label set (not '*'), possibly with
    further ANDed constraints; every bond requires one definite order (single / double / triple / aromatic), possibly
    with ANDed ring constraints, equal to the converter's bond type. Implicit ("single or aromatic"), '~' and negated
    or OR-ed orders are not definite.
PEB (pure element/bond graph): the SIGMo answer must equal RDKit's. Every atom is exactly [#n] (element only, in the
    label set), every bond is exactly one of - = # : .
Usage: python g3_rules.py data/er/query.smarts out.json
"""
import json
import re
import sys

from rdkit import Chem

LABELS = "N Cl * Br I P H O C S F".split()          # smile2graph.py organic_subset (SIGMo b470d3c)
PT = Chem.GetPeriodicTable()
ELEMENTS = {PT.GetAtomicNumber(s) for s in LABELS if s != "*"}
ORDER = {1: "SINGLE", 2: "DOUBLE", 3: "TRIPLE", 12: "AROMATIC"}


def tree(desc):
    """RDKit DescribeQuery() text -> (text, [children]) using its two-space indentation."""
    root = None
    stack = []
    for line in desc.rstrip().split("\n"):
        depth = (len(line) - len(line.lstrip(" "))) // 2
        node = (line.strip(), [])
        if depth == 0:
            root = node
        else:
            stack[depth - 1][1].append(node)
        del stack[depth:]
        stack.append(node)
    return root


def element_of(node):
    """The single element this atom query forces, or None."""
    text, kids = node
    m = re.match(r"^(AtomType|AtomAtomicNum) (\d+) = val$", text)
    if m:
        v = int(m.group(2))
        return v % 1000                              # AtomType encodes aromatic as 1000 + Z
    if text == "AtomAnd":
        found = {element_of(k) for k in kids} - {None}
        return found.pop() if len(found) == 1 else None
    if text == "AtomOr":
        found = [element_of(k) for k in kids]
        return found[0] if found and None not in found and len(set(found)) == 1 else None
    return None


def order_of(node):
    text, kids = node
    m = re.match(r"^BondOrder (\d+) = val$", text)
    if m:
        return ORDER.get(int(m.group(1)))
    if text == "BondAnd":
        found = {order_of(k) for k in kids} - {None}
        return found.pop() if len(found) == 1 else None
    return None


def classify(smarts):
    q = Chem.MolFromSmarts(smarts)
    se = peb = True
    for a in q.GetAtoms():
        desc = a.DescribeQuery()
        z = element_of(tree(desc))
        # the converter labels the atom by GetSymbol(); it must be the forced element
        if z not in ELEMENTS or a.GetAtomicNum() != z:
            se = False
        if not re.match(r"^AtomAtomicNum \d+ = val$", desc.strip()):
            peb = False
    for b in q.GetBonds():
        desc = b.DescribeQuery()
        o = order_of(tree(desc)) if desc.strip() else None
        if o is None or o != str(b.GetBondType()):
            se = False
        if not re.match(r"^BondOrder (1|2|3|12) = val$", desc.strip()):
            peb = False
    return se, peb and se


if __name__ == "__main__":
    queries = [l for l in open(sys.argv[1]).read().split("\n") if l.strip()]
    flags = [classify(s) for s in queries]
    out = {"n_queries": len(queries), "SE": [i for i, f in enumerate(flags) if f[0]],
           "PEB": [i for i, f in enumerate(flags) if f[1]]}
    json.dump(out, open(sys.argv[2], "w"))
    print(f"queries {len(queries)}  SE {len(out['SE'])}  PEB {len(out['PEB'])}")
    for i in out["PEB"][:40]:
        print(i, queries[i])
