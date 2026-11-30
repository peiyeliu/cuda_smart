"""shared part of the adapters"""
import collections, csv, hashlib, importlib, os
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
FREQ_CSV = os.path.join(ROOT, "research/results/exp-003/seed1_stats/e7_predicates.csv")   # disjoint seed-1 sample, as in exp-007 (order only)
WORKLOADS = dict(w1a=("medchem", "MedchemAlerts", {}), w1b=("rdfilters", "RDFiltersAll", {}), w1b_default=("rdfilters", "RDFiltersDefault", {}),
                 w2=("skfp_kr", "KlekotaRoth", {}), nc=("fr", "FragmentsBinary", {}))


def get(key):
    module, cls, kw = WORKLOADS[key]
    a = getattr(importlib.import_module("." + module, __package__), cls)(**kw)
    a.key = key
    return a


def predicate_freq():
    return {r["predicate"]: float(r["frac_atoms_100k"]) for r in csv.DictReader(open(FREQ_CSV))}


class Adapter:
    """subclasses set: patterns, mol_fn (module-level), extra_fn (or None), invalid; and define consume, library, digest, rows"""
    extra_fn = None
    invalid = "raise"
    key = None

    def matcher(self, backend, **kw):
        import cuda_smarts as cs
        kw.setdefault("freq", predicate_freq())
        return cs.Matcher(self.patterns, backend, mol_fn=self.mol_fn, extra_fn=self.extra_fn, invalid=self.invalid, **kw)

    def smiles(self, items):
        return items

    def items(self, smiles, names=None):
        return list(smiles)

    def run(self, chunks, m):
        """chunks of items -> library-format outputs, one per chunk, streaming through one Matcher"""
        pending = collections.deque()

        def feed():
            for c in chunks:
                pending.append(c)
                yield self.smiles(c)

        wx = self.extra_fn is not None
        for r in m.match_stream(feed(), with_extra=wx):
            matrix, extra = r if wx else (r, None)
            yield self.consume(pending.popleft(), matrix, extra)

    def run_corpus(self, items, corpus, m):
        """warm mode: items of the whole corpus, corpus packed by a matcher of an adapter with the same mol_fn / extra_fn"""
        return self.consume(items, m.match(corpus), self.corpus_extra(corpus))

    def corpus_extra(self, corpus):
        return None

    def n_differences(self, a, b):
        """-> (number of differing molecules, first differing positions)"""
        ra, rb = self.rows(a), self.rows(b)
        if len(ra) != len(rb):
            return max(len(ra), len(rb)), []
        bad = [i for i, (x, y) in enumerate(zip(ra, rb)) if x != y]
        return len(bad), bad[:100]


class MatrixAdapter(Adapter):
    """output = uint8 matrix [N, M] of 0/1"""
    def consume(self, items, matrix, extra=None):
        return matrix.view(np.uint8)

    def digest(self, out):
        assert out.dtype == np.uint8 and (out.size == 0 or out.max() <= 1)
        h = hashlib.sha256(repr(out.shape).encode()); h.update(np.packbits(out, axis=1).tobytes())
        return h.hexdigest()

    def n_differences(self, a, b):
        if a.shape != b.shape or a.dtype != b.dtype:
            return max(len(a), len(b)), []
        bad = np.nonzero((a != b).any(axis=1))[0]
        return len(bad), bad[:100].tolist()
