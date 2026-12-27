"""docs/api.md against the code: every option of Matcher is documented in the options table, every documented option exists, and the statistics keys named in the text exist."""
import inspect, os, re
import cuda_smarts as cs
from cuda_smarts import api

DOC = open(os.path.join(os.path.dirname(__file__), "..", "..", "docs", "api.md")).read()


def test_every_matcher_option_is_documented_and_vice_versa():
    sig = set(inspect.signature(cs.Matcher).parameters) - {"patterns", "backend"}
    table = DOC.split("## Options")[1].split("## What goes to RDKit")[0]
    names = set(re.findall(r"`([a-z_]+)`", " ".join(l.split("|")[1] for l in table.splitlines() if l.startswith("| `"))))
    assert sig <= names, sorted(sig - names)
    assert names <= sig | {"procs"}, sorted(names - sig)


def test_statistics_keys_exist():
    text = DOC.split("## Statistics")[1].split("## Errors")[0]
    keys = set(re.findall(r"`([a-z_]+)`", text)) - {"reset_stats"}
    assert keys <= set(api.STAT_KEYS), sorted(keys - set(api.STAT_KEYS))


def test_sink_and_core_budget_documented_behaviour():
    from cuda_smarts.fallback import core_budget
    assert core_budget() >= 1
    assert "sink" in inspect.signature(cs.Matcher.match).parameters
