#!/usr/bin/env python
"""exp-010 arm T: fetch talus (A. Dalke, LGPL-3.0+, https://hg.sr.ht/~dalke/talus) at a pinned revision into gitignored data/exp010/talus/ (not committed).
The distribution ships the generated Klekota-Roth fingerprinter (KlekotaRoth/kr_filtered_atomtypes.py, its fastest per its timings.txt): nothing to build."""
import hashlib, io, os, sys, tarfile, urllib.request
REV = "dfc18f8914fa"; URL = "https://hg.sr.ht/~dalke/talus/archive/%s.tar.gz" % REV; OUT = "data/exp010/talus"
FILES = ["KlekotaRoth/kr_filtered_atomtypes.py", "KlekotaRoth/KlekotaRoth.keys", "KlekotaRoth/timings.txt", "LICENSE", "LICENSE.LESSER"]
SHA = {k: v for v, k in (l.split() for l in """
39bb2ba4aaabc5819e2eb8e2f5ac52e2e972cd5b3c8bae5bc9cc1d3b5c5df49a KlekotaRoth/kr_filtered_atomtypes.py
bf55d620ce9f018788133fdbd9a0ce0706ebac0ec15ce574ec2c6168bd785d1b KlekotaRoth/KlekotaRoth.keys
baf0a19124ffd4c54ea200b71ded594bde79335bff3cdae9d3d5fed4332b43b1 KlekotaRoth/timings.txt
3972dc9744f6499f0f9b2dbf76696f2ae7ad8af9b23dde66d6af86c9dfb36986 LICENSE
e3a994d82e644b03a792a930f574002658412f62407f5fee083f2555c5f23118 LICENSE.LESSER
""".split("\n") if l)}
def main():
    data = urllib.request.urlopen(URL, timeout=60).read(); os.makedirs(OUT, exist_ok=True)
    with tarfile.open(fileobj=io.BytesIO(data)) as t:
        names = {n.split("/", 1)[1]: n for n in t.getnames() if "/" in n}
        for f in FILES:
            b = t.extractfile(names[f]).read(); h = hashlib.sha256(b).hexdigest(); print(h, f)
            if SHA.get(f) and SHA[f] != h: sys.exit("checksum mismatch: " + f)
            open(os.path.join(OUT, os.path.basename(f)), "wb").write(b)
if __name__ == "__main__": main()
